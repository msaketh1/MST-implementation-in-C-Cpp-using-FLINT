/*
 * scattering_amplitudes (C++) - f and g at one angle, from a table written by mst_scan
 *
 * One output line per frequency and l. Columns:
 *   w, l, eigenvalue, B_ref/B_inc, phase (even), phase (odd), absorption cross
 *   section, S(0), S(theta), S(pi - theta), f_l, g_l, f_l after series reduction,
 *   Cesaro sums of f of order 2 and 5
 * Complex numbers are written as re+I*im.
 */
#include "mst.hpp"
#include "string_op.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

int gprec=128;
// Real part of the Teukolsky-Starobinsky constant for s = -2
Arb reC(int m, Arb g, Arb ev) {
  Arb fac1=pow(ev+2,2)+4*g*m-4*g*g; Arb fac2=ev*ev+36*g*m-36*g*g; Arb fac3=96*g*g-48*g*m;
  return sqrt(fac1*fac2+(2*ev+3)*fac3-144*g*g);
}

// Cesaro sum of order alpha of a series, for comparison with the series reduction
Acb Cesaro(const std::vector<Acb>& ref, size_t alpha) {
  size_t nmax=ref.size()-2;
  auto wt = [](size_t alpha, size_t nmax, size_t r) {return Arb(InCr(nmax,r))/Arb(InCr(nmax+alpha,r));};
  Acb sum=c0;
  for(size_t i=0;i<=nmax;i++) {
    sum=sum+Acb(wt(alpha,nmax,i),zero)*ref[i];
  }
  return sum;
}

// Spin-weighted spherical harmonic sYlm(th, ph), as SpinWeightedSphericalHarmonicY
inline Acb dsYlm(int s,int l,int m, Arb th, Arb ph) {
  int p1=mpow(m); Int sp2=Ifact(l+m)*Ifact(l-m)*(2*l+1); Int sp3=Ifact(l+s)*Ifact(l-s); Arb p2=sqrt(Arb(sp2)/(4*arb_pi()*Arb(sp3)));
  Arb sum=0;
  int m1= (m>s) ? m-s : 0; int m2= (m>-s) ? l-s : l+m;
  Arb stb2=sin(th/2); Arb ctb2=cos(th/2);
  for(int r=m1; r<=m2; r++) {
    Int fac1=InCr(l-s,r)*InCr(l+s,r+s-m)*mpow(l-r-s);
    Arb fac2=(2*l-2*r-s+m)==0 ? 1 : pow(stb2,2*l-2*r-s+m);
    Arb fac3=(2*r+s-m)==0 ? 1 : pow(ctb2,2*r+s-m);
    sum+=Arb(fac1)*fac2*fac3;
  }
  Acb ret= Acb(sum*p1*Arb(p2),0)*exp(Acb(zero,m*ph));
  return ret;
}
//Cached dsYlm using unordered_map
inline Acb cdsYlm(int s, int l,int m, Arb th, Arb ph,std::unordered_map<std::string,Acb>& cache) {
  std::string key=std::to_string(l)+" "+std::to_string(m)+" "+std::to_string(s)+" "+th.str()+" "+ph.str();
  auto it=cache.find(key);
  if(it!=cache.end()) {
    return it->second;
  } else {
    Acb ret=dsYlm(s,l,m,th,ph);
    cache[key]=ret;
    return ret;
  }
}

// Series-reduce the coefficients ref and multiply by the harmonics and prefactor
void series_reducer_oa(std::vector<Acb>& ref,int k, Arb th, Arb ph, std::unordered_map<std::string, Acb>&  cache) {
  series_redux_oa(ref,k);
  int j=2; int m=2; int s=-2;
  Acb pfac=c1/Acb(pow(one-cos(th),k),zero);
  for(auto& x : ref) {
    (x)=(x)*cdsYlm(s,j,m,th,ph,cache)*pfac;
    j++;
  }
  for(size_t i=ref.size()-1;i>=ref.size()-k-1;i--) {
    ref[i]=c0;
  }
};

// Expansion of a spheroidal harmonic in spherical harmonics (double precision)
inline std::tuple<std::vector<Arb>,int,int,Arb> eigen_vec_din(int s,int l,int m,Arb ga,int size=0) {
  double g=std::stod(ga.str());
  int nupr=static_cast<int>(std::ceil(abs((3.0/2.0)*g)))+5; int nup=(nupr>size) ? static_cast<unsigned int>(nupr) : static_cast<size_t>(size);
  int lmin= (abs(s)>abs(m)) ? abs(s) : abs(m); int ndwn = (l-lmin<nup) ? l-lmin : nup; int N=nup+ndwn+1;
  vEtrd alldiag; alldiag.reserve(5*N-6);
  for (int i=0;i<N;i++) {
    alldiag.emplace_back(Etrd(i,i,khat(s,l-ndwn+i,m,g)));
    if(i>=2) alldiag.emplace_back(Etrd(i,i-2,k2(s,l-ndwn+i-2,m,g)));
    if(i>=1) alldiag.emplace_back(Etrd(i,i-1,kT2(s,l-ndwn+i-1,m,g)));
    if(i<=N-2) alldiag.emplace_back(Etrd(i,i+1,kT2(s,l-ndwn+i,m,g)));
    if(i<=N-3) alldiag.emplace_back(Etrd(i,i+2,k2(s,l-ndwn+i,m,g)));
  }
  Eigen::SparseMatrix<double> A(N,N); A.setFromTriplets(alldiag.begin(),alldiag.end());
  Eigen::SelfAdjointEigenSolver<Eigen::SparseMatrix<double>> es; int mid=static_cast<int>(std::floor((nup+ndwn)/2))+1;
  int relv=(l-lmin+1) < mid ? l-lmin+1 : mid;
  es.compute(A); Eigen::VectorXd relV=es.eigenvectors().col(nup); int sign = (relV[relv] > 0) ? 1 : -1;
  double ev=-es.eigenvalues()[nup]-s*(s+1.0)-2.0*(m)*g+g*g;
  int llow=l-ndwn; int llup=l+nup;
  Arb rev(ev);
  std::vector<Arb> rrelV(relV.size());
  for(size_t i=0;i<rrelV.size();i++) {
    rrelV[i]=Arb(relV[i]*sign);
  }
  return std::tuple<std::vector<Arb>,int,int,Arb> (rrelV,llow,llup,rev);
}

int main(int argc, char* argv[]) {
  if (argc < 5) {
    std::cerr << "Usage: " << argv[0] << " index theta phi pfMST-file [outdir]\n"
                 "  angles in radians; the file must hold l = 2, ..., 70" << std::endl;
    return 1;
  }
  int alpha1=2; int alpha2=5;
  int serred=2;
  int index = std::stoi(argv[1]);
  std::string ths(argv[2]); std::string phs(argv[3]);
  std::filesystem::path input_path(argv[4]);
  std::ifstream in(input_path);
  std::string filename = input_path.filename().string();
  // Output directory (optional argv[5])
  std::filesystem::path outdir = ".";
  if (argc > 5) {
    outdir = argv[5];
    std::filesystem::create_directories(outdir);
  }

  Arb th(ths); Arb ph(phs);

  std::filesystem::path ofile =
    outdir / (std::to_string(index) + "_v4_at_Theta" + ths + "_Phi" + phs + "_BIndx" + filename);

  std::ofstream out(ofile);
  std::string line;
  std::getline(in,line); //Skip first line
  std::vector<std::string> vline;
  Arb wprev=arb_nan();
  std::vector<Arb> evV, dsV;
  std::vector<Acb> phEV, phOV, flmV,glmV,rflmV(69,c0), val0V, val1V, val2V, bratV;
  Arb wfin;
  //Precomputes
  std::unordered_map<std::string,Acb> cache;
  // Series reduction, output of one frequency, reset
  auto flush = [&]() {
    series_reducer_oa(rflmV, serred, th,ph, cache);
    size_t fixed=phEV.size();
    for(size_t i=0; i<fixed;i++) {
      out<<wprev<<" "<<i+2<<" "<<evV[i]<<" "<<bratV[i]<<" "<<phEV[i]<<" "<<phOV[i]<<" "<<dsV[i]<<" "<<val0V[i]<<" "<<val1V[i]<<" "<<val2V[i]<<" "<<flmV[i]<<" "<<glmV[i]<<" "<<rflmV[i]<<" "<<Cesaro(flmV,alpha1)<<" "<<Cesaro(flmV,alpha2)<<std::endl;
    };
    evV.resize(0); phEV.resize(0); phOV.resize(0); dsV.resize(0); val0V.resize(0); val1V.resize(0); val2V.resize(0); flmV.resize(0); glmV.resize(0); rflmV.resize(0); bratV.resize(0);
    rflmV.resize(69);
    std::cout<<"Done with "<<wprev.str(3)<<"\r";
  };
  //Main loop
  while(std::getline(in,line)) {
    vline=string_split(' ',line);
    int s=std::stoi(vline[0]), l=std::stoi(vline[1]), m=std::stoi(vline[2]);
    Arb w(vline[3]), a(vline[4]), g=w*a, ev(vline[5]), rec=reC(m,g,ev); Acb nu(vline[6],vline[7]), brat(vline[8],vline[9]);
    wfin=w;
    if(!isnan(wprev) && wprev!=w) {//Write to output after series reduction.
      flush();
    };
    wprev=w;
    Arb ds2;
    Acb phE, phO, flm, glm, rflm, val0, val1, val2;
    phE=mpow(l+1)*Acb(rec,12*w)*brat/Acb(16*pow(w,4),zero);
    phO=mpow(l+1)*Acb(rec,-12*w)*brat/Acb(16*pow(w,4),zero);
    if(g==0) {
      val0=cdsYlm(s, l, m, zero,zero,cache); val1=cdsYlm(s, l,  m, th, ph,cache); val2=cdsYlm(s, l, m, arb_pi()-th,  ph,cache);
      rflm=Acb(zero,-arb_pi()/w)*(phE+phO-c2)*val0; rflmV[l-2]=rflm;
    } else {
      auto SPEXP=eigen_vec_din(s,l,m,g);
      auto coeff=std::get<0>(SPEXP);
      auto llow=std::get<1>(SPEXP);
      for(size_t i=0;i<coeff.size();i++) {
        val0=val0+Acb(coeff[i],zero)*cdsYlm(-2,i+llow,m,zero,zero,cache);
      };
      for(size_t i=0;i<coeff.size();i++) {
        val1=val1+Acb(coeff[i],zero)*cdsYlm(-2,i+llow,m,th,ph,cache);
      };
      for(size_t i=0;i<coeff.size();i++) {
        val2=val2+Acb(coeff[i],zero)*cdsYlm(-2,i+llow,m,arb_pi()-th,ph,cache);
      };
      Acb raw=Acb(zero,-arb_pi()/w)*(phE+phO-c2)*val0;
      for(size_t i=0;i<coeff.size();i++) {
        if(llow+i-2>=0 && llow+i-2<69) {
          rflmV[llow+i-2]=rflmV[llow+i-2]+Acb(coeff[i],zero)*raw;
        }
      }
    }
    flm=Acb(zero,-arb_pi()/w)*(phE+phO-c2)*val0*val1; glm=mpow(l)*Acb(zero,-arb_pi()/w)*(phE-phO)*val0*val2;
    ds2=(one-pow(abs(phE),2))*pow(abs(val0),2)*two*two*arb_pi()*arb_pi()/(w*w);
    dsV.emplace_back(ds2); evV.emplace_back(ev);
    phEV.emplace_back(phE); phOV.emplace_back(phO); val0V.emplace_back(val0); val1V.emplace_back(val1); val2V.emplace_back(val2); flmV.emplace_back(flm); glmV.emplace_back(glm);
    bratV.emplace_back(brat);
  };
  flush();
  std::cout<<std::endl;
}

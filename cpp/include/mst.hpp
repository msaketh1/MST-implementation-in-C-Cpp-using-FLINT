/*
 * mst.hpp - Mano-Suzuki-Takasugi (MST) method for the Teukolsky equation in C++
 *
 * A port of parts of the Black Hole Perturbation Toolkit (https://bhptoolkit.org,
 * MIT License) from Mathematica to C++, written with the Arb and Acb wrapper
 * classes of arb.hpp. Conventions: G = c = M = 1, a is the spin, w the frequency,
 * g = a*w. The working precision (in bits) is the global variable gprec.
 */
#pragma once
#include "arb.hpp"
#include "int_op.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigenvalues>
#include <eigen3/Eigen/Sparse>

/* ---- Root finding and continued fractions ---- */

inline std::tuple<Arb,Arb> secant(std::function<Arb(Arb)> f,Arb x0, int max=1000) {
  Arb xPrev=x0;
  Arb sft("1e-"+std::to_string(precD/2));
  Arb xCurr=x0+sft;
  std::tuple<Arb,Arb> res(xCurr,f(xCurr));
  if(xCurr==xPrev) {
    std::cerr<<"Need larger shift"<<std::endl;
    return res;
  }
  Arb xNext;
  for(int i=0; i< max;++i) {
    Arb fPrev=f(xPrev);
    Arb fCurr=f(xCurr);
    if(fCurr==zero) {
      return std::tuple<Arb,Arb>(xNext,f(xNext));//converged;
    } else if(fCurr==fPrev) {
      std::cerr<<"Denominator too small, method fails!"<<i;
      return res;
    }
    xNext=xCurr-fCurr*(xCurr-xPrev)/(fCurr-fPrev);
    xPrev=xCurr;
    xCurr=xNext;
    res = std::tuple<Arb,Arb>(xCurr,f(xCurr));
  }
  std::cerr<<"Maximum iterations reached, failed to converge"<<std::endl;
    return res;
}

inline Arb CFIAr(std::function<Arb(int)>& a, std::function<Arb(int)>& b, int n0,int max=500) {
  int min=0; //Minimum iterations to avoid getting stuck at recurring values.
  Arb ores=zero;
  Arb tiny("1e-"+std::to_string(2*precD));
  Arb fm1=(b(n0-1)==0) ? tiny : b(n0-1);
  Arb Cm1=fm1;
  Arb Dm1=zero;
  Arb norm=fm1;
  for(int i=n0;i<n0+max; i++) {
    Dm1=b(i)+a(i)*Dm1;
    Dm1=(Dm1==0) ? tiny : Dm1;
    Cm1=b(i)+a(i)/Cm1;
    Cm1=(Cm1==0) ? tiny : Cm1;
    Dm1=one/Dm1;
    ores=Cm1*Dm1;
    fm1=fm1*ores;
    if(i>n0+min && ores==1) {return fm1-norm;};
  }
  std::cerr<<"Maximum iterations reached, failed to converge CF"<<std::endl;
  return fm1-norm;
}

inline Acb CFIAc(std::function<Acb(int)>& a, std::function<Acb(int)>& b, int n0,int max=500) {
  int min=0; //Minimum iterations to avoid getting stuck at recurring values.
  Acb ores=c0;
  Acb tiny(Arb("1e-"+std::to_string(2*precD)),0);
  Acb fm1=(b(n0-1)==c0) ? tiny : b(n0-1);
  Acb Cm1=fm1;
  Acb Dm1=c0;
  Acb norm=fm1;
  for(int i=n0;i<n0+max; i++) {
    Dm1=b(i)+a(i)*Dm1;
    Dm1=(Dm1==c0) ? tiny : Dm1;
    Cm1=b(i)+a(i)/Cm1;
    Cm1=(Cm1==c0) ? tiny : Cm1;
    Dm1=c1/Dm1;
    ores=Cm1*Dm1;
    fm1=fm1*ores;
    if(i>n0+min && ores==c1) {return fm1-norm;};
  }
  std::cerr<<"Maximum iterations reached, failed to converge CF"<<std::endl;
  return fm1-norm;
}

// Forward recurrence for A_n/B_n, as CF in the toolkit

inline Acb nCFIAc(std::function<Acb(int)>& a, std::function<Acb(int)>& b, int n0, int max=500) {
  Acb am2(c1); Acb bm2(c0); Acb am1(c0); Acb bm1(c1);
  Acb tm1(c0); Acb tm2(c0); Acb pres(c0); Acb res(c1);
  for(int i=n0;i<max+n0;i++) {
    tm1=am1; tm2=bm1;
    am1=b(i)*am1+a(i)*am2; bm1=b(i)*bm1+a(i)*bm2;
    am2=tm1; bm2=tm2;
    res=am1/bm1; if(i-n0<500 && n0==-1) { res.show();};
    if(res==pres) {if(n0==-1) {std::cout<<"converged at ";res.show();};return res;};
    pres=res;
  }
  std::cerr<<"Maximum iterations reached, failed to converge CF";
  return res;
}

// Fixed number of terms, no convergence warning (terminating fractions)

inline Arb CFIAr(int n0, int max, std::function<Arb(int)>& a, std::function<Arb(int)>& b) {
  int min=0; //Minimum iterations to avoid getting stuck at recurring values.
  Arb ores=zero;
  Arb tiny("1e-"+std::to_string(2*precD));
  Arb fm1=(b(n0-1)==0) ? tiny : b(n0-1);
  Arb Cm1=fm1;
  Arb Dm1=zero;
  Arb norm=fm1;
  for(int i=n0;i<n0+max; i++) {
    Dm1=b(i)+a(i)*Dm1;
    Dm1=(Dm1==0) ? tiny : Dm1;
    Cm1=b(i)+a(i)/Cm1;
    Cm1=(Cm1==0) ? tiny : Cm1;
    Dm1=one/Dm1;
    ores=Cm1*Dm1;
    fm1=fm1*ores;
    if(i>n0+min && ores==1) {return fm1-norm;};
  }
  return fm1-norm;
}

/* ---- Spheroidal eigenvalue (SpinWeightedSpheroidalHarmonics) ---- */

// Matrix elements of the spherical expansion

inline double khat(int ss,int ll,int mm,double g) {
  double s(ss); double l(ll); double m(mm);
  double ret;
  if(l==0 && m==0) {
    ret=g*g/3.0;
  } else {
    ret=-l*(1.0+l) + (2.0*m*s*s*g)/(l + l*l) + (1.0/3.0)*(1.0 + (2.0*(l+l*l-3.0*m*m)*(l+l*l-3.0*s*s))/(l*(-3.0+l+2.0*2.0*2.0*l*l+2.0*2.0*l*l*l))) * g*g;
  }
  if(isnan(ret)) std::cerr<<"khat err at "<<ss<<ll<<mm<<std::endl;
  return ret;
}

inline double k2(int ss, int ll, int mm, double g) {
  double s(ss); double l(ll); double m(mm);
    double ret=(sqrt((1.0+l-m)*(2.0+l-m)*(1.0+l+m)*(2.0+l+m)*(1.0+l-s)*(2.0+l-s)*(1.0+l+s)*(2.0+l+s)/((1.0+2.0*l)*(2.0+3.0+2.0*l))) * g*g)/((1.0+l)*(2.0+l)*(3.0+2.0*l));
    if(isnan(ret)) std::cerr<<"k2 err at "<<ss<<" "<<" "<<ll<<" "<<mm<<std::endl;
    return ret;
}

inline double kT2(int ss, int ll, int mm, double g) {
  double s(ss); double l(ll); double m(mm);
  double ret;
  if (ll == 0 && mm == 0) {
    ret= -2.0*s*sqrt((1.0-s*s)/3.0) * g;
  } else {
    ret= -(2.0*s*sqrt(((1.0+2.0*l+l*l-m*m)*(1.0+2.0*l+l*l-s*s))/(3.0+double(8)*l+double(4)*l*l)) * g * (2.0*l+l*l+m*g)) / (l*(2.0+3.0*l+l*l));
  }
  if(isnan(ret)) std::cerr<<"kT2 err at "<<s<<l<<m<<std::endl;
  return ret;
}

using Etrd = Eigen::Triplet<double>;
using vEtrd = std::vector<Eigen::Triplet<double>>;

// Double-precision eigenvalue from the spherical expansion

inline double eigen_guess(int s,int l,int m, Arb g,int size=0) {
  //Inputs
  double gg=std::stod(g.str());
  int nupr=static_cast<int>(std::ceil(abs((3.0/2.0)*gg)))+5; int nup=(nupr>size) ? static_cast<unsigned int>(nupr) : static_cast<size_t>(size);
  int lmin= (abs(s)>abs(m)) ? abs(s) : abs(m); int ndwn = (l-lmin<nup) ? l-lmin : nup; int N=nup+ndwn+1;
  vEtrd alldiag; alldiag.reserve(5*N-6);
  for (int i=0;i<N;i++) {
    alldiag.emplace_back(Etrd(i,i,khat(s,l-ndwn+i,m,gg)));
    if(i>=2) alldiag.emplace_back(Etrd(i,i-2,k2(s,l-ndwn+i-2,m,gg)));
    if(i>=1) alldiag.emplace_back(Etrd(i,i-1,kT2(s,l-ndwn+i-1,m,gg)));
    if(i<=N-2) alldiag.emplace_back(Etrd(i,i+1,kT2(s,l-ndwn+i,m,gg)));
    if(i<=N-3) alldiag.emplace_back(Etrd(i,i+2,k2(s,l-ndwn+i,m,gg)));
  }
  Eigen::SparseMatrix<double> A(N,N); A.setFromTriplets(alldiag.begin(),alldiag.end());
  Eigen::SelfAdjointEigenSolver<Eigen::SparseMatrix<double>> es;
  es.compute(A);
  es.eigenvalues();
  double ev=-es.eigenvalues()[nup]-s*(s+1);
  return ev;
}

// Eigenvalue from Leaver's continued fraction, starting from eigen_guess

inline Arb SWSHEVL(int l, int m, Arb g, int s =-2) {
  Arb Aini(eigen_guess(s,l,m,g));
  int nInv = l-std::max(abs(m),abs(s));
  int al=abs(m+s);
  int be=abs(m-s);
  std::function<Arb(int)> fa=[al,be,s,g](int n) {return (-4*g*(n+al+1)*(n+be+1)*((n)+(al+be)/(2)+(1+s)))/(((2*n+al+be+2))*((2*n+al+be+3))) ;};
  std::function<Arb(int,Arb)> fb=[al,be,s,g,m](int n, Arb A) {return A + (s*(s+1))+g*g-(Arb(n)+Arb(al+be)/two)*(Arb(n)+Arb(al+be)/(two)+(one))+(8*m*s*s)*g/((2*n+al+be)*(2*n+al+be+2));};
  std::function<Arb(int)>  fg=[al,be,s,g](int n) {return (g*(4*n*(n+al+be))*((n)+(al+be)/(2)-(s)))/(((2*n+al+be-1)*(2*n+al+be)));};
  std::function<Arb(Arb)> RHS=[&fa,&fb,&fg,nInv](Arb Ax) {
    std::function<Arb(int)> f1 = [&fa,&fg](int n) {return -fa(n-1)*fg(n);};
    std::function<Arb(int)> f2 = [&Ax,&fb](int n) {return fb(n,Ax);};
    return -CFIAr(f1,f2,(nInv+1));};
  std::function<Arb(Arb)> LHS=[&fa,&fb,&fg,nInv](Arb Ax) {
    std::function<Arb(int)> f1= [&fa,&fg,nInv](int n) {return -fa(nInv-n)*fg(nInv-n+1);};
    std::function<Arb(int)> f2= [&fb,&Ax,nInv](int n) {return fb(nInv-n,Ax);};
    return fb(nInv,Ax)+CFIAr(1,nInv,f1,f2);};
  auto diff=[LHS,RHS](Arb Ax) {return LHS(Ax)-RHS(Ax);};
  return (std::get<0>(secant(diff,Aini)))-2*m*g+g*g;
}

/* ---- Renormalised angular momentum (RenormalizedAngularMomentum, monodromy method) ---- */

// The number of terms grows by 30% until Im(cos 2 pi nu) is consistent with zero

inline Acb numon_ad_alt(Arb w, Arb a, Arb ev, int ss, int ll, int mm, size_t nmax=25, size_t Nmax=600) {
  Acb eps(2*w,0.0); Acb k(sqrt(one-a*a),0.0);
  Acb s(ss,0); Acb l(ll,0); Acb m(mm,0); Acb cev(ev,zero); Acb t=(eps-m*Acb(a,0.0))/k;
  using vAcb = std::vector<Acb>;
  Acb gch=c1-s-ci*(eps+t); Acb dch=c1+s+ci*(eps-t); Acb ech=ci*c2*eps*k; Acb achech=c1-s+ci*eps-ci*t; Acb qch=s*(c1+s)-eps*eps+cev+t*t+ci*(c1-c2*s)*eps*k+ci*t;
  Acb u1c=achech-(gch+dch); Acb u2c=-achech;
  //Recurrences
  vAcb va1; va1.reserve(Nmax+1); vAcb va2; va2.reserve(Nmax+1); vAcb vp1m2; vp1m2.reserve(Nmax+1); vAcb vp2m1; vp2m1.reserve(Nmax+1);
  va1.emplace_back(c1); va2.emplace_back(c1); vp1m2.emplace_back(c1); vp2m1.emplace_back(c1);
  std::function<Acb(size_t)> compute = [&va1,&va2,&vp1m2,&vp2m1,&achech,&gch,&dch,&ech,&qch,&u1c,&u2c](size_t no) {
    Acb sp1=achech*achech+achech*c1; Acb n(static_cast<int>(va1.size())-1,0); Acb sp2 =-gch-dch+ech;Acb sp3=-c1-sp2; Acb sp4=ech-dch*ech-qch; Acb sp5=achech+c1-dch; Acb sp6=achech+c2-gch-dch;
    for(size_t i=va1.size();i<no+1;++i) {
      n=n+c1;
      if(i==1) {
        va1.emplace_back(-((sp1+achech*(-c2*n+sp2)+(n*n+n*sp3+sp4))*va1[i-1])/n);
      } else {
        va1.emplace_back((((sp5-n)*(sp6-n)*ech)*va1[i-2])/n-((sp1+achech*(-c2*n+sp2)+(n*n+n*sp3+sp4))*va1[i-1])/n);
      };
    };
    Acb spb1=achech*achech-qch+gch+dch; Acb spb2=sp3 + c2; Acb spb3=-ech-achech; Acb spb4=spb1+spb3+achech*sp2; Acb spb5 = achech-c1-gch;
    n=Acb(static_cast<int>(va2.size())-1,0);
    for(size_t i=va2.size();i<no+1;++i) {
      n=n+c1;
      if(i==1) {
        va2.emplace_back(((n*n-n*(spb2)+spb4+achech*c2*n)*va2[i-1])/n);
      } else {
        va2.emplace_back(-(((achech-c2+n)*(n+spb5)*ech)*va2[i-2])/n+((n*n-n*(spb2)+spb4+achech*c2*n)*va2[i-1])/n);
      };
    };
    n=Acb(static_cast<int>(vp1m2.size())-1,0);
    for(unsigned int i =vp1m2.size();i<no+1;++i) {
      n=n+c1;
      vp1m2.emplace_back(vp1m2[i-1]*(-u2c+u1c+n-c1));
    };
    n=Acb(static_cast<int>(vp2m1.size())-1,0);
    for(unsigned int i =vp2m1.size();i<no+1;++i) {
      n=n+c1;
      vp2m1.emplace_back(vp2m1[i-1]*(u2c-u1c+n-c1));
    }
    Acb norm2=-cpi()/((u2c-u1c)*sin(cpi()*(u2c-u1c)));
    auto a1s=[&vp1m2,&va1,no](unsigned int n) {
      Acb sum=c0;
      for(unsigned int i=0; i<=roof(n); i++) {
        sum=sum+vp1m2[n-i]*(va1[i]/va1[no]);
      }
      return sum;
    };
    auto a2s=[&vp2m1,&va2,norm2,no](unsigned int n) {
      Acb sum=c0;
      for(unsigned int i=0; i<=roof(n); i++) {
        sum=sum+Acb(mpow(i),0)*vp2m1[n-i]*(va2[i]/va2[no]);
      }
      return norm2*sum;
    };
    auto cnu = [&a1s,&a2s,u1c,u2c](unsigned int no) {
      return cos(cpi()*(u1c-u2c))+(c2*cpi()*cpi())*Acb(mpow(no-1),0)/(a1s(no)*a2s(no));
    };
    return cnu(no);
  };
  Acb pout=compute(nmax);
  while(abs(pout.Im())!=0) {
    nmax=static_cast<size_t>(std::ceil(13.0*nmax/10.0));
    if(nmax>=Nmax) {
      std::cerr<<"Increase Nmax or decrease tolerance."<<std::endl;
      break;
    }
    pout=compute(static_cast<size_t>(nmax));
  }
  if(pout.Re()<-1) {
    return c1/c2+Acb(0,acosh(-pout.Re()))/(c2*cpi());
  } else if(pout.Re()>1) {
    return  -Acb(0,acosh(pout.Re()))/(c2*cpi());
  } else {
    return l - Acb(acos(pout.Re()),0)/(c2*cpi());
  }
}

/* ---- MST coefficients and B_ref/B_inc (MST.m) ---- */

using vAcb=std::vector<Acb>;

// Pochhammer symbols (x)_n for n = 0, ..., nmax (or 0, ..., -|nmax|)

inline void pocham(vAcb& fill,const Acb &x,int nmax) {
  int abs_nmax = std::abs(nmax); fill[0]=c1;
  for (int i = 1; i <= abs_nmax; i++) {
      Acb ii(i,0);
      fill[i] = fill[i-1] * (nmax >= 0 ? (x + ii-fill[0]) : c1 / (x - ii));
  }

}

// Products of Pochhammer symbols over n!; pos[j] selects numerator or denominator

inline void pocham(vAcb& fill,const vAcb & x, const std::vector<bool> & pos,int nmax) {
  int abs_nmax = std::abs(nmax);
  int size2= static_cast<int>(x.size());
  Acb prod=c1;
  fill[0]=c1;
  for (int i = 1; i <= abs_nmax; i++) {
      Acb ii(i,0);
      for(int j=0;j<size2;j++) {
        if(nmax>0)  prod=prod*((pos[j]) ? (x[j]+ii-c1) : c1/(x[j]+ii-c1));
        else prod= prod*((pos[j]) ? c1/(x[j]-ii) : (x[j]-ii));

      }
      fill[i] = fill[i-1]*prod/(ii);
      prod=c1;
  }

}

// B_ref/B_inc for given eigenvalue ev and nu; NaN if a sum is not accurate to tol

inline Acb an_gen(Arb& w, Arb& a,Arb& ev, Acb& nu, int ss= -2, int ll=2, int mm=2, int nmax=200, int nrmax=100, Arb tol=Arb("1e-15")) {
  Acb s(ss,0); Acb m(mm,0); Acb cev(ev,zero); Acb ca(a,0);
  Acb mnu(-c1-nu);
  Acb eps(2*w,0); Acb k(sqrt(one-a*a),0); Acb t=((eps-m*ca)/k); Arb l(ll); int szmax(nmax+1); Acb epp((eps+t)/c2); Acb epk=eps*k;
  vAcb alp(szmax,cnan()); vAcb alm(szmax,cnan()); vAcb blp(szmax,cnan()); vAcb blm(szmax,cnan()); vAcb glp(szmax,cnan()); vAcb glm(szmax,cnan());
  auto aln = [&alp,&alm,&k,&eps,&t,s,l,m,&nu,&mnu](int nn, Acb& nuf) {
    if(nu==nuf) {
      if(nn<0 ||nn>=static_cast<int>(alp.size())) {
        std::cerr<<"No space."<<alp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(alp[nn]))) {
        return alp[nn];
      }
    } else if (nuf==mnu) {
      if(nn<0 || nn>=static_cast<int>(alm.size())) {
        std::cerr<<"No space."<<alp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(alm[nn]))) {
        return alm[nn];
      }
    }
    Acb n(nn,0);
    Acb ret=ci*eps*k*(n+nuf+c1+s+ci*eps)*(n+nuf+c1+s-ci*eps)*(n+nuf+c1+ci*t)/((n+nuf+c1)*(c2*n+c2*nuf+c3));
    if(nu==nuf) {alp[nn]=ret;} else if(mnu==nuf) {alm[nn]=ret;}
    return ret;
  };
  auto bln = [&blp,&blm,&cev,&eps,&a,s,l,m,nu,mnu](int nn, Acb& nuf) {
    if(nu==nuf) {
      if(nn<0 ||nn>=static_cast<int>(blp.size())) {
        std::cerr<<"No space."<<blp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(blp[nn]))) {
        return blp[nn];
      }
    } else if (nuf==mnu) {
      if(nn<0 || nn>=static_cast<int>(blm.size())) {
        std::cerr<<"No space."<<blp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(blm[nn]))) {
        return blm[nn];
      }
    }
    Acb n(nn,0); Acb ca(a,0);
    Acb ret=-cev-s*(s+c1)+(n+nuf)*(n+nuf+c1)+eps*eps+eps*(eps-m*ca)+(eps*(eps-m*ca)*(s*Acb(s)+eps*eps))/((n+nuf)*(n+nuf+c1));
    if(nu==nuf) {blp[nn]=ret;} else if(nuf==mnu) {blm[nn]=ret;};
    return ret;
  };
  auto gln = [&glp,&glm,&eps,&k,&t,s,l,m,nu,mnu](int nn, Acb& nuf) {
    if(nu==nuf) {
      if(nn<0 ||nn>=static_cast<int>(glp.size())) {
        std::cerr<<"No space."<<glp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(glp[nn]))) {
        return glp[nn];
      }
    } else if (nuf==mnu) {
      if(nn<0 || nn>=static_cast<int>(glm.size())) {
        std::cerr<<"No space."<<glp.size()<<std::endl;
        return cnan();
      } else if(!(isnan(glm[nn]))) {
        return glm[nn];
      }
    }
    Acb n(nn,0);
    Acb ret=-ci*eps*k*(n+nuf-s+ci*eps)*(n+nuf-s-ci*eps)*(n+nuf-ci*t)/((n+nuf)*(c2*n+c2*nuf-c1));
    if(nuf==nu) {glp[nn]=ret;} else if(nuf==mnu) {glm[nn]=ret;};
    return ret;
  };
  vAcb anp(nrmax+1,c0);
  vAcb anm(nrmax+1,c0);
  anp[0]=c1;
  std::function<Acb(int)> f1 = [&aln,&gln,&nu](int k) {return -aln(k-1,nu)*gln(k,nu);};
  std::function<Acb(int)> f2 = [&bln,&nu](int k) {return bln(k,nu);};
  for(int i=1;i<=nrmax; ++i) {
    if(1>0) {
      anp[i]=anp[i-1]*CFIAc(f1,f2,i)/aln(i-1,nu);
    } else {
      anp[i]=-(gln(i-1,nu)*anp[i-2])/aln(i-1,nu)-(bln(i-1,nu)*anp[i-1])/aln(i-1,nu);
    }
    if(abs(anp[i].rel_err())>tol) return cnan();
    if(anp[i]==c0 && anp[i-1]==c0) break;
  };
  Acb comp=-(aln(0,nu)*anp[1]+bln(0,nu)*anp[0])/gln(0,nu);
  std::function<Acb(int)> g1 = [&aln,&gln,&mnu](int k) {return -aln(k-1,mnu)*gln(k,mnu);};
  std::function<Acb(int)> g2 = [&bln,&mnu](int k) {return bln(k,mnu);};
  anm[0]=c1;
  for(int i=1;i<=nrmax; ++i) {
    anm[i]=anm[i-1]*nCFIAc(g1,g2,i)/aln(i-1,mnu);
    if(i==1) {
      if(!(anm[1]==comp)) {return cnan();};
    }
    if(abs(anm[i].rel_err())>tol) {
      anm[i].show();
      return cnan();
    };
    if(anm[i]==c0 && anm[i-1]==c0) break;
  };
  Acb sum1p(c0);
  Acb prev(c0);
  for(int i=0;i<=nrmax;++i) {
    sum1p=sum1p+anp[i];
    if(sum1p==prev) {
      if(abs(sum1p.rel_err()) >= tol) {return cnan();};
      break;
    }
    prev=sum1p;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sum1p"<<std::endl;
  }
  Acb sum1m(c0); prev=c0;
  for(int i=1;i<=nrmax;++i) {
    sum1m=sum1m+anm[i];
    if(sum1m==prev) {
      if(abs(sum1m.rel_err())  >= tol) {return cnan();};
      break;
    }
    prev=sum1m;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sum1m"<<std::endl;
  }
  Acb sum1(sum1p+sum1m);
  vAcb poch1(nrmax+1); pocham(poch1,nu+c1+s-ci*eps,nrmax); vAcb poch2(nrmax+1); pocham(poch2,nu+c1-s+ci*eps,nrmax);
  vAcb poch1m(nrmax+1); pocham(poch1m,nu+c1+s-ci*eps,-nrmax); vAcb poch2m(nrmax+1); pocham(poch2m,nu+c1-s+ci*eps,-nrmax);
  Acb sum2; Acb sum2p=c0; Acb sum2m=c0; prev=c0;
  for(int i=0;i<=nrmax;++i) {
    sum2p=sum2p+anp[i]*poch1[i]/poch2[i]*Acb(mpow(i),0);
    if(sum2p==prev) {
      if(abs(sum2p.rel_err()) >= tol) {return cnan();};
      break;
    }
    prev=sum2p;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sum2p"<<std::endl;
  }
  prev=c0;
  for(int i=1;i<=nrmax;++i) {
    sum2m=sum2m+anm[i]*poch1m[i]/poch2m[i]*Acb(mpow(i),0);
    if(sum2m==prev) {
      if(abs(sum2m.rel_err()) >= tol) {return cnan();};
      break;
    }
    prev=sum2m;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sum2m"<<std::endl;
  }
  sum2=(sum2p+sum2m);
  auto genx = [s,eps,t](const Acb &nux) {return vAcb({c1+s+ci*eps+nux, c1+c2*nux,c1+nux+ci*t,c1-s-ci*eps+nux,c1+nux-ci*t});};
  auto genxd = [s,eps,t](const Acb &nux) {return vAcb({c1+s-ci*eps+nux, c1-s+ci*eps+nux,c2+c2*nux});};
  vAcb x=genx(nu);
  vAcb x2=genx(-nu-c1);
  std::vector<bool> ord({1,1,1,0,0});
  Acb basep = Gamma(x[0])*Gamma(x[1])*Gamma(x[2])/(Gamma(x[3])*Gamma(x[4]));
  Acb basep2 = Gamma(x2[0])*Gamma(x2[1])*Gamma(x2[2])/(Gamma(x2[3])*Gamma(x2[4]));
  vAcb pochKvu(nrmax+1); pocham(pochKvu,x,ord,nrmax);
  vAcb pochKv2u(nrmax+1); pocham(pochKv2u,x2,ord,nrmax);
  std::vector<bool> ordm({1,0,0});
  vAcb pochKvd(nrmax+1); pocham(pochKvd,genxd(nu),ordm,-nrmax);vAcb pochKv2d(nrmax+1); pocham(pochKv2d,genxd(-nu-c1),ordm,-nrmax);
  Acb sumKvu(c0); prev=c0;
  for(int i=0;i<=nrmax;++i) {
    sumKvu=sumKvu+anp[i]*pochKvu[i]*Acb(mpow(i),0);
    if(sumKvu==prev) {
      if(abs(sumKvu.rel_err())>=tol) {return cnan();};
      break;
    }
    prev=sumKvu;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sumKvu"<<std::endl;
  }
  sumKvu=sumKvu*basep;
  prev=c0; Acb sumKvd(c0);
  for(int i=0;i<=nrmax;++i) {
    sumKvd=sumKvd+anm[i]*pochKvd[i]*Acb(mpow(i),0);
    if(sumKvd==prev) {
      if(abs(sumKvd.rel_err())>=tol) {return cnan();};
      break;
    }
    prev=sumKvd;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sumKvd"<<std::endl;
  }
  //Final pair of sums
  Acb sumKv2u(c0); prev=c0;
  for(int i=0;i<=nrmax;++i) {
    sumKv2u=sumKv2u+anm[i]*pochKv2u[i]*Acb(mpow(i),0);
    if(sumKv2u==prev) {
      if(abs(sumKv2u.rel_err())>=tol) {
        return cnan();
      }
      break;
    }
    prev=sumKv2u;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sumKv2u"<<std::endl;
  }
  sumKv2u=sumKv2u*basep2;
  prev=c0; Acb sumKv2d(c0);
  for(int i=0;i<=nrmax;++i) {
    sumKv2d=sumKv2d+anp[i]*pochKv2d[i]*Acb(mpow(i),0);
    if(sumKv2d==prev) {
      if(abs(sumKv2d.rel_err())>=tol) {
        return cnan();
      }
      break;
    }
    prev=sumKv2d;
    if(i==nrmax) std::cerr<<"insufficient tolerance for sumKv2d"<<std::endl;
  }
  //All sums consistent, now to combine them;
  Acb pfAplus=-pow(Acb(4,0),s-ci*eps)*exp(ci*cpi()*nu)*Gamma(c1-s+ci*eps+nu)/Gamma(c1+s-ci*eps+nu);
  Acb pfKv1a=pow(epk*c2,-c2*nu-c1)*Gamma(-Acb(s)+ci*eps-nu)*Gamma(s+ci*eps-nu)*Gamma(c2+c2*nu)*Gamma(-nu+ci*t);
  Acb pfKv1b=Gamma(-c2*nu)*Gamma(c1-Acb(s)+ci*eps+nu)*Gamma(c1+Acb(s)+ci*eps+nu)*Gamma(c1+nu+ci*t);
  Acb Aplus=pfAplus*sum1; Acb Aminus=sum2; Acb Kv1=(pfKv1a/pfKv1b)*(sumKvu/sumKvd); Acb Kv2=sumKv2u/sumKv2d;
  Acb Arat=Aplus/Aminus; Acb Krat=Kv1/Kv2;
  Acb num=Krat+ci*exp(ci*cpi()*nu); Acb sinr=ci*exp(-ci*nu*cpi())*sin(cpi()*(nu-s+ci*eps))/(sin(cpi()*(nu+s-ci*eps))); Acb den=Arat*(Krat-sinr); Acb fac =Acb(cpow(w,-2*ss),0)*exp(ci*eps*(k-c1)+c2*ci*eps*log(eps));
  Acb ret=(num/den)*fac;
  return ret;
}

// Eigenvalue, nu and B_ref/B_inc from scratch, raising the precision until the
// relative error is below tols

inline Acb Brat_ad(std::string ws, std::string as, int l,int m, Arb& ev_fill, Acb& nu_fill,int& req_prec, std::string tols="1e-15", int nu_sc=4,int &start=gprec, int prec_max=2000, int nmax=800, int nrmax=400, int nurmax=4000,int nurrmax=200) {
  int s=-2; Acb brat(cnan()); Arb tol(tols); int store=start;
  while((isnan(brat) || (abs(brat.rel_err())>=tol)) && (start<prec_max)) {
    Arb x(ws); Arb y(as);
    ev_fill=SWSHEVL(l,m,x*y,s);
    if(abs(ev_fill.rel_err())>=tol) {
      start=(13*start/10);
      continue;
    }
    int prec=static_cast<int>(log10(2)*(start));
    Arb tol_nu("1e-"+std::to_string(prec/nu_sc));
    nu_fill=numon_ad_alt(x,y,ev_fill,s,l,m,nurrmax,nurmax);
    if(abs(nu_fill.rel_err())>=tol_nu) {
      start=(13*start/10);
      continue;
    }
    brat=an_gen(x,y,ev_fill,nu_fill,s,l,m,nmax,nrmax,tol);
    start=(13*start/10);
  }
  req_prec=(10*start/13);
  start=store;
  return brat;
}

/* ---- Series reduction, on-axis (s = -2, m = 2) ---- */

inline void series_redux_oa_2(std::vector<Acb>& ref) {
  int jmin = 2;
  int jmax = ref.size() + 1;
  if (jmin == jmax) return;

  int m = 2;

  auto I0 = [](int j, int m) {
    return (two * m) / (j * (j + one));
  };
  auto Ip = [](int j, int m) {
    return sqrt((-two * two + j * j) * (j * j - m * m) /
        (j * j * (-one + two * two * j * j)));
  };
  auto Im = [](int j, int m) {
    Arb fac1 = (-Arb(4) + (j + one) * (j + one));
    Arb fac2 = (one + j - m) * (one + j + m);
    Arb fac3 = (one + j) * (one + j) * (three + 8 * j + 4 * j * j);
    return sqrt(fac1 * fac2 / fac3);
  };
  Acb prv, tmp;
  for (int i = 0; i < static_cast<int>(ref.size()); ++i) {
    int j = jmin + i;
    tmp = ref[i];
    ref[i] = ref[i] * (c1 - Acb(I0(j, m), zero));

    if (j == jmin) {
      // first element
      ref[i] = ref[i] - ref[i + 1] * Acb(Im(j, m), zero);
    } else if (j == jmax) {
      // last element
      ref[i] = ref[i] - prv * Acb(Ip(j, m), zero);
    } else {
      // middle elements
      ref[i] = ref[i]
        - prv * Acb(Ip(j, m), zero)
        - ref[i + 1] * Acb(Im(j, m), zero);
    }
    prv=tmp;
  }
}

inline void series_redux_oa(std::vector<Acb>& ref, int n) {
  for(int i=0;i<n;i++) {
    series_redux_oa_2(ref);
  }
}

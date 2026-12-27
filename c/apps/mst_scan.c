/*
 * mst_scan - scattering phases and partial-wave coefficients over a frequency grid
 *
 * For w = w0 + k*dw, k = 0, ..., N and lmin <= l <= lmax this writes two tables:
 *   cMST_brat_*.txt  lambda, nu, B_ref/B_inc, the phases of both parities and the
 *                    contribution to the absorption cross section, for each mode
 *   cMST_fg_*.txt    coefficients of the scattering amplitudes f and g for a
 *                    gravitational wave of unit amplitude incident at angle gamma to
 *                    the spin axis, re-expanded in spherical harmonics
 * With on-axis = 1 only m = 2 is computed, which is all that contributes for gamma = 0.
 */
#include "mst.h"
#include "mst_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>

int main(int argc, char* argv[]) {
  if (argc<11) {
    fprintf(stderr, "Usage: %s lmin lmax w0 dw N a gamma precision target-precision on-axis [outdir]\n"
                    "  e.g. %s 2 70 0.1 0.1 10 0.8 0 128 100 1 results\n", argv[0], argv[0]);
    return 1;
  }
  slong prec=atoi(argv[8]);
  int lmin=atoi(argv[1]);
  int lmax = atoi(argv[2]);
  int s=-2;
  char* w=argv[3];
  char* a=argv[6];
  int tolbits=atoi(argv[9]);
  char* dw=argv[4];
  int w_nmax=atoi(argv[5]);
  char* gam=argv[7];
  int seednu=150;
  int size=1000;
  int toggle=atoi(argv[10]);
  int esize=size*2;
  double scale=1.5;
  char outname[512];
  char outname2[512];
  const char* outdir=(argc>11) ? argv[11] : ".";
  mkdir(outdir, 0777);
  snprintf(outname, sizeof(outname), "%s/cMST_brat_oa_%d_gam_%s_lmin_%d_lmax_%d_wmin_%s_dw_%s_pts_%d_spin_%s.txt",
           outdir, toggle, gam, lmin, lmax, w, dw, w_nmax, a);
  snprintf(outname2, sizeof(outname2), "%s/cMST_fg_oa_%d_gam_%s_lmin_%d_lmax_%d_wmin_%s_dw_%s_pts_%d_spin_%s.txt",
           outdir, toggle, gam, lmin, lmax, w, dw, w_nmax, a);
  FILE* out=fopen(outname, "w");
  FILE* out2=fopen(outname2, "w");
  if (out==NULL || out2==NULL) {
    fprintf(stderr, "Cannot write to %s\n", outdir);
    return 1;
  }

  double wold=atof(w);
  double wsft=atof(dw);
  double wcurr=wold;
  guess_vec sphexp={0.0, NULL, 0, 0, 0};
  arb_t eva;
  arb_init(eva);
  acb_t nu;
  acb_init(nu);
  acb_t brat;
  acb_init(brat);
  //Evaluated
  int fgsz=accessor(lmax, lmax, lmin, toggle)+1;
  arb_t rec, wrp, arp, grp, abss, tarb;
  acb_t phP1, phPm1, val0, tacb, cpi;
  acb_ptr storeYlm, flm, glm;
  storeYlm=_acb_vec_init(fgsz);
  flm=_acb_vec_init(fgsz);
  glm=_acb_vec_init(fgsz);
  arb_init(rec);
  arb_init(wrp);
  arb_init(arp);
  arb_init(grp);
  arb_init(tarb);
  arb_init(abss);
  acb_init(phP1);
  acb_init(phPm1);
  acb_init(val0);
  acb_init(tacb);
  acb_init(cpi);
  int l, m, rp=prec;
  int success=1;
  for (int i=lmin; i<=lmax; i++) {
    l=i;
    int mmin= (toggle==1) ? 2 : -l;
    int mmax= (toggle==1) ? 2 : l;
    for (int j=mmin; j<=mmax; j++) {
      m=j;
      acb_sYlm(storeYlm+accessor(l, m, lmin, toggle), s, l, m, gam, "0", prec);
    }
  }
  acb_const_pi(cpi, prec);
  //HEADERS
  fprintf(out, "s l m frequency spin lambda nu_real nu_imag brat_real brat_im val0 abss phP1_real phP1_imag phPm1_real phPm1_imag working-precision check\n");
  fprintf(out2, "lmin lmax wst dw N spin tprec on-axis? gamma\n");
  fprintf(out2, "%d %d %s %s %d %s %d %d %s\n", lmin, lmax, w, dw, w_nmax, a, tolbits, toggle, gam);
  //BODY
  int oprec=prec;
  for (int k=0; k<=w_nmax; k++) {
    wcurr=wold+k*wsft; //Updater
    printf("Evaluating w=%f\n", wcurr);
    if (wcurr>3.0) {
      prec=oprec*pow(scale, 5);
    } else if (wcurr>2.5) {
      prec=oprec*pow(scale, 4);
    } else if (wcurr>2.0) {
      prec=oprec*scale*scale*scale;
    } else if (wcurr>1.5) {
      prec=oprec*scale*scale;
    } else if (wcurr>0.8) {
      prec=oprec*scale;
    }

    _acb_vec_zero(flm, fgsz);
    _acb_vec_zero(glm, fgsz);

    for (int i=lmin; i<=lmax; i++) {
      l=i;
      int mmin= (toggle==1) ? 2 : -l;
      int mmax= (toggle==1) ? 2 : l;
      for (int j=mmin; j<=mmax; j++) {
        m=j;
        sphexp=BrefBincRat(eva, nu, brat, s, l, m, w, dw, k, a, prec, 10000, scale, seednu, 4000, size, esize, tolbits, &rp, &success);
        arb_set_str(wrp, w, oprec);
        arb_set_str(tarb, dw, oprec);
        arb_addmul_si(wrp, tarb, k, oprec); //wcurr
        arb_set_str(arp, a, oprec);
        arb_mul(grp, wrp, arp, oprec);
        if (!arb_contains_zero(grp)) {
          reC(rec, eva, grp, m, oprec);
        } else {
          int tev=l*(l+1)-s*(s+1);
          arb_set_si(rec, (tev+2)*tev); // (l-1) l (l+1) (l+2)
        }
        arb_mul_si(tarb, wrp, 12, oprec);
        acb_set_arb_arb(phP1, rec, tarb);
        arb_neg(tarb, tarb);
        acb_set_arb_arb(phPm1, rec, tarb);
        arb_mul_si(tarb, wrp, 2, oprec);
        arb_pow_ui(tarb, tarb, 4, oprec);
        acb_div_arb(phP1, phP1, tarb, oprec);
        acb_div_arb(phPm1, phPm1, tarb, oprec);
        if ((l+1)%2) {
          acb_neg(phP1, phP1);
          acb_neg(phPm1, phPm1);
        }
        acb_mul(phP1, phP1, brat, oprec);
        acb_mul(phPm1, phPm1, brat, oprec); //Phases for even and odd parity
        if (arb_contains_zero(grp)) {
          acb_set(val0, storeYlm+accessor(l, m, lmin, toggle));
        } else {
          acb_zero(val0);
          for (int i=0; i<sphexp.size; i++) {
            if (accessor(i+sphexp.llow, m, lmin, toggle)<fgsz) {
              arb_set_d(tarb, sphexp.evec[i]);
              acb_addmul_arb(val0, storeYlm+accessor(i+sphexp.llow, m, lmin, toggle), tarb, oprec);
            }
          }
        } //Computed sSlm(0,0)
        acb_abs(abss, phP1, oprec);
        arb_sqr(abss, abss, oprec);
        arb_neg(abss, abss);
        arb_add_si(abss, abss, 1, oprec);
        acb_abs(tarb, val0, oprec);
        arb_mul(tarb, tarb, acb_realref(cpi), oprec);
        arb_mul_si(tarb, tarb, 2, oprec);
        arb_div(tarb, tarb, wrp, oprec);
        arb_sqr(tarb, tarb, oprec);
        arb_mul(abss, abss, tarb, oprec); //Contribution to absorption cross section

        acb_add(tacb, phP1, phPm1, oprec);
        acb_sub_si(tacb, tacb, 2, oprec);
        acb_mul(tacb, tacb, cpi, oprec);
        acb_mul_onei(tacb, tacb);
        acb_neg(tacb, tacb);
        acb_div_arb(tacb, tacb, wrp, oprec);
        acb_mul(tacb, tacb, val0, prec); //rflm
        if (arb_contains_zero(grp)) {
          acb_set(flm+accessor(l, m, lmin, toggle), tacb);
        } else {
          for (int i=0; i<sphexp.size; i++) {
            int index=accessor(i+sphexp.llow, m, lmin, toggle);
            if (index<fgsz && index>=0) {
              arb_set_d(tarb, sphexp.evec[i]);
              acb_addmul_arb(flm+index, tacb, tarb, oprec);
            }
          }
        }

        acb_sub(tacb, phP1, phPm1, oprec);
        acb_mul(tacb, tacb, cpi, oprec);
        acb_mul_onei(tacb, tacb);
        acb_neg(tacb, tacb);
        acb_div_arb(tacb, tacb, wrp, oprec);
        if (l%2) {
          acb_neg(tacb, tacb);
        }
        acb_mul(tacb, tacb, val0, prec); //rglm
        if (arb_contains_zero(grp)) {
          acb_set(glm+accessor(l, m, lmin, toggle), tacb);
        } else {
          for (int i=0; i<sphexp.size; i++) {
            int index=accessor(i+sphexp.llow, m, lmin, toggle);
            if (index<fgsz && index>=0) {
              arb_set_d(tarb, sphexp.evec[i]);
              acb_addmul_arb(glm+index, tacb, tarb, oprec);
            }
          }
        }

        fprintf(out, "%d %d %d %f %s ", s, l, m, wcurr, a);
        arb_fprintn(out, eva, oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_realref(nu), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_imagref(nu), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_realref(brat), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_imagref(brat), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_realref(val0), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, abss, oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_realref(phP1), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_imagref(phP1), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_realref(phPm1), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " ");
        arb_fprintn(out, acb_imagref(phPm1), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out, " %d %d\n", rp, success);
        free(sphexp.evec); //evec freed
      }
    }
    //Flush f and g
    for (int i=lmin; i<=lmax; i++) {
      l=i;
      int mmin= (toggle==1) ? 2 : -l;
      int mmax= (toggle==1) ? 2 : l;
      for (int j=mmin; j<=mmax; j++) {
        m=j;
        int index=accessor(l, m, lmin, toggle);
        fprintf(out2, "%d %d %d %f %s ", s, l, m, wcurr, a);
        arb_fprintn(out2, acb_realref(flm+index), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out2, " ");
        arb_fprintn(out2, acb_imagref(flm+index), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out2, " ");
        arb_fprintn(out2, acb_realref(glm+index), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out2, " ");
        arb_fprintn(out2, acb_imagref(glm+index), oprec/3, ARB_STR_NO_RADIUS);
        fprintf(out2, "\n");
      }
    }
    printf("Completed w=%f\n", wcurr);
  }
  printf("\n");
  //Cleanup
  arb_clear(eva);
  acb_clear(nu);
  acb_clear(brat);
  arb_clear(rec);
  arb_clear(wrp);
  arb_clear(arp);
  arb_clear(grp);
  arb_clear(abss);
  arb_clear(tarb);
  acb_clear(phP1);
  acb_clear(phPm1);
  acb_clear(val0);
  acb_clear(tacb);
  acb_clear(cpi);
  _acb_vec_clear(storeYlm, fgsz);
  _acb_vec_clear(flm, fgsz);
  _acb_vec_clear(glm, fgsz);
  fclose(out);
  fclose(out2);
  flint_cleanup();
  return 0;
}

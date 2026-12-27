/*
 * amplitudes.c - ratio of asymptotic amplitudes B_ref / B_inc
 *
 * Port of the parts of Amplitudes (MST.m, "Teukolsky" case) of the Black Hole
 * Perturbation Toolkit that are needed for B_ref / B_inc, following Sasaki &
 * Tagoshi (2003) and Casals & Ottewill, Phys. Rev. D 92, 124055 (2015).
 * The Gamma functions in the sums are built up as Pochhammer products so that each
 * Gamma function is evaluated only once.
 */
#include "mst.h"
#include "mst_internal.h"
#include <stdio.h>
#include <stdlib.h>

/* Fill fill[0..|nmax|-1] with products of Pochhammer symbols (x_j)_n, for
 * n >= 0 if nmax >= 0 and for n <= 0 otherwise. intarr[j] = +1 puts x_j in the
 * numerator, -1 in the denominator; scale != 0 also divides by n!.
 * x is modified. */
static void BR_set_pocham(acb_ptr fill, acb_ptr x, int size2, int intarr[], int nmax, int prec,
    int scale) {
  int abs_nmax = abs(nmax);
  acb_one(fill);
  if (nmax>=0) {
    for (int j=0; j<size2; j++) {
      acb_sub_si(x+j, x+j, 1, prec);
    }
  }
  for (int i = 1; i < abs_nmax; i++) {
    acb_set(fill+i, fill+i-1);
    for (int j=0; j<size2; j++) {
      if (nmax>=0) {
        acb_add_si(x+j, x+j, 1, prec);
        if (intarr[j]>0) {
          acb_mul(fill+i, fill+i, x+j, prec);
        } else {
          acb_div(fill+i, fill+i, x+j, prec);
        }
      } else {
        acb_sub_si(x+j, x+j, 1, prec);
        if (intarr[j]>0) {
          acb_div(fill+i, fill+i, x+j, prec);
        } else {
          acb_mul(fill+i, fill+i, x+j, prec);
        }
      }
    }
    if (scale!=0) {
      acb_div_si(fill+i, fill+i, i, prec);
    }
  }
}

void Brbbi(acb_t rat, int size, const arb_t w, const arb_t a, const arb_t ev, const acb_t nu,
    int s, int l, int m, slong prec, int nmax, int tolbits, int* bchk) {
  *bchk=0;
  acb_t sum1, sum2, sumKv1u, sumKv1d, sumKv2u, sumKv2d;
  arb_t t, k;
  arb_t eps, epk;
  acb_t mnu;
  acb_t basep, basep2, tmp;
  arb_t tol;
  acb_init(sum1);
  acb_init(sum2);
  acb_init(sumKv1u);
  acb_init(sumKv1d);
  acb_init(sumKv2u);
  acb_init(sumKv2d);
  arb_init(tol);
  arb_init(eps);
  acb_init(mnu);
  arb_init(t);
  arb_init(k);
  acb_init(basep);
  acb_init(basep2);
  acb_init(tmp);
  arb_init(epk);
  acb_ptr poch1, poch2, poch3, pochm1, pochm2, pochm3;
  acb_ptr argpc1, argpc2, argpc3, argpc4, argpc5;
  poch1=_acb_vec_init(size);
  pochm1=_acb_vec_init(size);
  pochm2=_acb_vec_init(size);
  poch2=_acb_vec_init(size);
  poch3=_acb_vec_init(size);
  argpc1=_acb_vec_init(2);
  argpc2=_acb_vec_init(5);
  argpc3=_acb_vec_init(5);
  pochm3=_acb_vec_init(size);
  argpc4=_acb_vec_init(3);
  argpc5=_acb_vec_init(3);
  acb_ptr anp;
  acb_ptr anm;
  anp=_acb_vec_init(size);
  anm=_acb_vec_init(size);
  arb_one(tol);
  arb_mul_2exp_si(tol, tol, -tolbits);
  arb_mul_si(eps, w, 2, prec);
  arb_mul(k, a, a, prec);
  arb_sub_si(k, k, 1, prec);
  arb_neg(k, k);
  arb_sqrt(k, k, prec);
  arb_mul_si(t, a, -m, prec);
  arb_add(t, eps, t, prec);
  arb_div(t, t, k, prec);
  arb_mul(epk, eps, k, prec);
  acb_neg(mnu, nu);
  acb_sub_si(mnu, mnu, 1, prec);
  int check=0;
  int ord[]={1, -1};
  int ord2[]={1, 1, 1, -1, -1};
  int ord3[]={1, -1, -1};
  Amprat(anp, anm, size, w, a, ev, nu, s, l, m, prec, nmax, 500, &check, tol, 1); // Toggle 1 by default, ignores tol
  if (!check) {
    acb_indeterminate(rat);
    goto cleanup;
  }
  // The six sums
  for (int i=0; i<size; i++) {
    acb_add(sum1, sum1, anp+i, prec);
  }
  for (int i=1; i<size; i++) {
    acb_add(sum1, sum1, anm+i, prec);
  } // Sum1

  acb_add_si(argpc1, nu, 1+s, prec);
  arb_sub(acb_imagref(argpc1), acb_imagref(argpc1), eps, prec); // nu+c1+s+ci*eps
  acb_add_si(argpc1+1, nu, 1-s, prec);
  arb_add(acb_imagref(argpc1+1), acb_imagref(argpc1+1), eps, prec); // nu+c1-s+ci*eps
  BR_set_pocham(poch1, argpc1, 2, ord, size, prec, 0);
  // Restting arggpc1
  acb_add_si(argpc1, nu, 1+s, prec);
  arb_sub(acb_imagref(argpc1), acb_imagref(argpc1), eps, prec); // nu+c1+s+ci*eps
  acb_add_si(argpc1+1, nu, 1-s, prec);
  arb_add(acb_imagref(argpc1+1), acb_imagref(argpc1+1), eps, prec); // nu+c1-s+ci*eps
  BR_set_pocham(pochm1, argpc1, 2, ord, -size, prec, 0);
  for (int i=0; i<size; i++) {
    acb_mul_si(poch1+i, poch1+i, mpow(i), prec);
    acb_addmul(sum2, anp+i, poch1+i, prec);
  }
  for (int i=1; i<size; i++) {
    acb_mul_si(pochm1+i, pochm1+i, mpow(i), prec);
    acb_addmul(sum2, anm+i, pochm1+i, prec);
  } // Sum2

  acb_set_arb(argpc2, eps);
  acb_mul_onei(argpc2, argpc2);
  acb_add(argpc2, argpc2, nu, prec);
  acb_add_si(argpc2, argpc2, 1+s, prec); // c1+s+ci*eps+nux
  acb_mul_si(argpc2+1, nu, 2, prec);
  acb_add_si(argpc2+1, argpc2+1, 1, prec); // c1+c2*nux
  acb_set_arb(argpc2+2, t);
  acb_mul_onei(argpc2+2, argpc2+2);
  acb_add(argpc2+2, argpc2+2, nu, prec);
  acb_add_si(argpc2+2, argpc2+2, 1, prec); // c1+nux+ci*t
  acb_set_arb(argpc2+3, eps);
  acb_mul_onei(argpc2+3, argpc2+3);
  acb_conj(argpc2+3, argpc2+3);
  acb_add(argpc2+3, argpc2+3, nu, prec);
  acb_add_si(argpc2+3, argpc2+3, 1-s, prec); // c1-s-ci*eps+nux
  acb_set_arb(argpc2+4, t);
  acb_mul_onei(argpc2+4, argpc2+4);
  acb_conj(argpc2+4, argpc2+4);
  acb_add(argpc2+4, argpc2+4, nu, prec);
  acb_add_si(argpc2+4, argpc2+4, 1, prec); // c1+nux-ci*t

  acb_set_arb(argpc3, eps);
  acb_mul_onei(argpc3, argpc3);
  acb_add(argpc3, argpc3, mnu, prec);
  acb_add_si(argpc3, argpc3, 1+s, prec); // c1+s+ci*eps+mnux
  acb_mul_si(argpc3+1, mnu, 2, prec);
  acb_add_si(argpc3+1, argpc3+1, 1, prec); // c1+c2*mnux
  acb_set_arb(argpc3+2, t);
  acb_mul_onei(argpc3+2, argpc3+2);
  acb_add(argpc3+2, argpc3+2, mnu, prec);
  acb_add_si(argpc3+2, argpc3+2, 1, prec); // c1+mnux+ci*t
  acb_set_arb(argpc3+3, eps);
  acb_mul_onei(argpc3+3, argpc3+3);
  acb_conj(argpc3+3, argpc3+3);
  acb_add(argpc3+3, argpc3+3, mnu, prec);
  acb_add_si(argpc3+3, argpc3+3, 1-s, prec); // c1-s-ci*eps+mnux
  acb_set_arb(argpc3+4, t);
  acb_mul_onei(argpc3+4, argpc3+4);
  acb_conj(argpc3+4, argpc3+4);
  acb_add(argpc3+4, argpc3+4, mnu, prec);
  acb_add_si(argpc3+4, argpc3+4, 1, prec); // c1+mnux-ci*t

  acb_set(argpc4, argpc2+3);
  acb_add_si(argpc4, argpc4, 2*s, prec); // c1+s-ci*eps+nux
  acb_set(argpc4+1, argpc2);
  acb_sub_si(argpc4+1, argpc4+1, 2*s, prec); // c1-s+ci*eps+nux
  acb_add_si(argpc4+2, argpc2+1, 1, prec); // c2+c2*nux

  acb_set(argpc5, argpc3+3);
  acb_add_si(argpc5, argpc5, 2*s, prec); // c1+s-ci*eps+mnux
  acb_set(argpc5+1, argpc3);
  acb_sub_si(argpc5+1, argpc5+1, 2*s, prec); // c1-s+ci*eps+mnux
  acb_add_si(argpc5+2, argpc3+1, 1, prec); // c2+c2*mnux

  acb_one(basep);
  for (int j=0; j<5; j++) {
    acb_gamma(tmp, argpc2+j, prec);
    if (ord2[j]>0) {
      acb_mul(basep, basep, tmp, prec);
    } else {
      acb_div(basep, basep, tmp, prec);
    }
  }
  acb_one(basep2);
  for (int j=0; j<5; j++) {
    acb_gamma(tmp, argpc3+j, prec);
    if (ord2[j]>0) {
      acb_mul(basep2, basep2, tmp, prec);
    } else {
      acb_div(basep2, basep2, tmp, prec);
    }
  }

  BR_set_pocham(poch2, argpc2, 5, ord2, size, prec, 1);
  BR_set_pocham(poch3, argpc4, 3, ord3, -size, prec, 1);
  BR_set_pocham(pochm2, argpc3, 5, ord2, size, prec, 1);
  BR_set_pocham(pochm3, argpc5, 3, ord3, -size, prec, 1);

  for (int i=0; i<size; i++) {
    acb_mul_si(poch2+i, poch2+i, mpow(i), prec);
    acb_addmul(sumKv1u, anp+i, poch2+i, prec); // Sum3
  }
  for (int i=0; i<size; i++) {
    acb_mul_si(poch3+i, poch3+i, mpow(i), prec);
    acb_addmul(sumKv1d, anm+i, poch3+i, prec); // Sum4
  }
  acb_mul(sumKv1u, sumKv1u, basep, prec);
  for (int i=0; i<size; i++) {
    acb_mul_si(pochm2+i, pochm2+i, mpow(i), prec);
    acb_addmul(sumKv2u, anm+i, pochm2+i, prec); // Sum5
  }
  for (int i=0; i<size; i++) {
    acb_mul_si(pochm3+i, pochm3+i, mpow(i), prec);
    acb_addmul(sumKv2d, anp+i, pochm3+i, prec); // Sum6
  }
  acb_mul(sumKv2u, sumKv2u, basep2, prec);

  // New variables for using sums to compute Brat
  acb_t pfAp, pfKv1a, pfKv1b, Ap, Ar, Kr, num, sinr, den, fac, cpi;
  acb_init(pfAp);
  acb_init(pfKv1a);
  acb_init(pfKv1b);
  acb_init(Ap);
  acb_init(Ar);
  acb_init(Kr);
  acb_init(num);
  acb_init(sinr);
  acb_init(den);
  acb_init(fac);
  acb_init(cpi);

  acb_const_pi(cpi, prec); // cpi
  // Resetting relevant vars
  acb_add_si(argpc1, nu, 1+s, prec);
  arb_sub(acb_imagref(argpc1), acb_imagref(argpc1), eps, prec); // nu+c1+s+ci*eps
  acb_add_si(argpc1+1, nu, 1-s, prec);
  arb_add(acb_imagref(argpc1+1), acb_imagref(argpc1+1), eps, prec); // nu+c1-s+ci*eps
  acb_set_arb(argpc2, eps);
  acb_mul_onei(argpc2, argpc2);
  acb_add(argpc2, argpc2, nu, prec);
  acb_add_si(argpc2, argpc2, 1+s, prec); // c1+s+ci*eps+nux
  acb_mul_si(argpc2+1, nu, 2, prec);
  acb_add_si(argpc2+1, argpc2+1, 1, prec); // c1+c2*nux
  acb_set_arb(argpc2+3, eps);
  acb_mul_onei(argpc2+3, argpc2+3);
  acb_conj(argpc2+3, argpc2+3);
  acb_add(argpc2+3, argpc2+3, nu, prec);
  acb_add_si(argpc2+3, argpc2+3, 1-s, prec); // c1-s-ci*eps+nux
  acb_set(argpc4, argpc2+3);
  acb_add_si(argpc4, argpc4, 2*s, prec); // c1+s-ci*eps+nux
  acb_set(argpc4+1, argpc2);
  acb_sub_si(argpc4+1, argpc4+1, 2*s, prec); // c1-s+ci*eps+nux
  acb_add_si(argpc4+2, argpc2+1, 1, prec); // c2+c2*nux

  acb_set_arb(tmp, eps);
  acb_mul_onei(tmp, tmp);
  acb_neg(tmp, tmp);
  acb_add_si(tmp, tmp, s, prec);
  acb_set_si(pfAp, 4);
  acb_pow(pfAp, pfAp, tmp, prec);
  acb_neg(pfAp, pfAp);
  acb_exp_pi_i(tmp, nu, prec);
  acb_mul(pfAp, pfAp, tmp, prec);
  acb_gamma(tmp, argpc4+1, prec);
  acb_mul(pfAp, pfAp, tmp, prec);
  acb_gamma(tmp, argpc4, prec);
  acb_div(pfAp, pfAp, tmp, prec); // pfAplus

  acb_set_arb(pfKv1a, epk);
  acb_mul_si(pfKv1a, pfKv1a, 2, prec);
  acb_neg(tmp, argpc2+1);
  acb_pow(pfKv1a, pfKv1a, tmp, prec);
  acb_set_arb(tmp, eps);
  acb_mul_onei(tmp, tmp);
  acb_sub(tmp, tmp, nu, prec);
  acb_sub_si(tmp, tmp, s, prec);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1a, pfKv1a, tmp, prec);
  acb_sub_si(tmp, argpc2+3, 1, prec);
  acb_neg(tmp, tmp);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1a, pfKv1a, tmp, prec);
  acb_gamma(tmp, argpc4+2, prec);
  acb_mul(pfKv1a, pfKv1a, tmp, prec);
  acb_neg(tmp, nu);
  arb_add(acb_imagref(tmp), acb_imagref(tmp), t, prec);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1a, pfKv1a, tmp, prec); // pfKv1a

  acb_neg(tmp, nu);
  acb_mul_si(tmp, tmp, 2, prec);
  acb_gamma(tmp, tmp, prec);
  acb_set(pfKv1b, tmp);
  acb_set_arb(tmp, eps);
  acb_mul_onei(tmp, tmp);
  acb_add_si(tmp, tmp, 1-s, prec);
  acb_add(tmp, tmp, nu, prec);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1b, pfKv1b, tmp, prec);
  acb_set_arb(tmp, eps);
  acb_mul_onei(tmp, tmp);
  acb_add_si(tmp, tmp, 1+s, prec);
  acb_add(tmp, tmp, nu, prec);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1b, pfKv1b, tmp, prec);
  acb_add_si(tmp, nu, 1, prec);
  arb_add(acb_imagref(tmp), acb_imagref(tmp), t, prec);
  acb_gamma(tmp, tmp, prec);
  acb_mul(pfKv1b, pfKv1b, tmp, prec); // pfKv1b

  acb_mul(Ar, pfAp, sum1, prec);
  acb_div(Ar, Ar, sum2, prec); // Arat
  acb_div(Kr, pfKv1a, pfKv1b, prec);
  acb_mul(Kr, Kr, sumKv1u, prec);
  acb_div(Kr, Kr, sumKv1d, prec);
  acb_div(tmp, sumKv2d, sumKv2u, prec);
  acb_mul(Kr, Kr, tmp, prec); // Krat
  acb_exp_pi_i(tmp, nu, prec);
  acb_mul_onei(tmp, tmp);
  acb_add(num, Kr, tmp, prec); // num
  acb_neg(tmp, nu);
  acb_exp_pi_i(tmp, tmp, prec);
  acb_mul_onei(sinr, tmp);
  acb_sub_si(tmp, argpc1+1, 1, prec);
  acb_mul(tmp, tmp, cpi, prec);
  acb_sin(tmp, tmp, prec);
  acb_mul(sinr, sinr, tmp, prec);
  acb_sub_si(tmp, argpc4, 1, prec);
  acb_mul(tmp, tmp, cpi, prec);
  acb_sin(tmp, tmp, prec);
  acb_div(sinr, sinr, tmp, prec); // sinr
  acb_sub(den, Kr, sinr, prec);
  acb_mul(den, Ar, den, prec); // den
  acb_set_arb(tmp, eps);
  acb_log(tmp, tmp, prec);
  acb_mul_si(tmp, tmp, 2, prec);
  acb_set_arb(fac, k);
  acb_sub_si(fac, fac, 1, prec);
  acb_add(fac, fac, tmp, prec);
  acb_mul_arb(fac, fac, eps, prec);
  acb_mul_onei(fac, fac);
  acb_exp(fac, fac, prec);
  acb_set_arb(tmp, w);
  acb_pow_si(tmp, tmp, -2*s, prec);
  acb_mul(fac, fac, tmp, prec); // fac
  acb_div(rat, num, den, prec);
  acb_mul(rat, rat, fac, prec); // rat

  *bchk=1;
  if (acb_rel_one_accuracy_bits(rat)<tolbits) {
    *bchk=0;
  }

  // Clearing new variables
  acb_clear(pfAp);
  acb_clear(pfKv1a);
  acb_clear(pfKv1b);
  acb_clear(Ap);
  acb_clear(Ar);
  acb_clear(Kr);
  acb_clear(num);
  acb_clear(sinr);
  acb_clear(den);
  acb_clear(fac);
  acb_clear(cpi);

  // Clearing old variables
cleanup:
  _acb_vec_clear(anp, size);
  _acb_vec_clear(anm, size);
  acb_clear(sum1);
  acb_clear(sum2);
  acb_clear(sumKv1u);
  acb_clear(sumKv1d);
  acb_clear(sumKv2u);
  acb_clear(sumKv2d);
  arb_clear(eps);
  acb_clear(mnu);
  arb_clear(t);
  arb_clear(k);
  acb_clear(basep);
  acb_clear(basep2);
  acb_clear(tmp);
  arb_clear(tol);
  arb_clear(epk);
  _acb_vec_clear(poch1, size);
  _acb_vec_clear(pochm1, size);
  _acb_vec_clear(pochm2, size), _acb_vec_clear(poch2, size);
  _acb_vec_clear(poch3, size);
  _acb_vec_clear(argpc1, 2);
  _acb_vec_clear(argpc2, 5);
  _acb_vec_clear(argpc3, 5);
  _acb_vec_clear(pochm3, size);
  _acb_vec_clear(argpc4, 3);
  _acb_vec_clear(argpc5, 3);
}

// Adaptive Brat computer from scratch
guess_vec BrefBincRat(arb_t ev, acb_t nu, acb_t brat, int s, int l, int m, char* w,
    char* delta_w, int w_sft, char* a, slong prec, int precmax, double scale, int nu_seed,
    int nu_seedmax, int brat_size, int brat_nmax, int brat_tolbits, int* rp, int *success) {
  int Bchk=0, ev_nmax=500, ev_sft;
  arb_t g, nu_tol, wa, aa, dwa;
  arb_init(g);
  arb_init(nu_tol);
  arb_init(wa);
  arb_init(aa);
  arb_init(dwa);
  arb_one(nu_tol);
  arb_mul_2exp_si(nu_tol, nu_tol, -3*brat_tolbits);
  int iter=0;
  double wold, delw, wcurr;
  guess_vec ret={0.0, NULL, 0, 0, 0};
  wold=atof(w);
  delw=atof(delta_w);
  wcurr=wold+w_sft*delw;
  while (Bchk==0 && prec<precmax) {
    if (ret.evec!=NULL) {
      free(ret.evec);
    }
    ev_sft=prec/2;
    arb_set_str(wa, w, prec);
    arb_set_str(dwa, delta_w, prec);
    arb_addmul_si(wa, dwa, w_sft, prec);
    arb_set_str(aa, a, prec);
    arb_mul(g, wa, aa, prec);
    ret=SWSHEV(ev, s, l, m, g, prec, ev_nmax, ev_sft);
    if (!arb_is_finite(ev)) {
      iter++;
      prec=(prec*30)/10;
      continue;
    }
    AD_RAMM(nu, wa, aa, ev, s, l, m, prec, nu_seed, nu_seedmax, nu_tol, 1);
    if (!acb_is_finite(nu)) {
      iter++;
      prec=(prec*30)/10;
      continue;
    }
    Brbbi(brat, brat_size, wa, aa, ev, nu, s, l, m, prec, brat_nmax, brat_tolbits, &Bchk);
    prec=(int) prec*scale;
    iter++;
  }
  if (Bchk==1) {
    *rp=(int) prec/scale;
    *success=1;
  } else {
    printf("\n Insufficient precision at s = %d, l = %d, m = %d, w = %f, a = %s.\n", s, l, m, wcurr, a);
    *success=0;
  }
  arb_clear(g);
  arb_clear(nu_tol);
  arb_clear(wa);
  arb_clear(dwa);
  arb_clear(aa);
  return ret;
}

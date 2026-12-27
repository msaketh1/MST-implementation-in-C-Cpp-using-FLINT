/*
 * monodromy.c - renormalised angular momentum nu
 *
 * Port of nuRCHMonodromy (RenormalizedAngularMomentum.m, Teukolsky package) of the
 * Black Hole Perturbation Toolkit: nu is read off the monodromy of the confluent
 * Heun equation at infinity, so no root finding is needed.
 */
#include "mst.h"
#include "mst_internal.h"
#include <stdio.h>

void RAMM(acb_t nu, arb_t errt, const arb_t w, const arb_t a, const arb_t ev, int s, int l,
    int m, slong prec, size_t nmax) {
  arb_t eps, k, t;
  arb_t pi;
  acb_t reca1, reca2, recb1, recb2, recp12, recp21, norm;
  acb_t a1s, a2s;
  acb_t cnu;
  arb_t abscnu;
  acb_t tmps;
  acb_ptr Rseta, Rsetb, Rsetc;
  acb_ptr Rveca, Rvecb, Rvecp12, Rvecp21;
  arb_init(eps);
  arb_init(k);
  arb_init(t);
  arb_init(pi);
  acb_init(reca1);
  acb_init(reca2);
  acb_init(recb1);
  acb_init(recb2);
  acb_init(recp12);
  acb_init(recp21);
  acb_init(norm);
  acb_init(a1s);
  acb_init(a2s);
  acb_init(cnu);
  arb_init(abscnu);
  acb_init(tmps);
  Rseta=_acb_vec_init(7);
  Rsetb=_acb_vec_init(6);
  Rsetc=_acb_vec_init(5);
  Rveca=_acb_vec_init(nmax+1);
  Rvecb=_acb_vec_init(nmax+1);
  Rvecp12=_acb_vec_init(nmax+1);
  Rvecp21=_acb_vec_init(nmax+1);

  arb_const_pi(pi, prec);
  arb_mul_si(eps, w, 2, prec);
  arb_mul(k, a, a, prec);
  arb_sub_si(k, k, 1, prec);
  arb_neg(k, k);
  arb_sqrt(k, k, prec);
  arb_mul_si(t, a, -m, prec);
  arb_add(t, eps, t, prec);
  arb_div(t, t, k, prec);
  acb_set_si(Rseta, 1-s);
  arb_add(acb_imagref(Rseta), eps, t, prec);
  arb_neg(acb_imagref(Rseta), acb_imagref(Rseta)); // gch
  acb_set_si(Rseta+1, 1+s);
  arb_sub(acb_imagref(Rseta+1), eps, t, prec); // dch
  acb_set_si_si(Rseta+2, 0, 2);
  acb_mul_arb(Rseta+2, Rseta+2, eps, prec);
  acb_mul_arb(Rseta+2, Rseta+2, k, prec); // ech
  acb_set(Rseta+3, Rseta);
  arb_set(acb_imagref(Rseta+3), acb_imagref(Rseta+1)); // achech
  acb_set_si(Rseta+4, s*(1+s));
  acb_set_arb(tmps, eps);
  acb_mul_arb(tmps, tmps, eps, prec);
  acb_neg(tmps, tmps);
  acb_add(Rseta+4, Rseta+4, tmps, prec);
  acb_add_arb(Rseta+4, Rseta+4, ev, prec);
  acb_set_arb(tmps, t);
  acb_mul_arb(tmps, tmps, t, prec);
  acb_add(Rseta+4, Rseta+4, tmps, prec);
  acb_set_si_si(tmps, 0, 1-2*s);
  acb_mul_arb(tmps, tmps, eps, prec);
  acb_mul_arb(tmps, tmps, k, prec);
  arb_add(acb_imagref(tmps), acb_imagref(tmps), t, prec);
  acb_add(Rseta+4, Rseta+4, tmps, prec); // qch
  acb_add(Rseta+5, Rseta, Rseta+1, prec);
  acb_sub(Rseta+5, Rseta+3, Rseta+5, prec); // u1c
  acb_neg(Rseta+6, Rseta+3); // u2c
  // Recurrences
  acb_add_si(Rsetb, Rseta+3, 1, prec);
  acb_mul(Rsetb, Rsetb, Rseta+3, prec); // sp1
  acb_sub(Rsetb+1, Rseta+2, Rseta+1, prec);
  acb_sub(Rsetb+1, Rsetb+1, Rseta, prec); // sp2
  acb_set_si(Rsetb+2, -1);
  acb_sub(Rsetb+2, Rsetb+2, Rsetb+1, prec); // sp3
  acb_sub_si(Rsetb+3, Rseta+1, 1, prec);
  acb_neg(Rsetb+3, Rsetb+3);
  acb_mul(Rsetb+3, Rsetb+3, Rseta+2, prec);
  acb_sub(Rsetb+3, Rsetb+3, Rseta+4, prec); // sp4
  acb_add_si(Rsetb+4, Rseta+3, 1, prec);
  acb_sub(Rsetb+4, Rsetb+4, Rseta+1, prec); // sp5
  acb_set(Rsetb+5, Rsetb+4);
  acb_add_si(Rsetb+5, Rsetb+5, 1, prec);
  acb_sub(Rsetb+5, Rsetb+5, Rseta, prec); // sp6
  acb_one(Rveca);
  for (int i=1; i<nmax+1; i++) {
    acb_add_si(reca1, Rsetb+2, i, prec);
    acb_mul_si(reca1, reca1, i, prec);
    acb_add(reca1, reca1, Rsetb+3, prec);
    acb_add(reca1, reca1, Rsetb, prec);
    acb_set(tmps, Rsetb+1);
    acb_add_si(tmps, tmps, -2*i, prec);
    acb_mul(tmps, tmps, Rseta+3, prec);
    acb_add(reca1, reca1, tmps, prec);
    if (i==1) {
      acb_div_si(Rveca+1, Rveca, -i, prec);
      acb_mul(Rveca+1, Rveca+1, reca1, prec);
    } else {
      acb_sub_si(reca2, Rsetb+4, i, prec);
      acb_set(tmps, Rsetb+5);
      acb_sub_si(tmps, tmps, i, prec);
      acb_mul(reca2, reca2, tmps, prec);
      acb_mul(reca2, reca2, Rseta+2, prec);
      acb_div_si(reca2, reca2, i, prec);
      acb_mul(Rveca+i, Rveca+i-2, reca2, prec);
      acb_set(tmps, Rveca+i-1);
      acb_mul(tmps, tmps, reca1, prec);
      acb_div_si(tmps, tmps, -i, prec);
      acb_add(Rveca+i, Rveca+i, tmps, prec);
    }
  }
  acb_mul(Rsetc, Rseta+3, Rseta+3, prec);
  acb_sub(Rsetc, Rsetc, Rseta+4, prec);
  acb_add(Rsetc, Rsetc, Rseta, prec);
  acb_add(Rsetc, Rsetc, Rseta+1, prec); // spb1
  acb_add_si(Rsetc+1, Rsetb+2, 2, prec); // spb2
  acb_neg(Rsetc+2, Rseta+2);
  acb_sub(Rsetc+2, Rsetc+2, Rseta+3, prec); // spb3
  acb_mul(Rsetc+3, Rseta+3, Rsetb+1, prec);
  acb_add(Rsetc+3, Rsetc+3, Rsetc+2, prec);
  acb_add(Rsetc+3, Rsetc+3, Rsetc, prec); // spb4
  acb_sub_si(Rsetc+4, Rseta+3, 1, prec);
  acb_sub(Rsetc+4, Rsetc+4, Rseta, prec); // spb5
  acb_one(Rvecb);
  for (int i=1; i<nmax+1; i++) {
    acb_set_si(recb1, i);
    acb_sub(recb1, recb1, Rsetc+1, prec);
    acb_mul_si(recb1, recb1, i, prec);
    acb_add(recb1, recb1, Rsetc+3, prec);
    acb_mul_si(tmps, Rseta+3, 2*i, prec);
    acb_add(recb1, recb1, tmps, prec);
    acb_div_si(recb1, recb1, i, prec);
    if (i==1) {
      acb_mul(Rvecb+1, Rvecb, recb1, prec);
    } else {
      acb_add_si(recb2, Rseta+3, i-2, prec);
      acb_neg(recb2, recb2);
      acb_mul(recb2, recb2, Rseta+2, prec);
      acb_add_si(tmps, Rsetc+4, i, prec);
      acb_div_si(tmps, tmps, i, prec);
      acb_mul(recb2, recb2, tmps, prec);
      acb_mul(Rvecb+i, Rvecb+i-2, recb2, prec);
      acb_mul(tmps, Rvecb+i-1, recb1, prec);
      acb_add(Rvecb+i, Rvecb+i, tmps, prec);
    }
  }

  acb_t u1u2dif;
  acb_init(u1u2dif);
  acb_sub(u1u2dif, Rseta+5, Rseta+6, prec);
  acb_one(Rvecp12);
  for (unsigned int i =1; i<nmax+1; ++i) {
    acb_add_si(recp12, u1u2dif, i-1, prec);
    acb_mul(Rvecp12+i, Rvecp12+i-1, recp12, prec);
  }
  acb_one(Rvecp21);
  for (unsigned int i =1; i<nmax+1; ++i) {
    acb_neg(recp21, u1u2dif);
    acb_add_si(recp21, recp21, i-1, prec);
    acb_mul(Rvecp21+i, Rvecp21+i-1, recp21, prec);
  }

  acb_set_arb(norm, pi);
  acb_neg(norm, norm);
  acb_mul_arb(tmps, u1u2dif, pi, prec);
  acb_sin(tmps, tmps, prec);
  acb_mul(tmps, tmps, u1u2dif, prec);
  acb_div(norm, norm, tmps, prec);

  acb_zero(a1s);
  for (unsigned int i=0; i<=roof(nmax); i++) {
    acb_mul(tmps, Rvecp12+nmax-i, Rveca+i, prec);
    acb_div(tmps, tmps, Rveca+nmax, prec);
    acb_add(a1s, a1s, tmps, prec);
  }
  acb_zero(a2s);
  for (unsigned int i=0; i<=roof(nmax); i++) {
    acb_mul(tmps, Rvecp21+nmax-i, Rvecb+i, prec);
    acb_mul_si(tmps, tmps, mpow(i), prec);
    acb_div(tmps, tmps, Rvecb+nmax, prec);
    acb_add(a2s, a2s, tmps, prec);
  }
  acb_mul(a2s, a2s, norm, prec);

  acb_mul_arb(cnu, u1u2dif, pi, prec);
  acb_cos(cnu, cnu, prec);
  acb_set_si(tmps, 2*mpow(nmax-1));
  acb_mul_arb(tmps, tmps, pi, prec);
  acb_mul_arb(tmps, tmps, pi, prec);
  acb_div(tmps, tmps, a1s, prec);
  acb_div(tmps, tmps, a2s, prec);
  acb_add(cnu, cnu, tmps, prec);

  acb_clear(u1u2dif);

  arb_set(abscnu, acb_realref(cnu));
  arb_div(errt, acb_imagref(cnu), abscnu, prec);
  arb_abs(errt, errt);

  arb_t m1;
  arb_init(m1);
  arb_set_si(m1, -1);
  int comp=arb_le(abscnu, m1);
  arb_one(m1);
  int comp2=arb_ge(abscnu, m1);
  arb_clear(m1);
  acb_zero(nu);
  if (comp) {
    arb_neg(abscnu, abscnu);
    arb_acosh(acb_imagref(nu), abscnu, prec);
    acb_add_arb(nu, nu, pi, prec);
    acb_div_si(nu, nu, 2, prec);
    acb_div_arb(nu, nu, pi, prec);
  } else if (comp2) {
    arb_acosh(acb_imagref(nu), abscnu, prec);
    acb_neg(nu, nu);
    acb_div_si(nu, nu, 2, prec);
    acb_div_arb(nu, nu, pi, prec);
  } else {
    arb_acos(acb_realref(nu), abscnu, prec);
    acb_neg(nu, nu);
    acb_div_si(nu, nu, 2, prec);
    acb_div_arb(nu, nu, pi, prec);
    acb_add_si(nu, nu, l, prec);
  }

  arb_clear(eps);
  arb_clear(k);
  arb_clear(t);
  arb_clear(pi);
  acb_clear(reca1);
  acb_clear(reca2);
  acb_clear(recb1);
  acb_clear(recb2);
  acb_clear(recp12);
  acb_clear(recp21);
  acb_clear(norm);
  acb_clear(a1s);
  acb_clear(a2s);
  acb_clear(cnu);
  arb_clear(abscnu);
  acb_clear(tmps);
  _acb_vec_clear(Rseta, 7);
  _acb_vec_clear(Rsetb, 6);
  _acb_vec_clear(Rsetc, 5);
  _acb_vec_clear(Rveca, nmax+1);
  _acb_vec_clear(Rvecb, nmax+1);
  _acb_vec_clear(Rvecp12, nmax+1);
  _acb_vec_clear(Rvecp21, nmax+1);
}

// Adaptive implementation for computing nu, to be accessed by user
void AD_RAMM(acb_t nu, arb_t w, arb_t a, arb_t ev, int s, int l, int m, slong prec, int nmax,
    int nmaxlim, arb_t tol, int toggle) {
  arb_t errt;
  arb_init(errt);
  arb_indeterminate(errt);
  int criteria=1;
  while (criteria) {
    RAMM(nu, errt, w, a, ev, s, l, m, prec, nmax);
    if (toggle == 1) {
      criteria = (!arb_contains_zero(errt)) && nmax < nmaxlim;
    } else {
      criteria = (arb_le(errt, tol) != 1) && nmax < nmaxlim;
    }
    nmax = (nmax * 13) / 10;
  }
  if (nmax>nmaxlim) {
    printf("Precision too low perhaps, nmax limit reached.");
  }
  arb_clear(errt);
}

/*
 * coefficients.c - MST series coefficients a_n
 *
 * alpha_n, beta_n and gamma_n are Eq. (124) of Sasaki & Tagoshi, Living Rev.
 * Relativity 6, 6 (2003), as implemented in MST.m of the Black Hole Perturbation
 * Toolkit. The minimal solution of the three-term recurrence comes from continued
 * fractions.
 */
#include "mst.h"
#include "mst_internal.h"

typedef struct {
  int s, l, m;
  arb_t ev, eps, a, k, t, epp, epk;
  acb_t nu;
  int nmax;
  acb_ptr aln, bln, gln;
} AMPRps;

/* alpha_n, beta_n and gamma_n of the MST recurrence. */
static void AMPR_aln(acb_t res, int n, slong prec, void* vparams) {
  AMPRps* params= (AMPRps*) vparams;
  acb_t tmps;
  acb_init(tmps);
  int s=params->s;
  acb_zero(res);
  arb_set(acb_imagref(res), params->eps);
  acb_add(res, res, params->nu, prec);
  acb_add_si(res, res, n+1+s, prec);
  acb_set_arb(tmps, params->eps);
  acb_mul_onei(tmps, tmps);
  acb_neg(tmps, tmps);
  acb_add(tmps, tmps, params->nu, prec);
  acb_add_si(tmps, tmps, n+1+s, prec);
  acb_mul(res, res, tmps, prec);
  acb_mul_arb(res, res, params->eps, prec);
  acb_mul_arb(res, res, params->k, prec);
  acb_mul_onei(res, res);
  acb_zero(tmps);
  arb_set(acb_imagref(tmps), params->t);
  acb_add(tmps, tmps, params->nu, prec);
  acb_add_si(tmps, tmps, n+1, prec);
  acb_mul(res, res, tmps, prec);
  acb_set(tmps, params->nu);
  acb_add_si(tmps, tmps, n+1, prec);
  acb_div(res, res, tmps, prec);
  acb_mul_si(tmps, params->nu, 2, prec);
  acb_add_si(tmps, tmps, 2*n+3, prec);
  acb_div(res, res, tmps, prec);
  acb_clear(tmps);
}

static void AMPR_bln(acb_t res, int n, slong prec, void* vparams) {
  AMPRps* params= (AMPRps*) vparams;
  acb_t tmps;
  acb_init(tmps);
  int s=params->s;
  int m=params->m;
  acb_add_si(res, params->nu, n, prec);
  acb_add_si(tmps, params->nu, n+1, prec);
  acb_mul(res, res, tmps, prec);
  acb_sub_arb(res, res, params->ev, prec);
  acb_sub_si(res, res, s*(s+1), prec);
  acb_set_arb(tmps, params->eps);
  acb_mul_arb(tmps, tmps, params->eps, prec);
  acb_add(res, res, tmps, prec);
  acb_set_arb(tmps, params->a);
  acb_mul_si(tmps, tmps, -m, prec);
  acb_add_arb(tmps, tmps, params->eps, prec);
  acb_mul_arb(tmps, tmps, params->eps, prec);
  acb_add(res, res, tmps, prec);
  acb_t tmps2;
  acb_init(tmps2);
  acb_t tmps3;
  acb_init(tmps3);
  acb_set_arb(tmps2, params->eps);
  acb_mul_arb(tmps2, tmps2, params->eps, prec);
  acb_add_si(tmps2, tmps2, s*s, prec);
  acb_mul(tmps, tmps, tmps2, prec);
  acb_set(tmps2, params->nu);
  acb_add_si(tmps2, tmps2, n+1, prec);
  acb_set(tmps3, params->nu);
  acb_add_si(tmps3, tmps3, n, prec);
  acb_mul(tmps2, tmps2, tmps3, prec);
  acb_div(tmps, tmps, tmps2, prec);
  acb_add(res, res, tmps, prec);
  acb_clear(tmps);
  acb_clear(tmps2);
  acb_clear(tmps3);
}

static void AMPR_gln(acb_t res, int n, slong prec, void* vparams) {
  AMPRps* params= (AMPRps*) vparams;
  acb_t tmps;
  acb_init(tmps);
  int s=params->s;
  acb_zero(res);
  arb_set(acb_imagref(res), params->eps);
  acb_add(res, res, params->nu, prec);
  acb_add_si(res, res, n-s, prec);
  acb_zero(tmps);
  arb_set(acb_imagref(tmps), params->eps);
  acb_neg(tmps, tmps);
  acb_add(tmps, tmps, params->nu, prec);
  acb_add_si(tmps, tmps, n-s, prec);
  acb_mul(res, res, tmps, prec);
  acb_mul_arb(res, res, params->eps, prec);
  acb_mul_arb(res, res, params->k, prec);
  acb_mul_onei(res, res);
  acb_neg(res, res);
  acb_zero(tmps);
  arb_set(acb_imagref(tmps), params->t);
  acb_neg(tmps, tmps);
  acb_add(tmps, tmps, params->nu, prec);
  acb_add_si(tmps, tmps, n, prec);
  acb_mul(res, res, tmps, prec);
  acb_set(tmps, params->nu);
  acb_add_si(tmps, tmps, n, prec);
  acb_div(res, res, tmps, prec);
  acb_mul_si(tmps, params->nu, 2, prec);
  acb_add_si(tmps, tmps, 2*n-1, prec);
  acb_div(res, res, tmps, prec);
  acb_clear(tmps);
}

/* Partial numerator and denominator of the continued fraction, with caching. */
static void AMPR_f1(acb_t res, int n, slong prec, void* vparams) {
  AMPRps* params= (AMPRps*) vparams;
  int nmax=params->nmax;
  int chk=(n-1>nmax);
  int chk2=(n>nmax);
  if (chk || !acb_is_finite(params->aln+n-1)) {
    AMPR_aln(res, n-1, prec, vparams);
    if (!chk) {
      acb_set(params->aln+n-1, res);
    }
  } else {
    acb_set(res, params->aln+n-1);
  }
  if (chk2 || !acb_is_finite(params->gln+n)) {
    acb_t tmps;
    acb_init(tmps);
    AMPR_gln(tmps, n, prec, vparams);
    acb_mul(res, res, tmps, prec);
    if (!chk2) {
      acb_set(params->gln+n, tmps);
    }
    acb_clear(tmps);
  } else {
    acb_mul(res, res, params->gln+n, prec);
  }
  acb_neg(res, res);
}

static void AMPR_f2(acb_t res, int n, slong prec, void* vparams) {
  AMPRps* params= (AMPRps*) vparams;
  int nmax=params->nmax;
  int chk=(n>nmax);
  if (chk || !acb_is_finite(params->bln+n)) {
    AMPR_bln(res, n, prec, vparams);
    if (!chk) {
      acb_set(params->bln+n, res);
    }
  } else {
    acb_set(res, params->bln+n);
  }
}

void Amprat(acb_ptr anp, acb_ptr anm, int size, const arb_t w, const arb_t a, const arb_t ev,
    const acb_t nu, int s, int l, int m, slong prec, int nmax, int cnmax, int* chk, arb_t tol,
    int toggle) {
  if (toggle==1) {
    arb_one(tol);
    arb_mul_2exp_si(tol, tol, -prec);
  }
  *chk=1;
  arb_t eps, k, t, epp, epk;
  arb_t pi;
  acb_t tmps, trmp;
  acb_t mnu;
  arb_init(eps);
  arb_init(k);
  arb_init(t);
  arb_init(pi);
  arb_init(epp);
  arb_init(epk);
  acb_init(tmps);
  acb_init(mnu);
  acb_init(trmp);
  arb_const_pi(pi, prec);
  arb_mul_si(eps, w, 2, prec);
  arb_mul(k, a, a, prec);
  arb_sub_si(k, k, 1, prec);
  arb_neg(k, k);
  arb_sqrt(k, k, prec);
  arb_mul_si(t, a, -m, prec);
  arb_add(t, eps, t, prec);
  arb_div(t, t, k, prec);
  arb_add(epp, eps, t, prec);
  arb_div_si(epp, epp, 2, prec);
  arb_mul(epk, eps, k, prec);
  acb_add_si(mnu, nu, 1, prec);
  acb_neg(mnu, mnu);
  // Parameter set
  AMPRps set;
  set.s=s;
  set.m=m;
  set.nmax=nmax;
  arb_init(set.eps);
  arb_init(set.epk);
  arb_init(set.epp);
  arb_init(set.ev);
  acb_init(set.nu);
  arb_init(set.a);
  arb_init(set.k);
  arb_init(set.t);
  arb_set(set.eps, eps);
  arb_set(set.epp, epp);
  arb_set(set.epk, epk);
  arb_set(set.ev, ev);
  arb_set(set.k, k);
  arb_set(set.a, a);
  arb_set(set.t, t);
  acb_set(set.nu, nu);
  set.aln=_acb_vec_init(nmax+1);
  set.bln=_acb_vec_init(nmax+1);
  set.gln=_acb_vec_init(nmax+1);
  _acb_vec_indeterminate(set.aln, nmax+1);
  _acb_vec_indeterminate(set.bln, nmax+1);
  _acb_vec_indeterminate(set.gln, nmax+1);
  // Evaluation
  int strike=0;
  acb_one(anp);
  for (int i=1; i<size; i++) {
    acb_cfi(tmps, i, cnmax, AMPR_f1, AMPR_f2, prec/2, prec, &set);
    acb_mul(anp+i, anp+i-1, tmps, prec);
    if (i-1<nmax && acb_is_finite(set.aln+i-1)) {
      acb_div(anp+i, anp+i, set.aln+i-1, prec);
    } else {
      AMPR_f1(tmps, i-1, prec, &set);
      acb_div(anp+i, anp+i, tmps, prec);
      if (i-1<nmax) {
        acb_set(set.aln+i-1, tmps);
      }
    }
    if (strike==2) {
      break;
    }
    {
      arb_t tmp;
      arb_init(tmp);
      acb_abs(tmp, anp+i, prec);
      if (arb_lt(tmp, tol)) {
        strike++;
      }
      arb_clear(tmp);
    }
  }
  if (strike != 2) {
    *chk=0;
    goto cleanup;
  }
  strike=0;
  acb_mul(tmps, anp+1, set.aln, prec);
  acb_mul_si(trmp, set.bln, 1, prec);
  acb_add(trmp, trmp, tmps, prec);
  AMPR_gln(tmps, 0, prec, &set);
  acb_div(trmp, trmp, tmps, prec);
  acb_neg(trmp, trmp);
  // Preparation for evaluating anm
  _acb_vec_indeterminate(set.aln, nmax+1);
  _acb_vec_indeterminate(set.bln, nmax+1);
  _acb_vec_indeterminate(set.gln, nmax+1);
  acb_set(set.nu, mnu);
  acb_one(anm);
  for (int i=1; i<size; i++) {
    acb_cfi(tmps, i, cnmax, AMPR_f1, AMPR_f2, prec/2, prec, &set);
    acb_mul(anm+i, anm+i-1, tmps, prec);
    if (i-1<nmax && acb_is_finite(set.aln+i-1)) {
      acb_div(anm+i, anm+i, set.aln+i-1, prec);
    } else {
      AMPR_f1(tmps, i-1, prec, &set);
      acb_div(anm+i, anm+i, tmps, prec);
      if (i-1<nmax) {
        acb_set(set.aln+i-1, tmps);
      }
    }
    if (i==1) {
      if (!acb_overlaps(trmp, anm+1)) {
        *chk=0;
        goto cleanup;
      }
    }
    if (strike==2) {
      break;
    }
    {
      arb_t tmp;
      arb_init(tmp);
      acb_abs(tmp, anp+i, prec);
      if (arb_lt(tmp, tol)) {
        strike++;
      }
      arb_clear(tmp);
    }
  }
  if (strike != 2) {
    *chk=0;
    goto cleanup;
  }

  // Cleanup
cleanup:
  arb_clear(set.eps);
  arb_clear(set.epk);
  arb_clear(set.epp);
  arb_clear(set.ev);
  acb_clear(set.nu);
  arb_clear(set.a);
  arb_clear(set.k);
  arb_clear(set.t);
  _acb_vec_clear(set.aln, nmax+1);
  _acb_vec_clear(set.bln, nmax+1);
  _acb_vec_clear(set.gln, nmax+1);
  arb_clear(eps);
  arb_clear(k);
  arb_clear(t);
  arb_clear(pi);
  arb_clear(epp);
  arb_clear(epk);
  acb_clear(tmps);
  acb_clear(mnu);
  acb_clear(trmp);
}

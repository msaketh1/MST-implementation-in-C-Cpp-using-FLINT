/*
 * continued_fraction.c - continued fractions and a secant root finder on Arb balls
 *
 * The Black Hole Perturbation Toolkit evaluates its continued fractions with the
 * helper CF (Teukolsky and SpinWeightedSpheroidalHarmonics packages). Here they are
 * evaluated with the modified Lentz algorithm instead, and the iteration stops
 * when the update factor is indistinguishable from 1 at the working precision.
 */
#include "mst.h"

void arb_cfi(arb_t res, int n0, int nmax, void (*arb_a)(arb_t, int, slong, void*),
    void (*arb_b)(arb_t, int, slong, void*), int sft, slong prec, void* params) {
  int min=0;
  arb_t ores, tiny, fm1, cm1, dm1, norm, aval, bval;
  arb_init(aval), arb_init(bval), arb_init(ores);
  arb_init(tiny);
  arb_init(fm1);
  arb_init(cm1);
  arb_init(dm1);
  arb_init(norm);
  arb_zero(ores);
  arb_one(tiny);
  arb_mul_2exp_si(tiny, tiny, -sft);
  arb_b(bval, n0-1, prec, params);
  if (arb_contains_zero(bval)) {
    arb_set(fm1, tiny);
  } else {
    arb_set(fm1, bval);
  }
  arb_set(cm1, fm1);
  arb_zero(dm1);
  arb_set(norm, fm1);
  for (int i=n0; i<n0+nmax; i++) {
    arb_b(bval, i, prec, params);
    arb_a(aval, i, prec, params);
    arb_mul(dm1, dm1, aval, prec);
    arb_add(dm1, bval, dm1, prec);
    if (arb_contains_zero(dm1)) {
      arb_set(dm1, tiny);
    }
    arb_div(cm1, aval, cm1, prec);
    arb_add(cm1, bval, cm1, prec);
    if (arb_contains_zero(cm1)) {
      arb_set(cm1, tiny);
    }
    arb_inv(dm1, dm1, prec);
    arb_mul(ores, cm1, dm1, prec);
    arb_mul(fm1, fm1, ores, prec);
    if (i>n0+min && arb_contains_si(ores, 1)) {
      arb_sub(res, fm1, norm, prec);
      goto cleanup;
    }
  }
  arb_sub(res, fm1, norm, prec);
cleanup:
  arb_clear(aval), arb_clear(bval), arb_clear(ores);
  arb_clear(tiny);
  arb_clear(fm1);
  arb_clear(cm1);
  arb_clear(dm1);
  arb_clear(norm);
  return;
}

// Continued fractions for complex numbers
void acb_cfi(acb_t res, int n0, int nmax, void (*acb_a)(acb_t, int, slong, void*),
    void (*acb_b)(acb_t, int, slong, void*), int sft, slong prec, void* params) {
  int min=0;
  acb_t ores, tiny, fm1, cm1, dm1, norm, aval, bval;
  acb_init(aval), acb_init(bval), acb_init(ores);
  acb_init(tiny);
  acb_init(fm1);
  acb_init(cm1);
  acb_init(dm1);
  acb_init(norm);
  acb_zero(ores);
  acb_one(tiny);
  acb_mul_2exp_si(tiny, tiny, -sft);
  acb_b(bval, n0-1, prec, params);
  if (acb_contains_zero(bval)) {
    acb_set(fm1, tiny);
  } else {
    acb_set(fm1, bval);
  }
  acb_set(cm1, fm1);
  acb_zero(dm1);
  acb_set(norm, fm1);
  for (int i=n0; i<n0+nmax; i++) {
    acb_b(bval, i, prec, params);
    acb_a(aval, i, prec, params);
    acb_mul(dm1, dm1, aval, prec);
    acb_add(dm1, bval, dm1, prec);
    if (acb_contains_zero(dm1)) {
      acb_set(dm1, tiny);
    }
    acb_div(cm1, aval, cm1, prec);
    acb_add(cm1, bval, cm1, prec);
    if (acb_contains_zero(cm1)) {
      acb_set(cm1, tiny);
    }
    acb_inv(dm1, dm1, prec);
    acb_mul(ores, cm1, dm1, prec);
    acb_mul(fm1, fm1, ores, prec);
    acb_sub_si(ores, ores, 1, prec);
    if (i>n0+min && acb_contains_zero(ores)) {
      acb_sub(res, fm1, norm, prec);
      goto cleanup;
    }
  }
  acb_sub(res, fm1, norm, prec);
cleanup:
  acb_clear(aval), acb_clear(bval), acb_clear(ores);
  acb_clear(tiny);
  acb_clear(fm1);
  acb_clear(cm1);
  acb_clear(dm1);
  acb_clear(norm);
  return;
}

void secant_f(void (*arb_f)(arb_t, const arb_t, slong, void*), void* params, arb_t arb_arr[2],
    const arb_t x0, int sftsi, slong prec, int max, int *nmax) {
  // Initialize (must clear all)
  arb_t xprv, xsft, xcur, xnxt;
  arb_init(xprv);
  arb_init(xsft);
  arb_init(xcur);
  arb_init(xnxt);
  // shift
  arb_set_ui(xsft, 1);
  arb_mul_2exp_si(xsft, xsft, -sftsi);
  arb_t fprv, fcur;
  arb_init(fprv);
  arb_init(fcur);
  arb_add(xcur, x0, xsft, prec);
  arb_set(xprv, x0);
  if (arb_overlaps(xprv, xcur)) {
    arb_indeterminate(arb_arr[0]);
    arb_indeterminate(arb_arr[1]);
    goto cleanup;
  }
  for (int i=0; i<max; i++) {
    if (i==0) {
      arb_f(fprv, xprv, prec, params);
    } else {
      arb_set(fprv, fcur);
    }
    arb_f(fcur, xcur, prec, params);
    if (arb_contains_zero(fcur)) {
      *nmax=1;
      arb_set(arb_arr[0], xcur);
      arb_set(arb_arr[1], fcur);
      goto cleanup;
    } else if (arb_contains_zero(fprv)) {
      *nmax=1;
      arb_set(arb_arr[0], xprv);
      arb_set(arb_arr[1], fprv);
      goto cleanup;
    } else if (arb_overlaps(fcur, fprv)) {
      arb_indeterminate(arb_arr[0]);
      arb_indeterminate(arb_arr[1]);
      goto cleanup;
    }
    arb_sub(xnxt, xcur, xprv, prec);
    arb_mul(xnxt, xnxt, fcur, prec);
    arb_sub(fprv, fcur, fprv, prec);
    arb_div(xnxt, xnxt, fprv, prec);
    arb_sub(xnxt, xcur, xnxt, prec);
    arb_set(xprv, xcur);
    arb_set(xcur, xnxt);
    arb_set(arb_arr[0], xcur);
    arb_set(arb_arr[1], fcur);
  }
cleanup:
  arb_clear(xprv);
  arb_clear(xsft);
  arb_clear(xcur);
  arb_clear(xnxt);
  arb_clear(fprv);
  arb_clear(fcur);
  return;
}

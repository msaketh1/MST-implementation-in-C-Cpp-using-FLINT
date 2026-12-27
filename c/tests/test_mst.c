/*
 * Tests of the C library against numbers that were not produced by it:
 *  - values computed with the Black Hole Perturbation Toolkit in Mathematica
 *  - energy conservation: when transmission into the hole is negligible, the
 *    scattering phases of both parities must have modulus one
 */
#include "mst.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failed=0;

static double mid(const arb_t x) {
  return arf_get_d(arb_midref(x), ARF_RND_NEAR);
}

static void check(const char* name, double got, double want, double reltol) {
  double err=(want==0.0) ? fabs(got) : fabs(got/want-1.0);
  int ok=err<=reltol;
  if (!ok) failed++;
  printf("%-4s %-34s got %.16g, expected %.16g\n", ok ? "ok" : "FAIL", name, got, want);
}

/* Eigenvalue quoted in the test suite of SpinWeightedSpheroidalHarmonics. */
static void test_eigenvalue(void) {
  arb_t ev, g;
  arb_init(ev);
  arb_init(g);
  arb_set_str(g, "1.2345", 128);
  guess_vec v=SWSHEV(ev, 2, 10, 10, g, 128, 500, 64);
  free(v.evec);
  check("lambda, s=2 l=10 m=10 g=1.2345", mid(ev), 79.76477183487565, 1e-14);
  arb_clear(ev);
  arb_clear(g);
}

/* s=-2 l=50 m=2, a=0, w=14.1, computed with the Teukolsky package. */
static void test_schwarzschild_high_frequency(void) {
  arb_t ev;
  acb_t nu, brat;
  arb_init(ev);
  acb_init(nu);
  acb_init(brat);
  int rp, success;
  guess_vec v=BrefBincRat(ev, nu, brat, -2, 50, 2, "14.1", "0", 0, "0", 128, 10000, 1.5, 150, 4000,
                          1000, 1500, 64, &rp, &success);
  free(v.evec);
  check("lambda, a=0 w=14.1 l=50", mid(ev), 2548.0, 0.0);
  check("Re nu, a=0 w=14.1 l=50", mid(acb_realref(nu)), 0.0, 1e-15);
  check("Im nu, a=0 w=14.1 l=50", mid(acb_imagref(nu)), -10.805204524020736, 1e-14);
  check("Re Bref/Binc, a=0 w=14.1 l=50", mid(acb_realref(brat)), -1.2682955598063277e-31, 1e-14);
  check("Im Bref/Binc, a=0 w=14.1 l=50", mid(acb_imagref(brat)), -1.982504657463428e-31, 1e-14);
  arb_clear(ev);
  acb_clear(nu);
  acb_clear(brat);
}

/* |(Re C + 12 i w)/(2 w)^4 * Bref/Binc| */
static void test_unitarity(int l, char* w, char* a) {
  slong prec=192;
  arb_t ev, W, A, g, re, im;
  acb_t nu, brat, phase;
  arb_init(ev);
  arb_init(W);
  arb_init(A);
  arb_init(g);
  arb_init(re);
  arb_init(im);
  acb_init(nu);
  acb_init(brat);
  acb_init(phase);
  int rp, success;
  guess_vec v=BrefBincRat(ev, nu, brat, -2, l, 2, w, "0", 0, a, prec, 10000, 1.5, 150, 4000,
                          1000, 1500, 64, &rp, &success);
  free(v.evec);
  arb_set_str(W, w, prec);
  arb_set_str(A, a, prec);
  arb_mul(g, W, A, prec);
  reC(re, ev, g, 2, prec);
  arb_mul_si(im, W, 12, prec);
  acb_set_arb_arb(phase, re, im);
  acb_mul(phase, phase, brat, prec);
  arb_mul_si(im, W, 2, prec);
  arb_pow_ui(im, im, 4, prec);
  acb_div_arb(phase, phase, im, prec);
  acb_abs(re, phase, prec);
  char name[100];
  snprintf(name, sizeof(name), "|phase|, a=%s w=%s l=%d", a, w, l);
  check(name, mid(re), 1.0, 1e-12);
  arb_clear(ev);
  arb_clear(W);
  arb_clear(A);
  arb_clear(g);
  arb_clear(re);
  arb_clear(im);
  acb_clear(nu);
  acb_clear(brat);
  acb_clear(phase);
}

int main(void) {
  test_eigenvalue();
  test_schwarzschild_high_frequency();
  test_unitarity(12, "0.5", "0");
  test_unitarity(12, "0.5", "0.8");
  test_unitarity(30, "2.0", "-0.99");
  test_unitarity(30, "2.0", "0.999");
  flint_cleanup();
  printf("%s\n", failed ? "FAILED" : "All tests passed");
  return failed ? 1 : 0;
}

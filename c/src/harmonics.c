/*
 * harmonics.c - spin-weighted spherical harmonics and the Teukolsky-Starobinsky constant
 *
 * acb_sYlm uses the same explicit finite sum as SpinWeightedSphericalHarmonicY in
 * the Black Hole Perturbation Toolkit.
 */
#include "mst.h"
#include "mst_internal.h"

void acb_sYlm(acb_t res, int s, int l, int m, char* th, char* ph, int prec) {
  fmpz_t sp2, sp3, tmp, fac1;
  arb_t p2, pi, sum, stb2, ctb2, Th, Ph, tmparb, fac2;
  fmpz_init(sp2);
  fmpz_init(sp3);
  fmpz_init(tmp);
  fmpz_init(fac1);
  arb_init(p2);
  arb_init(pi);
  arb_init(sum);
  arb_init(stb2);
  arb_init(ctb2);
  arb_init(Th);
  arb_init(Ph);
  arb_init(tmparb);
  arb_init(fac2);

  arb_set_str(Th, th, prec);
  arb_set_str(Ph, ph, prec);
  fmpz_fac_ui(sp2, l+m);
  fmpz_fac_ui(tmp, l-m);
  fmpz_mul(sp2, sp2, tmp);
  fmpz_mul_ui(sp2, sp2, 2*l+1); // sp2
  fmpz_fac_ui(sp3, l+s);
  fmpz_fac_ui(tmp, l-s);
  fmpz_mul(sp3, sp3, tmp); // sp3
  arb_const_pi(pi, prec); // pi
  arb_set_fmpz(p2, sp2);
  arb_div_fmpz(p2, p2, sp3, prec);
  arb_div(p2, p2, pi, prec);
  arb_div_si(p2, p2, 4, prec);
  arb_sqrt(p2, p2, prec); // p2

  arb_zero(sum);
  int m1= (m>s) ? m-s : 0;
  int m2= (m>-s) ? l-s : l+m;
  arb_div_si(tmparb, Th, 2, prec); // th/2
  arb_sin(stb2, tmparb, prec); // sin(th/2)
  arb_cos(ctb2, tmparb, prec); // cos(th/2)
  for (int r=m1; r<=m2; r++) {
    fmpz_bin_uiui(fac1, l-s, r);
    fmpz_bin_uiui(tmp, l+s, r+s-m);
    fmpz_mul_si(tmp, tmp, mpow(l-r-s));
    fmpz_mul(fac1, fac1, tmp); // fac1
    arb_pow_ui(fac2, stb2, 2*l-2*r-s+m, prec); // fac2
    arb_pow_ui(tmparb, ctb2, 2*r+s-m, prec);
    arb_mul(fac2, fac2, tmparb, prec); // fac2*fac3
    arb_addmul_fmpz(sum, fac2, fac1, prec); // sum=sum+fac2*fac1
  }
  if (m%2) {
    arb_neg(p2, p2);
  }
  arb_mul(sum, sum, p2, prec);
  acb_set_arb(res, Ph);
  acb_mul_onei(res, res);
  acb_mul_si(res, res, m, prec);
  acb_exp(res, res, prec);
  acb_mul_arb(res, res, sum, prec); // Final value

  // Cleanup
  fmpz_clear(sp2);
  fmpz_clear(sp3);
  fmpz_clear(tmp);
  fmpz_clear(fac1);
  arb_clear(p2);
  arb_clear(pi);
  arb_clear(sum);
  arb_clear(stb2);
  arb_clear(ctb2);
  arb_clear(Th);
  arb_clear(Ph);
  arb_clear(tmparb);
  arb_clear(fac2);
}

// Functions required to compute phase from bref/binc
void reC(arb_t res, const arb_t ev, const arb_t g, int m, int prec) {
  arb_t fac1, fac2, fac3, tmp, tmp2;
  arb_init(fac1);
  arb_init(fac2);
  arb_init(fac3);
  arb_init(tmp);
  arb_init(tmp2);

  arb_add_si(tmp2, g, -m, prec);
  arb_neg(tmp2, tmp2);
  arb_mul(tmp2, tmp2, g, prec);
  arb_mul_si(fac1, tmp2, 4, prec);
  arb_add_si(tmp, ev, 2, prec);
  arb_mul(tmp, tmp, tmp, prec);
  arb_add(fac1, fac1, tmp, prec); // fac1
  arb_mul_si(fac2, tmp2, 36, prec);
  arb_addmul(fac2, ev, ev, prec); // fac2
  arb_mul_si(fac3, tmp2, -48, prec);
  arb_mul_si(tmp, g, 48, prec);
  arb_addmul(fac3, tmp, g, prec); // fac3
  arb_mul_si(res, ev, 2, prec);
  arb_add_si(res, res, 3, prec);
  arb_mul(res, res, fac3, prec);
  arb_addmul(res, fac1, fac2, prec);
  arb_mul_si(tmp, g, -144, prec);
  arb_addmul(res, tmp, g, prec);
  arb_sqrt(res, res, prec); // res

  arb_clear(fac1);
  arb_clear(fac2);
  arb_clear(fac3);
  arb_clear(tmp);
  arb_clear(tmp2);
}

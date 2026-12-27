/*
 * mst.h - Mano-Suzuki-Takasugi (MST) method for the Teukolsky equation in C
 *
 * A port of parts of the Black Hole Perturbation Toolkit (https://bhptoolkit.org,
 * MIT License) from Mathematica to C, on top of the ball arithmetic of FLINT/Arb.
 * See the header comment of each source file for what was ported from where.
 *
 * Conventions: G = c = M = 1, a is the spin of the black hole, w the frequency,
 * g = a*w the spheroidicity, eps = 2*w. Every arb_t/acb_t result carries a
 * rigorous error radius for the arithmetic that produced it (but not for
 * truncating an infinite sum or fraction). `prec` is the working precision in bits.
 */
#ifndef MST_H
#define MST_H

#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/flint.h>
#include <stddef.h>

/* ---- continued_fraction.c ------------------------------------------------ */

typedef void (*arb_term_fn)(arb_t, int, slong, void*);
typedef void (*acb_term_fn)(acb_t, int, slong, void*);

/* Continued fraction a(n0)/(b(n0) + a(n0+1)/(b(n0+1) + ...)), at most nmax terms.
 * Vanishing denominators are replaced by 2^-sft (modified Lentz algorithm). */
void arb_cfi(arb_t res, int n0, int nmax, arb_term_fn arb_a, arb_term_fn arb_b, int sft,
             slong prec, void* params);
void acb_cfi(acb_t res, int n0, int nmax, acb_term_fn acb_a, acb_term_fn acb_b, int sft,
             slong prec, void* params);

/* Secant method started from x0 and x0 + 2^-sftsi. arb_arr receives the root and
 * the residual there, or indeterminate balls if the iteration breaks down. */
void secant_f(void (*arb_f)(arb_t, const arb_t, slong, void*), void* params, arb_t arb_arr[2],
              const arb_t x0, int sftsi, slong prec, int max, int* nmax);

/* ---- spheroidal.c -------------------------------------------------------- */

/* Double-precision expansion of a spheroidal harmonic in spherical harmonics
 * l = llow, ..., llup. The caller must free(evec). */
typedef struct {
  double guess;
  double* evec;
  int size;
  int llow;
  int llup;
} guess_vec;

/* Eigenvalue ev = lambda of the spin-weighted spheroidal equation (the convention
 * of the toolkit, lambda = l(l+1) - s(s+1) for g = 0) and the expansion above. */
guess_vec SWSHEV(arb_t ev, int s, int l, int m, const arb_t g, slong prec, int nmax, int sft);

/* ---- monodromy.c --------------------------------------------------------- */

/* Renormalised angular momentum nu from nmax terms of the recurrences. errt is
 * |Im/Re| of cos(2 pi nu), which should vanish for real frequency. */
void RAMM(acb_t nu, arb_t errt, const arb_t w, const arb_t a, const arb_t ev, int s, int l,
          int m, slong prec, size_t nmax);

/* The same, with nmax increased by 30% at a time (up to nmaxlim) until errt is
 * consistent with zero (toggle = 1) or below tol (toggle = 0). */
void AD_RAMM(acb_t nu, arb_t w, arb_t a, arb_t ev, int s, int l, int m, slong prec, int nmax,
             int nmaxlim, arb_t tol, int toggle);

/* ---- coefficients.c ------------------------------------------------------ */

/* MST coefficients a_n / a_0 for n = 0, ..., size-1, for nu (anp) and for -nu-1
 * (anm, which equals the negative-n coefficients for nu). *chk is 0 on failure. */
void Amprat(acb_ptr anp, acb_ptr anm, int size, const arb_t w, const arb_t a, const arb_t ev,
            const acb_t nu, int s, int l, int m, slong prec, int nmax, int cnmax, int* chk,
            arb_t tol, int toggle);

/* ---- amplitudes.c -------------------------------------------------------- */

/* B_ref / B_inc for given lambda and nu. *bchk is 0 if the result has fewer than
 * tolbits accurate bits. */
void Brbbi(acb_t rat, int size, const arb_t w, const arb_t a, const arb_t ev, const acb_t nu,
           int s, int l, int m, slong prec, int nmax, int tolbits, int* bchk);

/* lambda, nu and B_ref / B_inc at frequency w + w_sft*delta_w and spin a, all
 * given as decimal strings so that no accuracy is lost on input. The precision is
 * raised from prec until brat has brat_tolbits accurate bits or precmax is
 * reached; *rp is the precision that was enough. The caller must free the evec
 * of the returned struct. */
guess_vec BrefBincRat(arb_t ev, acb_t nu, acb_t brat, int s, int l, int m, char* w,
                      char* delta_w, int w_sft, char* a, slong prec, int precmax, double scale,
                      int nu_seed, int nu_seedmax, int brat_size, int brat_nmax,
                      int brat_tolbits, int* rp, int* success);

/* ---- harmonics.c --------------------------------------------------------- */

/* Spin-weighted spherical harmonic sYlm(th, ph). The sum alternates in sign, so
 * large l needs a working precision well above the accuracy wanted. */
void acb_sYlm(acb_t res, int s, int l, int m, char* th, char* ph, int prec);

/* Real part of the Teukolsky-Starobinsky constant for s = -2. */
void reC(arb_t res, const arb_t ev, const arb_t g, int m, int prec);

/* ---- series_reduction.c -------------------------------------------------- */

typedef struct {
  double real;
  double imag;
} cdouble;

/* Apply one factor (k factors) of 1 - cos(theta) to the szfV coefficients ref[l-lmin]
 * of an expansion in sYlm with s = -2, m = 2. */
void series_redux_oa(cdouble* ref, size_t szfV, int lmin);
void series_redux_oa_mult(cdouble* ref, size_t k, size_t szfV, int lmin);

#endif

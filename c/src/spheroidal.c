/*
 * spheroidal.c - spin-weighted spheroidal eigenvalue
 *
 * Port of SWSHEigenvalueSpectral and SWSHEigenvalueLeaver from the
 * SpinWeightedSpheroidalHarmonics package of the Black Hole Perturbation Toolkit.
 *
 *  1. A double-precision spherical-harmonic expansion (a small banded symmetric
 *     matrix, diagonalised with LAPACK) gives an initial guess. Its eigenvector is
 *     kept: it expands the spheroidal harmonic in spherical harmonics.
 *  2. Leaver's continued-fraction equation is solved at the working precision,
 *     starting from that guess.
 */
#include "mst.h"
#include "mst_internal.h"
#include <lapacke.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Matrix elements of the spherical expansion (kHat, k2 and kTilde2 in the toolkit). */
static double eg_khat(int s, int l, int m, double g) {
  if (l==0 && m==0) return g*g/3.0;
  return -l*(1.0+l) + (2.0*m*s*s*g)/(l + l*l) + (1.0/3.0)*(1.0 + (2.0*(l+l*l-3.0*m*m)*(l+l*l-3.0*s*s))/(l*(-3.0+l+2.0*2.0*2.0*l*l+2.0*2.0*l*l*l))) * g*g;
}

static double eg_k2(int s, int l, int m, double g) {
  return (sqrt((1.0+l-m)*(2.0+l-m)*(1.0+l+m)*(2.0+l+m)*(1.0+l-s)*(2.0+l-s)*(1.0+l+s)*(2.0+l+s)/((1.0+2.0*l)*(2.0+3.0+2.0*l))) * g*g)/((1.0+l)*(2.0+l)*(3.0+2.0*l));
}

static double eg_kT2(int s, int l, int m, double g) {
  if (l == 0 && m == 0) return -2.0*s*sqrt((1.0-s*s)/3.0) * g;
  return -(2.0*s*sqrt(((1.0+2.0*l+l*l-m*m)*(1.0+2.0*l+l*l-s*s))/(3.0+8.0*l+4.0*l*l)) * g * (2.0*l+l*l+m*g)) / (l*(2.0+3.0*l+l*l));
}

static guess_vec spherical_guess_exp(int s, int l, int m, double gg, int size) {
  int nupr=(ceil(fabs((3.0/2.0)*gg)))+5;
  int nup=(nupr>size) ? nupr : size;
  int lmin= (abs(s)>abs(m)) ? abs(s) : abs(m);
  int ndwn = (l-lmin<nup) ? l-lmin : nup;
  int N=nup+ndwn+1;
  double* A = (double*)calloc(N*N, sizeof(double));
  for (int i=0; i<N; i++) {
    A[i + i*N] = eg_khat(s, l-ndwn+i, m, gg);
    if (i>=1) A[i + (i-1)*N] = eg_kT2(s, l-ndwn+i-1, m, gg);
    if (i>=2) A[i + (i-2)*N] = eg_k2(s, l-ndwn+i-2, m, gg);
    if (i<=N-2) A[i + (i+1)*N] = eg_kT2(s, l-ndwn+i, m, gg);
    if (i<=N-3) A[i + (i+2)*N] = eg_k2(s, l-ndwn+i, m, gg);
  }
  // LAPACKE expects column-major order
  int info;
  double* w = (double*)malloc(N * sizeof(double)); // eigenvalues

  // Compute all eigenvalues and eigenvectors of symmetric matrix
  info = LAPACKE_dsyev(LAPACK_COL_MAJOR, 'V', 'U', N, A, N, w);

  guess_vec ret={0.0, NULL, 0, 0, 0};

  if (info>0) {
    printf("Eigenvalue computation did not converge.\n");
    free(A);
    free(w);
    return ret;
  }
  int mid = floor((nup+ndwn)/2)+1;
  int relv=(l-lmin+1) < mid ? l-lmin+1 : mid;
  int sign= (A[relv+N*nup]>=0) ? 1 : -1;
  double *evec = (double*)calloc(N, sizeof(double));
  for (int i=0; i<N; i++) {
    evec[i]=A[i+N*nup]*sign;
  }
  int llow=l-ndwn;
  int llup=l+nup;

  ret.evec=evec;
  double tmp=w[nup];
  ret.guess=-tmp-s*(s+1);
  ret.size=N;
  ret.llow=llow;
  ret.llup=llup;

  free(w);
  free(A);
  return ret;
}

/* Coefficients of Leaver's three-term recurrence (alpha_n, beta_n, gamma_n in the toolkit). */
static void SEV_fa(arb_t res, int n, const arb_t g, int al, int be, int s, slong prec) {
  arb_mul_si(res, g, -4*(n+al+1)*(n+be+1)*((n)+(al+be)/(2)+(1+s)), prec);
  arb_div_si(res, res, ((2*n+al+be+2))*((2*n+al+be+3)), prec);
}

static void SEV_fb(arb_t res, int n, const arb_t g, const arb_t A, int al, int be, int m,
    int s, slong prec) {
  arb_t gsq, rp1, rp2;
  arb_init(gsq);
  arb_init(rp1);
  arb_init(rp2);
  arb_mul(gsq, g, g, prec);
  arb_set(rp1, A);
  arb_add_si(rp1, rp1, s*(s+1), prec);
  arb_add(rp1, rp1, gsq, prec);
  arb_sub_si(rp1, rp1, (n+(al+be)/2)*(n+(al+be)/2+1), prec);
  arb_mul_si(rp2, g, (8*m*s*s), prec);
  arb_div_si(rp2, rp2, (2*n+al+be)*(2*n+al+be+2), prec);
  arb_add(res, rp1, rp2, prec);
  arb_clear(gsq);
  arb_clear(rp1);
  arb_clear(rp2);
}

static void SEV_fg(arb_t res, int n, const arb_t g, int al, int be, int s, slong prec) {
  arb_mul_si(res, g, (4*n*(n+al+be))*((n)+(al+be)/(2)-(s)), prec);
  arb_div_si(res, res, ((2*n+al+be-1)*(2*n+al+be)), prec);
}

typedef struct {
  int m;
  int s;
  int al;
  int be;
  int ninv;
  int nmax;
  int sft;
  arb_t g;
  arb_t A;
} SEV_params;

/* Partial numerators and denominators of the two continued fractions,
 * above (a) and below (b) the inversion point ninv. */
static void SEV_f1a(arb_t res, int n, slong prec, void* params) {
  SEV_params* f1ps=(SEV_params*) params;
  arb_t rp1, rp2;
  arb_init(rp1);
  arb_init(rp2);
  SEV_fa(rp1, n-1, f1ps->g, f1ps->al, f1ps->be, f1ps->s, prec);
  SEV_fg(rp2, n, f1ps->g, f1ps->al, f1ps->be, f1ps->s, prec);
  arb_neg(rp1, rp1);
  arb_mul(res, rp1, rp2, prec);
  arb_clear(rp1);
  arb_clear(rp2);
}

static void SEV_f2a(arb_t res, int n, slong prec, void* params) {
  SEV_params* f1ps=(SEV_params*) params;
  SEV_fb(res, n, f1ps->g, f1ps->A, f1ps->al, f1ps->be, f1ps->m, f1ps->s, prec);
}

static void SEV_RHS(arb_t res, slong prec, void* params) {
  SEV_params* RHSps=(SEV_params*) params;
  arb_cfi(res, (RHSps->ninv)+1, RHSps->nmax, SEV_f1a, SEV_f2a, RHSps->sft, prec, RHSps);
  arb_neg(res, res);
}

static void SEV_f1b(arb_t res, int n, slong prec, void* params) {
  SEV_params* f1ps=(SEV_params*) params;
  int ninv=f1ps->ninv;
  arb_t rp1, rp2;
  arb_init(rp1);
  arb_init(rp2);
  SEV_fa(rp1, ninv-n, f1ps->g, f1ps->al, f1ps->be, f1ps->s, prec);
  SEV_fg(rp2, ninv-n+1, f1ps->g, f1ps->al, f1ps->be, f1ps->s, prec);
  arb_neg(rp1, rp1);
  arb_mul(res, rp1, rp2, prec);
  arb_clear(rp1);
  arb_clear(rp2);
}

static void SEV_f2b(arb_t res, int n, slong prec, void* params) {
  SEV_params* f1ps=(SEV_params*) params;
  int ninv=f1ps->ninv;
  SEV_fb(res, ninv-n, f1ps->g, f1ps->A, f1ps->al, f1ps->be, f1ps->m, f1ps->s, prec);
}

static void SEV_LHS(arb_t res, slong prec, void* params) {
  arb_t fbval;
  arb_init(fbval);
  SEV_params* LHSps=(SEV_params*) params;
  arb_cfi(res, 1, LHSps->ninv, SEV_f1b, SEV_f2b, LHSps->sft, prec, LHSps);
  SEV_fb(fbval, LHSps->ninv, LHSps->g, LHSps->A, LHSps->al, LHSps->be, LHSps->m, LHSps->s, prec);
  arb_add(res, res, fbval, prec);
  arb_clear(fbval);
}

/* Function whose root is the eigenvalue. */
static void SEV_diff(arb_t res, const arb_t x0, slong prec, void* params) {
  SEV_params* diffps=(SEV_params*) params;
  arb_set(diffps->A, x0);
  arb_t rp1;
  arb_t rp2;
  arb_init(rp1);
  arb_init(rp2);
  SEV_LHS(rp1, prec, params);
  SEV_RHS(rp2, prec, params);
  arb_sub(res, rp1, rp2, prec);
  arb_clear(rp1);
  arb_clear(rp2);
}

guess_vec SWSHEV(arb_t ev, int s, int l, int m, const arb_t g, slong prec, int nmax, int sft) {
  if (arb_contains_zero(g)) {
    arb_set_si(ev, l*(l+1)-s*(s+1));
    guess_vec pack={0.0, NULL, 0, 0, 0};
    pack.guess=l*(l+1)-s*(s+1);
    pack.evec=(double*)calloc(1, sizeof(double));
    pack.evec[0]=1.0;
    pack.llow=l;
    pack.llup=l;
    pack.size=1;
    return pack;
  }
  // Spinning case below
  arb_indeterminate(ev);
  arb_t gsq, gm, vgs, arb_arr[2];
  arb_init(gsq);
  arb_init(gm);
  arb_init(vgs);
  arb_init(arb_arr[0]);
  arb_init(arb_arr[1]);
  SEV_params set;
  arb_init(set.A);
  arb_init(set.g);
  arb_pow_ui(gsq, g, 2, prec);
  arb_mul_si(gm, g, 2*m, prec);
  arb_neg(gm, gm);
  double gd=arf_get_d(arb_midref(g), ARF_RND_NEAR);
  guess_vec pack=spherical_guess_exp(s, l, m, gd, 0);
  double guess=pack.guess;
  arb_set_d(vgs, guess);
  int al=abs(m+s);
  int be=abs(m-s);
  set.s=s;
  set.m=m;
  set.al=al;
  set.be=be;
  set.ninv=l-max(abs(m), abs(s));
  set.nmax=nmax;
  set.sft=sft;
  arb_set(set.g, g);
  arb_set(set.A, vgs);
  int err=0;
  secant_f(SEV_diff, &set, arb_arr, vgs, prec/2, prec, 100, &err);
  arb_set(ev, arb_arr[0]);
  arb_add(ev, ev, gm, prec);
  arb_add(ev, ev, gsq, prec);
  // Clearing
  arb_clear(gsq);
  arb_clear(gm);
  arb_clear(vgs);
  arb_clear(arb_arr[0]);
  arb_clear(arb_arr[1]);
  arb_clear(set.A);
  arb_clear(set.g);
  return pack;
}

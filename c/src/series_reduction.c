/*
 * series_reduction.c - series reduction of the on-axis partial-wave sum
 *
 * The partial-wave sum for f(theta) does not converge. Multiplying it by
 * (1 - cos theta)^k and re-expanding in spin-weighted spherical harmonics gives a
 * sum that does. One call of series_redux_oa applies one factor of
 * (1 - cos theta) to the coefficients, for s = -2 and m = 2 (on-axis incidence).
 */
#include "mst.h"
#include "mst_internal.h"
#include <math.h>

/* Coefficients of cos(theta) sYlm in the basis of l-1, l and l+1. */
static cdouble SRI0(int j, int m) {
  cdouble ret={0, 0};
  ret.real=2.0*m/(j*(j+1.0));
  return ret;
}

static cdouble SRIp(int j, int m) {
  cdouble ret={0, 0};
  ret.real=sqrt((-4.0+j*j)*(j*j-m*m)/(j*j*(-1.0+4.0*j*j)));
  return ret;
}

static cdouble SRIm(int j, int m) {
  cdouble ret={0, 0};
  ret.real=sqrt((-4.0+(j+1.0)*(j+1.0))*(1.0+j-m)*(1.0+j+m)/((1.0+j)*(1.0+j)*(3.0+8.0*j+4.0*j*j)));
  return ret;
}

void series_redux_oa(cdouble* ref, size_t szfV, int lmin) {
  if (szfV==1) return;

  int m = 2;

  cdouble prv={0, 0}, tmp;
  cdouble temp;
  for (size_t i = 0; i < szfV; ++i) {
    int j = lmin + i;
    tmp = ref[i];
    temp = SRI0(j, m);
    mut_neg(&temp);
    temp.real+=1;
    mut_mul(ref+i, temp);

    if (j == lmin) {
      // first element
      temp=mul(ref[i+1], SRIm(j, m));
      mut_neg(&temp);
      mut_add(ref+i, temp);
    } else if (i == szfV-1) {
      // last element
      temp=mul(prv, SRIp(j, m));
      mut_neg(&temp);
      mut_add(ref+i, temp);
    } else {
      // middle elements
      temp=mul(prv, SRIp(j, m));
      mut_addmul(&temp, ref[i+1], SRIm(j, m));
      mut_neg(&temp);
      mut_add(ref+i, temp);
    }
    prv=tmp;
  }
}

void series_redux_oa_mult(cdouble* ref, size_t k, size_t szfV, int lmin) {
  for (size_t i=0; i<k; i++) {
    series_redux_oa(ref, szfV, lmin);
  }
}

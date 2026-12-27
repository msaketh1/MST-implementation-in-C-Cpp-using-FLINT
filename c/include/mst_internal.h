/* Small helpers shared by the library and the programs. */
#ifndef MST_INTERNAL_H
#define MST_INTERNAL_H

#include "mst.h"

static inline int max(int a, int b) {
  if (a>b) return a;
  return b;
}

/* ceil(n/2) */
static inline unsigned int roof(unsigned int n) {
  return (n+1)>>1;
}

/* (-1)^n */
static inline int mpow(int n) {
  if (n%2) return -1;
  else return 1;
}

/* Position of mode (l, m) in an array that starts at l = lmin: only m = 2 is
 * stored if toggle is set (on-axis), all m from -l to l otherwise. */
static inline int accessor(int l, int m, int lmin, int toggle) {
  if (toggle) {
    return l-lmin;
  }
  if (m>l || m<-l) {
    return -1;
  }
  return (l-1)*(l+1)-(lmin-1)*(lmin+1)+(m+l);
}

/* Arithmetic on cdouble */
static inline cdouble mul(const cdouble a, const cdouble b) {
  cdouble ret;
  ret.real=a.real*b.real-a.imag*b.imag;
  ret.imag=a.real*b.imag+a.imag*b.real;
  return ret;
}
static inline void mut_add(cdouble* a, const cdouble b) {
  a->real+=b.real;
  a->imag+=b.imag;
}
static inline void mut_mul(cdouble* a, const cdouble b) {
  double tmp=a->real;
  a->real=a->real*b.real-a->imag*b.imag;
  a->imag=tmp*b.imag+a->imag*b.real;
}
static inline void mut_mul_d(cdouble* a, const double b) {
  a->real*=b;
  a->imag*=b;
}
static inline void mut_neg(cdouble* a) {
  a->real=-a->real;
  a->imag=-a->imag;
}
static inline void mut_addmul(cdouble* a, const cdouble b, const cdouble c) {
  cdouble temp=mul(b, c);
  mut_add(a, temp);
}

#endif

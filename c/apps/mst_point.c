/*
 * mst_point - lambda, nu and B_ref/B_inc for a single mode of the s = -2 Teukolsky
 * equation, at frequency w + k*dw and spin a.
 */
#include "mst.h"
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char* argv[]) {
  if (argc<9) {
    fprintf(stderr, "Usage: %s l m w dw k a precision target-precision\n"
                    "  frequency w + k*dw and spin a in units M = 1; precisions in bits\n"
                    "  e.g. %s 2 2 0.1 0 0 0.5 128 64\n", argv[0], argv[0]);
    return 1;
  }
  int s=-2;
  int l=atoi(argv[1]);
  int m=atoi(argv[2]);
  char* w=argv[3];
  char* dw=argv[4];
  int j=atoi(argv[5]);
  char* a=argv[6];
  slong prec=atoi(argv[7]);
  int tolbits=atoi(argv[8]);

  int seednu=150;    // first number of terms in the nu computation
  int size=1000;     // number of MST coefficients available
  int esize=1500;    // number of cached recurrence coefficients
  double scale=1.5;  // growth of the working precision on failure

  arb_t eva;
  acb_t nu, brat;
  arb_init(eva);
  acb_init(nu);
  acb_init(brat);
  int rp=prec;
  int success=1;
  guess_vec ret=BrefBincRat(eva, nu, brat, s, l, m, w, dw, j, a, prec, 10000, scale, seednu, 4000,
                            size, esize, tolbits, &rp, &success);
  free(ret.evec);
  if (success) {
    printf("s=%d l=%d m=%d w=%s+%d*%s a=%s (working precision %d bits)\n", s, l, m, w, j, dw, a, rp);
    printf("lambda    = ");
    arb_printn(eva, tolbits/3, 1);
    printf("\nnu        = ");
    acb_printn(nu, tolbits/3, 1);
    printf("\nBref/Binc = ");
    acb_printn(brat, tolbits/3, 1);
    printf("\n");
  }
  arb_clear(eva);
  acb_clear(nu);
  acb_clear(brat);
  flint_cleanup();
  return success ? 0 : 1;
}

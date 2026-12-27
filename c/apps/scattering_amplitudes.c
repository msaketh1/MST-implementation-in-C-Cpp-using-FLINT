/*
 * scattering_amplitudes - f(theta) and g(theta) from a table written by mst_scan
 *
 * Reads the on-axis coefficients (cMST_fg_oa_1_*.txt), applies the second-order
 * series reduction to f, and sums over l on a grid of angles. Two tables are written:
 *   procwl_*  theta w Re f_l Im f_l Re g_l Im g_l, one line per l (in order of l)
 *   procw_*   theta w Re f   Im f   Re g   Im g,   summed over l
 */
#include "mst.h"
#include "mst_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SRO 2  /* order of the series reduction */
#define PAD 3  /* highest l spoiled by the series reduction, left out of the sums */

static const double pi=3.141592653589793;

typedef struct {
  int lmin, lmax, toggle, size;
  cdouble *f, *g;          /* coefficients at the current frequency */
  cdouble *Ylm, *Ylm2;     /* -2Ylm at theta and at pi - theta */
} modes;

/* Midpoint of sYlm(th, ph) in double precision. */
static cdouble sYlm_d(int s, int l, int m, char* th, char* ph, int prec) {
  acb_t val;
  acb_init(val);
  acb_sYlm(val, s, l, m, th, ph, prec);
  cdouble ret;
  ret.real=arf_get_d(arb_midref(acb_realref(val)), ARF_RND_NEAR);
  ret.imag=arf_get_d(arb_midref(acb_imagref(val)), ARF_RND_NEAR);
  acb_clear(val);
  return ret;
}

/* Sum over modes at one angle and frequency, and write both tables. */
static void sum_modes(modes* M, double th, double w, FILE* out, FILE* out2) {
  double srf=pow(1.0/(1.0-cos(th)), SRO);
  cdouble flmsum={0, 0}, glmsum={0, 0};
  series_redux_oa_mult(M->f, SRO, M->size, M->lmin);
  for (int l=M->lmin; l<=M->lmax-PAD; l++) {
    int mmin=(M->toggle==1) ? 2 : -l;
    int mmax=(M->toggle==1) ? 2 : l;
    for (int m=mmin; m<=mmax; m++) {
      int index=accessor(l, m, M->lmin, M->toggle);
      cdouble f=mul(M->f[index], M->Ylm[index]);
      mut_mul_d(&f, srf);
      mut_add(&flmsum, f);
      cdouble g=mul(M->g[index], M->Ylm2[index]);
      mut_add(&glmsum, g);
      fprintf(out, "%f %f %.17lf %.17lf %.17lf %.17lf\n", th, w, f.real, f.imag, g.real, g.imag);
    }
  }
  fprintf(out2, "%f %f %.17lf %.17lf %.17lf %.17lf\n", th, w, flmsum.real, flmsum.imag,
          glmsum.real, glmsum.imag);
}

int main(int argc, char* argv[]) {
  if (argc<6) {
    fprintf(stderr, "Usage: %s cMST_fg-file ntheta theta0 theta1 phi [outdir]\n"
                    "  angles in degrees, ntheta+1 values from theta0 to theta1\n", argv[0]);
    return 1;
  }
  int nth=atoi(argv[2]);
  double ths=atof(argv[3])*(pi/180.0);
  double the=atof(argv[4])*(pi/180.0);
  double ph=atof(argv[5])*(pi/180.0);
  double dth=(the-ths)/nth;
  const char* outdir=(argc>6) ? argv[6] : ".";
  const char* base=strrchr(argv[1], '/');
  base=(base==NULL) ? argv[1] : base+1;

  FILE* in=fopen(argv[1], "r");
  if (in==NULL) {
    fprintf(stderr, "Cannot read %s\n", argv[1]);
    return 1;
  }
  char* line=NULL;
  size_t szl=0;
  modes M;
  int Nw, tbits;
  double wst, dw, ad;
  if (getline(&line, &szl, in)<0 || getline(&line, &szl, in)<0 ||
      sscanf(line, "%d %d %lf %lf %d %lf %d %d", &M.lmin, &M.lmax, &wst, &dw, &Nw, &ad, &tbits,
             &M.toggle)!=8) {
    fprintf(stderr, "%s is not a table written by mst_scan\n", argv[1]);
    return 1;
  }
  if (M.toggle!=1) {
    fprintf(stderr, "Only on-axis tables are supported: the series reduction assumes m = 2\n");
    return 1;
  }

  char outname[1024], outname2[1024];
  snprintf(outname, sizeof(outname), "%s/procwl_ths_%f_thf_%f_in_%d_ph_%f_%s", outdir, ths, the, nth, ph, base);
  snprintf(outname2, sizeof(outname2), "%s/procw_ths_%f_thf_%f_in_%d_ph_%f_%s", outdir, ths, the, nth, ph, base);
  FILE* out=fopen(outname, "w");
  FILE* out2=fopen(outname2, "w");
  if (out==NULL || out2==NULL) {
    fprintf(stderr, "Cannot write to %s\n", outdir);
    return 1;
  }

  M.size=accessor(M.lmax, M.lmax, M.lmin, M.toggle)+1;
  M.f=calloc(M.size, sizeof(cdouble));
  M.g=calloc(M.size, sizeof(cdouble));
  M.Ylm=calloc(M.size, sizeof(cdouble));
  M.Ylm2=calloc(M.size, sizeof(cdouble));

  for (int i=0; i<=nth; i++) {
    double th=ths+i*dth;
    char thc[100], phc[100], pmthc[100];
    snprintf(thc, sizeof(thc), "%lf", th);
    snprintf(pmthc, sizeof(pmthc), "%lf", pi-th);
    snprintf(phc, sizeof(phc), "%lf", ph);
    for (int l=M.lmin; l<=M.lmax; l++) {
      int index=accessor(l, 2, M.lmin, M.toggle);
      M.Ylm[index]=sYlm_d(-2, l, 2, thc, phc, tbits);
      M.Ylm2[index]=sYlm_d(-2, l, 2, pmthc, phc, tbits);
    }

    // Read the table again for each angle, skipping its two header lines
    rewind(in);
    if (getline(&line, &szl, in)<0 || getline(&line, &szl, in)<0) return 1;
    double wprev=-1.0;
    while (getline(&line, &szl, in)>0) {
      int s, l, m;
      double w, a;
      cdouble f, g;
      if (sscanf(line, "%d %d %d %lf %lf %lf %lf %lf %lf", &s, &l, &m, &w, &a, &f.real, &f.imag,
                 &g.real, &g.imag)!=9) continue;
      if (wprev!=-1.0 && w!=wprev) {
        sum_modes(&M, th, wprev, out, out2);
      }
      wprev=w;
      int index=accessor(l, m, M.lmin, M.toggle);
      M.f[index]=f;
      M.g[index]=g;
      if (m%2) {
        mut_neg(M.g+index);
      }
    }
    sum_modes(&M, th, wprev, out, out2);
  }
  free(M.f);
  free(M.g);
  free(M.Ylm);
  free(M.Ylm2);
  free(line);
  fclose(in);
  fclose(out);
  fclose(out2);
  flint_cleanup();
  return 0;
}

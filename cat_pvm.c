/* ______________________________________________________________________
 *
 * Christian Gaser, Robert Dahnke
 * Structural Brain Mapping Group (https://neuro-jena.github.io)
 * Departments of Neurology and Psychiatry
 * Jena University Hospital
 * ______________________________________________________________________
 * $Id$
 *
 *  [G,lab,map] = cat_pvm('est',Y,B,msk,G,lab,opt)
 *  [P,count]   = cat_pvm('seg',Y,B,msk,G,lab,opt)
 *
 * see cat_pvm.m
 *
 * Partial volume model (PVM) of tissue classes with spatial priors.
 *
 * Labels: one pure label per class (Gaussian mixture of the class, prior
 * B_a) and mixed labels of two classes a/b with the fraction d of b
 * uniform in [lo,hi], the moment-matched class Gaussians (mean
 * (1-d)mu_a + d mu_b, variance (1-d)^2 s_a^2 + d^2 s_b^2; midpoint rule
 * with nint steps), and the prior sqrt(B_a B_b).  Each label prior is
 * scaled by its weight lw.  The fraction of a mixed label is
 * (y-mu_a)/(mu_b-mu_a) limited to [lo,hi].
 *
 * pvm_estimate: EM re-estimation of the Gaussians only from the
 *   responsibilities of the pure labels (i.e. without partial volume
 *   voxels) with a variance floor, and the maximum a posteriori labels
 *   without MRF.
 * pvm_segment: posterior, mean-field MRF (red-black as spm_mrf; label
 *   energy = tissue composition of the label x weighted 6-neighbour sum of
 *   the tissue fractions), and the posterior weighted tissue fractions
 *   (uint8 with sum 255; voxels without data get the priors).
 *
 * Voxel loops run over slices in threads (pthreads/Win32); the sums of the
 * re-estimation are reduced in thread order, i.e. the result does not
 * depend on the timing.
 *
 * The model functions (pvm_*) do not use the MEX API and can be moved to a
 * separate library (e.g. for a full C segmentation).
 *
 * Compile: mex -O cat_pvm.c
 */

#include "mex.h"
#include "cat_glibc_compat.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  int     dims[3];      /* volume size */
  int     Kb;           /* number of tissue classes */
  const float *Y;       /* image (dims) */
  const float *B;       /* tissue priors (dims x Kb, class-major as MATLAB) */
  const unsigned char *msk; /* 1 - voxel without data (or NULL) */
  int     nG;           /* number of Gaussians */
  int    *gk;           /* class of each Gaussian (0-based) */
  double *mg;           /* Gaussian weights (sum 1 within a class) */
  double *mn, *vr;      /* means and variances */
  double *vf;           /* variance floor of the re-estimation (relative to the start) */
  int    *gp;           /* 1 - pure Gaussian of the class: end point of the mixed labels (or NULL) */
  int     nl;           /* number of labels (pure labels and mixed labels) */
  int    *la, *lb;      /* classes of a label (0-based); lb < 0 - pure label */
  double *lo, *hi;      /* range of the fraction of class lb in a mixed label */
  double *lw;           /* prior weights of the labels (1 - no weighting) */
  int     nint;         /* integration steps of the mixing fraction */
  int     nthreads;     /* number of threads (<1 - default) */
} pvm_model;

/* end points of the mixed labels: moment-matched Gaussian of each class
 * or its pure Gaussian (gp) */
static void pvm_moments(const pvm_model *M, double *cm, double *cs);

/* EM re-estimation of the Gaussians from the pure labels (niter
 * iterations) and the maximum a posteriori label map without MRF
 * (map: 1..nl, 0 - no data; optional NULL); returns 0 on success */
static int pvm_estimate(pvm_model *M, int niter, unsigned char *map);

/* posterior with mean-field MRF (weight mrfw, nit red-black iterations,
 * voxel size vx) and tissue fractions P (uint8 dims x Kb, sum 255);
 * count: number of voxels of each label (maximum posterior, optional
 * NULL); returns 0 on success */
static int pvm_segment(const pvm_model *M, double mrfw, int nit, const double *vx,
  unsigned char *P, double *count);

#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#include <process.h>
#else
#include <pthread.h>
#endif

#define PVM_NTHREADS 8
#define PVM_EPS      1e-8
#define PVM_LOG2PI   1.8378770664093453

/* ---------------------------------------------------------------------
 * threads over slices
 * --------------------------------------------------------------------- */
typedef void (*pvm_slicefun)(void *arg, int z, int tid);
typedef struct { pvm_slicefun f; void *arg; int tid, nthreads, nz; } pvm_worker;

#if defined(_WIN32) || defined(_WIN64)
static unsigned __stdcall pvm_work(void *p)
#else
static void *pvm_work(void *p)
#endif
{
  pvm_worker *W = (pvm_worker*)p;
  int z;
  for (z = W->tid; z < W->nz; z += W->nthreads) W->f(W->arg, z, W->tid);
  return 0;
}

static void pvm_parfor(int nz, int nthreads, pvm_slicefun f, void *arg)
{
  pvm_worker *W;
  int t, *started;
#if defined(_WIN32) || defined(_WIN64)
  HANDLE *th;
#else
  pthread_t *th;
#endif

  W       = (pvm_worker*)calloc(nthreads, sizeof(pvm_worker));
  started = (int*)calloc(nthreads, sizeof(int));
#if defined(_WIN32) || defined(_WIN64)
  th = (HANDLE*)calloc(nthreads, sizeof(HANDLE));
#else
  th = (pthread_t*)calloc(nthreads, sizeof(pthread_t));
#endif
  if (!W || !started || !th) {
    /* serial fallback */
    int z;
    for (z = 0; z < nz; z++) f(arg, z, z % nthreads);
    free(W); free(started); free(th);
    return;
  }
  for (t = 0; t < nthreads; t++) {
    W[t].f = f; W[t].arg = arg; W[t].tid = t; W[t].nthreads = nthreads; W[t].nz = nz;
#if defined(_WIN32) || defined(_WIN64)
    th[t] = (HANDLE)_beginthreadex(NULL, 0, &pvm_work, &W[t], 0, NULL);
    started[t] = (th[t] != 0);
#else
    started[t] = (pthread_create(&th[t], NULL, pvm_work, &W[t]) == 0);
#endif
  }
  for (t = 0; t < nthreads; t++) {
    if (started[t]) {
#if defined(_WIN32) || defined(_WIN64)
      WaitForSingleObject(th[t], INFINITE);
      CloseHandle(th[t]);
#else
      pthread_join(th[t], NULL);
#endif
    } else {
      pvm_work(&W[t]);   /* thread could not be started: run its slices here */
    }
  }
  free(W); free(started); free(th);
}

static int pvm_nthreads(const pvm_model *M)
{
  int n = (M->nthreads > 0) ? M->nthreads : PVM_NTHREADS;
  if (n > M->dims[2]) n = M->dims[2];
  return (n < 1) ? 1 : n;
}

/* ---------------------------------------------------------------------
 * model tables
 * --------------------------------------------------------------------- */
typedef struct {
  double *lmg, *lnv, *iv2;      /* per Gaussian: log weight, -0.5 log(2 pi var), 1/(2 var) */
  double *mmu, *mln, *mi2;      /* per mixed label and step (l*nint+i): mean, -0.5 log(2 pi var), 1/(2 var) */
  double *cm, *cs, *llw;        /* class moments, log label weights */
  double lnint;                 /* log(nint) */
} pvm_tab;

static void pvm_tab_free(pvm_tab *T)
{
  free(T->lmg); free(T->lnv); free(T->iv2); free(T->mmu); free(T->mln); free(T->mi2);
  free(T->cm); free(T->cs); free(T->llw);
  memset(T, 0, sizeof(pvm_tab));
}

static int pvm_tab_init(const pvm_model *M, pvm_tab *T)
{
  int j, l, i, nl = M->nl, ni = M->nint;
  memset(T, 0, sizeof(pvm_tab));
  T->lmg = (double*)malloc(M->nG*sizeof(double));
  T->lnv = (double*)malloc(M->nG*sizeof(double));
  T->iv2 = (double*)malloc(M->nG*sizeof(double));
  T->mmu = (double*)calloc(nl*ni, sizeof(double));
  T->mln = (double*)calloc(nl*ni, sizeof(double));
  T->mi2 = (double*)calloc(nl*ni, sizeof(double));
  T->cm  = (double*)malloc(M->Kb*sizeof(double));
  T->cs  = (double*)malloc(M->Kb*sizeof(double));
  T->llw = (double*)malloc(nl*sizeof(double));
  if (!T->lmg || !T->lnv || !T->iv2 || !T->mmu || !T->mln || !T->mi2 || !T->cm || !T->cs || !T->llw) {
    pvm_tab_free(T); return -1;
  }
  for (j = 0; j < M->nG; j++) {
    T->lmg[j] = log(M->mg[j]);
    T->lnv[j] = -0.5*(PVM_LOG2PI + log(M->vr[j]));
    T->iv2[j] = 0.5/M->vr[j];
  }
  pvm_moments(M, T->cm, T->cs);
  for (l = 0; l < nl; l++) {
    T->llw[l] = log(M->lw ? M->lw[l] : 1.0);
    if (M->lb[l] >= 0) {
      double ma = T->cm[M->la[l]], mb = T->cm[M->lb[l]];
      double sa = T->cs[M->la[l]], sb = T->cs[M->lb[l]];
      for (i = 0; i < ni; i++) {
        double d = M->lo[l] + (M->hi[l] - M->lo[l]) * (i + 0.5) / ni;
        double v = (1-d)*(1-d)*sa*sa + d*d*sb*sb;
        T->mmu[l*ni+i] = (1-d)*ma + d*mb;
        T->mln[l*ni+i] = -0.5*(PVM_LOG2PI + log(v));
        T->mi2[l*ni+i] = 0.5/v;
      }
    }
  }
  T->lnint = log((double)ni);
  return 0;
}

static void pvm_moments(const pvm_model *M, double *cm, double *cs)
{
  int k, j;
  for (k = 0; k < M->Kb; k++) {
    double sw = 0, m = 0, s2 = 0;
    for (j = 0; j < M->nG; j++) if (M->gk[j] == k) sw += M->mg[j];
    for (j = 0; j < M->nG; j++) if (M->gk[j] == k) {
      double w = M->mg[j]/sw;
      m  += w*M->mn[j];
      s2 += w*(M->vr[j] + M->mn[j]*M->mn[j]);
    }
    s2 -= m*m;
    if (M->gp) for (j = 0; j < M->nG; j++) if (M->gk[j] == k && M->gp[j]) { m = M->mn[j]; s2 = M->vr[j]; }
    cm[k] = m;
    cs[k] = sqrt(s2 > 2.220446049250313e-16 ? s2 : 2.220446049250313e-16);
  }
}

/* log likelihood + log prior of all labels (q), fractions of the mixed
 * labels (dl), and the log terms of the Gaussians (lj, optional) */
static void pvm_voxel(const pvm_model *M, const pvm_tab *T, size_t v, size_t nv, double y,
  double *q, double *dl, double *lj)
{
  int l, j, i, ni = M->nint;
  for (l = 0; l < M->nl; l++) {
    int a = M->la[l], b = M->lb[l];
    double ba = (double)M->B[(size_t)a*nv + v], lp;
    if (b < 0) {
      double mx = -HUGE_VAL, s = 0;
      for (j = 0; j < M->nG; j++) if (M->gk[j] == a) {
        double t = T->lmg[j] + T->lnv[j] - (y - M->mn[j])*(y - M->mn[j])*T->iv2[j];
        if (lj) lj[j] = t;
        if (t > mx) mx = t;
      }
      for (j = 0; j < M->nG; j++) if (M->gk[j] == a) {
        double t = lj ? lj[j] : T->lmg[j] + T->lnv[j] - (y - M->mn[j])*(y - M->mn[j])*T->iv2[j];
        s += exp(t - mx);
      }
      q[l]  = mx + log(s);
      dl[l] = 0;
      lp    = log(ba + PVM_EPS);
    } else {
      double bb = (double)M->B[(size_t)b*nv + v], mx = -HUGE_VAL, s = 0, den, d;
      const double *mu = T->mmu + l*ni, *ln = T->mln + l*ni, *i2 = T->mi2 + l*ni;
      for (i = 0; i < ni; i++) {
        double t = ln[i] - (y - mu[i])*(y - mu[i])*i2[i];
        if (t > mx) { s = s*exp(mx - t) + 1.0; mx = t; }
        else          s += exp(t - mx);
      }
      q[l] = mx + log(s) - T->lnint;
      den  = T->cm[b] - T->cm[a];
      d    = (den != 0) ? (y - T->cm[a])/den : M->lo[l];
      dl[l] = (d < M->lo[l]) ? M->lo[l] : ((d > M->hi[l]) ? M->hi[l] : d);
      lp   = log(sqrt(ba*bb) + PVM_EPS);
    }
    q[l] += lp + T->llw[l];
  }
}

/* softmax in place, returns the index of the maximum */
static int pvm_softmax(double *q, int n)
{
  int l, im = 0;
  double mx = q[0], s = 0;
  for (l = 1; l < n; l++) if (q[l] > mx) { mx = q[l]; im = l; }
  for (l = 0; l < n; l++) { q[l] = exp(q[l] - mx); s += q[l]; }
  for (l = 0; l < n; l++) q[l] /= s;
  return im;
}

static int pvm_valid(const pvm_model *M, size_t v)
{
  return (!M->msk || !M->msk[v]) && isfinite(M->Y[v]);
}

/* ---------------------------------------------------------------------
 * estimation
 * --------------------------------------------------------------------- */
typedef struct {
  const pvm_model *M; const pvm_tab *T;
  double *acc;          /* per thread: nG x 3 (S0, S1, S2) */
  int nacc;
  unsigned char *map;   /* output: MAP labels */
} pvm_estarg;

static void pvm_est_slice(void *p, int z, int tid)
{
  pvm_estarg *A = (pvm_estarg*)p;
  const pvm_model *M = A->M;
  size_t nv = (size_t)M->dims[0]*M->dims[1]*M->dims[2], v, v0 = (size_t)z*M->dims[0]*M->dims[1], v1;
  int l, j, nl = M->nl, nG = M->nG;
  double *q  = (double*)malloc(nl*sizeof(double));
  double *dl = (double*)malloc(nl*sizeof(double));
  double *lj = (double*)malloc(nG*sizeof(double));
  double *acc = A->acc ? A->acc + (size_t)tid*A->nacc : NULL;

  v1 = v0 + (size_t)M->dims[0]*M->dims[1];
  for (v = v0; v < v1; v++) {
    double y;
    if (!pvm_valid(M, v)) { if (A->map) A->map[v] = 0; continue; }
    y = (double)M->Y[v];
    pvm_voxel(M, A->T, v, nv, y, q, dl, lj);
    if (A->map) {
      int im = 0;
      for (l = 1; l < nl; l++) if (q[l] > q[im]) im = l;
      A->map[v] = (unsigned char)(im + 1);
    }
    if (!acc) continue;
    pvm_softmax(q, nl);
    for (l = 0; l < nl; l++) {
      if (M->lb[l] >= 0) continue;
      /* responsibilities of the Gaussians of the pure label */
      {
        double mx = -HUGE_VAL, s = 0;
        for (j = 0; j < nG; j++) if (M->gk[j] == M->la[l] && lj[j] > mx) mx = lj[j];
        for (j = 0; j < nG; j++) if (M->gk[j] == M->la[l]) s += exp(lj[j] - mx);
        for (j = 0; j < nG; j++) if (M->gk[j] == M->la[l]) {
          double r = q[l] * exp(lj[j] - mx) / s;
          acc[3*j]   += r;
          acc[3*j+1] += r*y;
          acc[3*j+2] += r*y*y;
        }
      }
    }
  }
  free(q); free(dl); free(lj);
}

static int pvm_estimate(pvm_model *M, int niter, unsigned char *map)
{
  int it, j, k, t, nG = M->nG, nth = pvm_nthreads(M), nacc = 3*M->nG;
  double *vr0, *acc, *sum;
  pvm_tab T;
  pvm_estarg A;

  vr0 = (double*)malloc(nG*sizeof(double));
  acc = (double*)malloc((size_t)nth*nacc*sizeof(double));
  sum = (double*)malloc(nacc*sizeof(double));
  if (!vr0 || !acc || !sum) { free(vr0); free(acc); free(sum); return -1; }
  memcpy(vr0, M->vr, nG*sizeof(double));
  memset(&A, 0, sizeof(A));

  for (it = 0; it < niter; it++) {
    if (pvm_tab_init(M, &T)) { free(vr0); free(acc); free(sum); return -1; }
    memset(acc, 0, (size_t)nth*nacc*sizeof(double));
    A.M = M; A.T = &T; A.acc = acc; A.nacc = nacc; A.map = NULL;
    pvm_parfor(M->dims[2], nth, pvm_est_slice, &A);
    pvm_tab_free(&T);

    memset(sum, 0, nacc*sizeof(double));
    for (t = 0; t < nth; t++) for (j = 0; j < nacc; j++) sum[j] += acc[(size_t)t*nacc + j];

    /* Gaussians of each class */
    for (k = 0; k < M->Kb; k++) {
      double sN = 0;
      for (j = 0; j < nG; j++) if (M->gk[j] == k) {
        double N = sum[3*j];
        sN += N;
        if (N > 10) {
          double m = sum[3*j+1]/N, v = sum[3*j+2]/N - m*m, f = M->vf[j]*vr0[j];
          M->mn[j] = m;
          M->vr[j] = (v > f) ? v : f;
        }
      }
      if (sN > 0) for (j = 0; j < nG; j++) if (M->gk[j] == k) M->mg[j] = sum[3*j]/sN;
    }
  }

  if (map) {
    if (pvm_tab_init(M, &T)) { free(vr0); free(acc); free(sum); return -1; }
    A.M = M; A.T = &T; A.acc = NULL; A.nacc = 0; A.map = map;
    pvm_parfor(M->dims[2], nth, pvm_est_slice, &A);
    pvm_tab_free(&T);
  }
  free(vr0); free(acc); free(sum);
  return 0;
}

/* ---------------------------------------------------------------------
 * segmentation with MRF
 * --------------------------------------------------------------------- */
typedef struct {
  const pvm_model *M; const pvm_tab *T;
  float *LQ, *DL, *F;   /* per valid voxel: nl log posteriors, nl fractions; per voxel: Kb tissue fractions */
  int *ix;              /* index of the valid voxel (-1 - no data) */
  double mrfw, w[3];
  int parity, last;
  double *cnt;          /* per thread: nl counts */
} pvm_segarg;

static void pvm_compose(const pvm_model *M, const double *q, const float *dl, float *F)
{
  int l, k;
  double f[64];
  for (k = 0; k < M->Kb; k++) f[k] = 0;
  for (l = 0; l < M->nl; l++) {
    if (M->lb[l] < 0) f[M->la[l]] += q[l];
    else {
      f[M->la[l]] += q[l]*(1.0 - (double)dl[l]);
      f[M->lb[l]] += q[l]*(double)dl[l];
    }
  }
  for (k = 0; k < M->Kb; k++) F[k] = (float)f[k];
}

/* likelihood, prior, initial posterior */
static void pvm_seg_init(void *p, int z, int tid)
{
  pvm_segarg *A = (pvm_segarg*)p;
  const pvm_model *M = A->M;
  size_t nv = (size_t)M->dims[0]*M->dims[1]*M->dims[2], v, v0 = (size_t)z*M->dims[0]*M->dims[1], v1;
  int l, nl = M->nl, Kb = M->Kb;
  double *q  = (double*)malloc(nl*sizeof(double));
  double *dl = (double*)malloc(nl*sizeof(double));
  float  *df = (float*)malloc(nl*sizeof(float));

  v1 = v0 + (size_t)M->dims[0]*M->dims[1];
  for (v = v0; v < v1; v++) {
    size_t i;
    int im;
    if (A->ix[v] < 0) continue;
    i = (size_t)A->ix[v];
    pvm_voxel(M, A->T, v, nv, (double)M->Y[v], q, dl, NULL);
    for (l = 0; l < nl; l++) { A->LQ[i*nl + l] = (float)q[l]; A->DL[i*nl + l] = df[l] = (float)dl[l]; }
    for (l = 0; l < nl; l++) q[l] = (double)A->LQ[i*nl + l];
    im = pvm_softmax(q, nl);
    pvm_compose(M, q, df, A->F + v*Kb);
    if (A->last) A->cnt[(size_t)tid*nl + im] += 1;
  }
  free(q); free(dl); free(df);
}

/* one half step of the mean-field MRF */
static void pvm_seg_mrf(void *p, int z, int tid)
{
  pvm_segarg *A = (pvm_segarg*)p;
  const pvm_model *M = A->M;
  int x, y, k, l, nl = M->nl, Kb = M->Kb, nx = M->dims[0], ny = M->dims[1], nz = M->dims[2];
  size_t sxy = (size_t)nx*ny;
  double *q = (double*)malloc(nl*sizeof(double));
  double S[64];

  for (y = 0; y < ny; y++) {
    x = (A->parity + y + z) & 1;   /* voxels with (x+y+z) % 2 == parity */
    for (; x < nx; x += 2) {
      size_t v = (size_t)z*sxy + (size_t)y*nx + x, i;
      const float *dl;
      int im;
      if (A->ix[v] < 0) continue;
      i  = (size_t)A->ix[v];
      dl = A->DL + i*nl;
      for (k = 0; k < Kb; k++) S[k] = 0;
      if (x > 0)    for (k = 0; k < Kb; k++) S[k] += A->w[0]*A->F[(v-1)*Kb + k];
      if (x < nx-1) for (k = 0; k < Kb; k++) S[k] += A->w[0]*A->F[(v+1)*Kb + k];
      if (y > 0)    for (k = 0; k < Kb; k++) S[k] += A->w[1]*A->F[(v-nx)*Kb + k];
      if (y < ny-1) for (k = 0; k < Kb; k++) S[k] += A->w[1]*A->F[(v+nx)*Kb + k];
      if (z > 0)    for (k = 0; k < Kb; k++) S[k] += A->w[2]*A->F[(v-sxy)*Kb + k];
      if (z < nz-1) for (k = 0; k < Kb; k++) S[k] += A->w[2]*A->F[(v+sxy)*Kb + k];
      for (l = 0; l < nl; l++) {
        double E = (M->lb[l] < 0) ? S[M->la[l]] :
          (1.0 - (double)dl[l])*S[M->la[l]] + (double)dl[l]*S[M->lb[l]];
        q[l] = (double)A->LQ[i*nl + l] + A->mrfw*E;
      }
      im = pvm_softmax(q, nl);
      pvm_compose(M, q, dl, A->F + v*Kb);
      if (A->last) A->cnt[(size_t)tid*nl + im] += 1;
    }
  }
  free(q);
}

static int pvm_segment(const pvm_model *M, double mrfw, int nit, const double *vx,
  unsigned char *P, double *count)
{
  size_t nv = (size_t)M->dims[0]*M->dims[1]*M->dims[2], v, nin = 0;
  int k, l, t, it, nl = M->nl, Kb = M->Kb, nth = pvm_nthreads(M), domrf = (mrfw > 0 && nit > 0);
  pvm_tab T;
  pvm_segarg A;

  if (Kb > 64) return -1;
  memset(&A, 0, sizeof(A));
  A.ix = (int*)malloc(nv*sizeof(int));
  if (!A.ix) return -1;
  for (v = 0; v < nv; v++) A.ix[v] = pvm_valid(M, v) ? (int)(nin++) : -1;
  A.LQ  = (float*)malloc(nin*nl*sizeof(float));
  A.DL  = (float*)malloc(nin*nl*sizeof(float));
  A.F   = (float*)calloc(nv*Kb, sizeof(float));
  A.cnt = (double*)calloc((size_t)nth*nl, sizeof(double));
  if (!A.LQ || !A.DL || !A.F || !A.cnt || pvm_tab_init(M, &T)) {
    free(A.ix); free(A.LQ); free(A.DL); free(A.F); free(A.cnt); return -1;
  }
  A.M = M; A.T = &T; A.mrfw = mrfw;
  for (k = 0; k < 3; k++) A.w[k] = 1.0/(vx[k]*vx[k]);

  A.last = !domrf;
  pvm_parfor(M->dims[2], nth, pvm_seg_init, &A);
  if (domrf) {
    for (it = 0; it < nit; it++) {
      A.last = (it == nit-1);
      /* first the voxels with an even sum of the 1-based subscripts (as spm_mrf) */
      A.parity = 1; pvm_parfor(M->dims[2], nth, pvm_seg_mrf, &A);
      A.parity = 0; pvm_parfor(M->dims[2], nth, pvm_seg_mrf, &A);
    }
  }
  pvm_tab_free(&T);

  /* tissue fractions (uint8, sum 255) */
  for (v = 0; v < nv; v++) {
    if (A.ix[v] < 0) {
      /* no data: normalised priors */
      double s = 0, b;
      for (k = 0; k < Kb; k++) s += (double)M->B[(size_t)k*nv + v];
      for (k = 0; k < Kb; k++) {
        b = 255.0*(double)M->B[(size_t)k*nv + v]/(s + 2.220446049250313e-16);
        b = floor(b + 0.5);
        P[(size_t)k*nv + v] = (unsigned char)(b > 255 ? 255 : (b < 0 ? 0 : b));
      }
    } else {
      double f[64], r[64];
      int o[64], n = 255, i, j;
      for (k = 0; k < Kb; k++) {
        f[k] = floor(255.0*(double)A.F[v*Kb + k]);
        r[k] = 255.0*(double)A.F[v*Kb + k] - f[k];
        n   -= (int)f[k];
        o[k] = k;
      }
      /* remainder to the largest fractional parts (stable order) */
      for (i = 1; i < Kb; i++) {
        int oi = o[i];
        for (j = i; j > 0 && r[o[j-1]] < r[oi]; j--) o[j] = o[j-1];
        o[j] = oi;
      }
      for (i = 0; i < n && i < Kb-1; i++) f[o[i]] += 1;
      for (k = 0; k < Kb; k++) P[(size_t)k*nv + v] = (unsigned char)(f[k] > 255 ? 255 : (f[k] < 0 ? 0 : f[k]));
    }
  }
  if (count) {
    for (l = 0; l < nl; l++) count[l] = 0;
    for (t = 0; t < nth; t++) for (l = 0; l < nl; l++) count[l] += A.cnt[(size_t)t*nl + l];
  }
  free(A.ix); free(A.LQ); free(A.DL); free(A.F); free(A.cnt);
  return 0;
}

/* ---------------------------------------------------------------------
 * MEX gateway
 * --------------------------------------------------------------------- */
static double optval(const mxArray *opt, const char *name, double def)
{
  mxArray *f;
  if (!opt || !mxIsStruct(opt)) return def;
  f = mxGetField(opt, 0, name);
  if (!f || mxIsEmpty(f) || !mxIsNumeric(f)) return def;
  return mxGetScalar(f);
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  char mode[8];
  const mxArray *opt;
  const mwSize *dY, *dB;
  mwSize nd, ndB;
  pvm_model M;
  double *G, *L, vx[3] = {1, 1, 1};
  unsigned char *msk = NULL;
  int j, l, nG, nl, ncl, ret;
  size_t nv;

  if (nrhs < 6 || nrhs > 7)
    mexErrMsgTxt("[G,lab,map] = cat_pvm('est',Y,B,msk,G,lab,opt) or [P,count] = cat_pvm('seg',Y,B,msk,G,lab,opt)");
  if (!mxIsChar(prhs[0]) || mxGetString(prhs[0], mode, sizeof(mode)))
    mexErrMsgTxt("cat_pvm: first argument must be 'est' or 'seg'.");
  if (!mxIsSingle(prhs[1]) || !mxIsSingle(prhs[2]) || mxIsComplex(prhs[1]) || mxIsComplex(prhs[2]))
    mexErrMsgTxt("cat_pvm: Y and B must be real single.");
  if (!mxIsDouble(prhs[4]) || !mxIsDouble(prhs[5]))
    mexErrMsgTxt("cat_pvm: G and lab must be double.");
  opt = (nrhs > 6) ? prhs[6] : NULL;

  memset(&M, 0, sizeof(M));
  nd  = mxGetNumberOfDimensions(prhs[1]); dY = mxGetDimensions(prhs[1]);
  ndB = mxGetNumberOfDimensions(prhs[2]); dB = mxGetDimensions(prhs[2]);
  for (j = 0; j < 3; j++) {
    M.dims[j] = (j < (int)nd) ? (int)dY[j] : 1;
    if (((j < (int)ndB) ? (int)dB[j] : 1) != M.dims[j]) mexErrMsgTxt("cat_pvm: B must have the size of Y in the first 3 dimensions.");
  }
  if (nd > 3) mexErrMsgTxt("cat_pvm: Y must be 3D.");
  nv   = (size_t)M.dims[0]*M.dims[1]*M.dims[2];
  M.Kb = (ndB > 3) ? (int)dB[3] : 1;
  M.Y  = (const float*)mxGetData(prhs[1]);
  M.B  = (const float*)mxGetData(prhs[2]);
  if (!mxIsEmpty(prhs[3])) {
    size_t v;
    if (mxGetNumberOfElements(prhs[3]) != nv) mexErrMsgTxt("cat_pvm: msk must have the size of Y.");
    msk = (unsigned char*)mxMalloc(nv);
    if (mxIsLogical(prhs[3]) || mxIsUint8(prhs[3]) || mxIsInt8(prhs[3])) {
      const unsigned char *m = (const unsigned char*)mxGetData(prhs[3]);
      for (v = 0; v < nv; v++) msk[v] = (m[v] != 0);
    } else if (mxIsDouble(prhs[3])) {
      const double *m = mxGetPr(prhs[3]);
      for (v = 0; v < nv; v++) msk[v] = (m[v] != 0);
    } else if (mxIsSingle(prhs[3])) {
      const float *m = (const float*)mxGetData(prhs[3]);
      for (v = 0; v < nv; v++) msk[v] = (m[v] != 0);
    } else mexErrMsgTxt("cat_pvm: msk must be logical, uint8, single, or double.");
  }
  M.msk = msk;

  /* Gaussians G = [class weight mean variance floor] (nG x 5) */
  if (mxGetN(prhs[4]) != 5 && mxGetN(prhs[4]) != 6) mexErrMsgTxt("cat_pvm: G must be nG x 5 or 6 [class weight mean variance floor (pure)].");
  nG = (int)mxGetM(prhs[4]); G = mxGetPr(prhs[4]);
  M.nG = nG;
  M.gk = (int*)mxMalloc(nG*sizeof(int));
  M.mg = (double*)mxMalloc(nG*sizeof(double)); M.mn = (double*)mxMalloc(nG*sizeof(double));
  M.vr = (double*)mxMalloc(nG*sizeof(double)); M.vf = (double*)mxMalloc(nG*sizeof(double));
  M.gp = (int*)mxCalloc(nG, sizeof(int));
  for (j = 0; j < nG; j++) {
    M.gk[j] = (int)G[j] - 1; M.mg[j] = G[nG+j]; M.mn[j] = G[2*nG+j]; M.vr[j] = G[3*nG+j]; M.vf[j] = G[4*nG+j];
    if (mxGetN(prhs[4]) == 6) M.gp[j] = (G[5*nG+j] != 0);
    if (M.gk[j] < 0 || M.gk[j] >= M.Kb || M.vr[j] <= 0) mexErrMsgTxt("cat_pvm: invalid class or variance in G.");
  }
  /* labels lab = [class_a class_b lo hi (weight)] (nl x 4/5, class_b 0 - pure) */
  ncl = (int)mxGetN(prhs[5]);
  if (ncl != 4 && ncl != 5) mexErrMsgTxt("cat_pvm: lab must be nl x 4 or nl x 5 [class_a class_b lo hi weight].");
  nl = (int)mxGetM(prhs[5]); L = mxGetPr(prhs[5]);
  M.nl = nl;
  M.la = (int*)mxMalloc(nl*sizeof(int)); M.lb = (int*)mxMalloc(nl*sizeof(int));
  M.lo = (double*)mxMalloc(nl*sizeof(double)); M.hi = (double*)mxMalloc(nl*sizeof(double));
  M.lw = (double*)mxMalloc(nl*sizeof(double));
  for (l = 0; l < nl; l++) {
    M.la[l] = (int)L[l] - 1; M.lb[l] = (int)L[nl+l] - 1; M.lo[l] = L[2*nl+l]; M.hi[l] = L[3*nl+l];
    M.lw[l] = (ncl == 5) ? L[4*nl+l] : 1.0;
    if (M.la[l] < 0 || M.la[l] >= M.Kb || M.lb[l] >= M.Kb || M.lw[l] <= 0) mexErrMsgTxt("cat_pvm: invalid label in lab.");
  }
  M.nint     = (int)optval(opt, "nint", 7);
  M.nthreads = (int)optval(opt, "nthreads", 0);
  if (M.nint < 1) M.nint = 1;

  if (strcmp(mode, "est") == 0) {
    unsigned char *map = NULL;
    double *Go, *Lo;
    if (nlhs > 2) {
      mwSize d3[3];
      for (j = 0; j < 3; j++) d3[j] = (mwSize)M.dims[j];
      plhs[2] = mxCreateNumericArray(3, d3, mxUINT8_CLASS, mxREAL);
      map = (unsigned char*)mxGetData(plhs[2]);
    }
    ret = pvm_estimate(&M, (int)optval(opt, "est", 3), map);
    if (ret) mexErrMsgTxt("cat_pvm: out of memory.");
    plhs[0] = mxCreateDoubleMatrix(nG, (mwSize)mxGetN(prhs[4]), mxREAL); Go = mxGetPr(plhs[0]);
    for (j = 0; j < nG; j++) {
      Go[j] = M.gk[j] + 1; Go[nG+j] = M.mg[j]; Go[2*nG+j] = M.mn[j]; Go[3*nG+j] = M.vr[j]; Go[4*nG+j] = M.vf[j];
      if (mxGetN(prhs[4]) == 6) Go[5*nG+j] = M.gp[j];
    }
    if (nlhs > 1) {
      plhs[1] = mxCreateDoubleMatrix(nl, 5, mxREAL); Lo = mxGetPr(plhs[1]);
      for (l = 0; l < nl; l++) {
        Lo[l] = M.la[l] + 1; Lo[nl+l] = M.lb[l] + 1; Lo[2*nl+l] = M.lo[l]; Lo[3*nl+l] = M.hi[l]; Lo[4*nl+l] = M.lw[l];
      }
    }
  } else if (strcmp(mode, "seg") == 0) {
    mwSize d4[4];
    double *count = NULL;
    const mxArray *f = opt ? mxGetField(opt, 0, "vx") : NULL;
    if (f && mxIsDouble(f) && mxGetNumberOfElements(f) >= 3) for (j = 0; j < 3; j++) vx[j] = mxGetPr(f)[j];
    for (j = 0; j < 3; j++) d4[j] = (mwSize)M.dims[j];
    d4[3] = (mwSize)M.Kb;
    plhs[0] = mxCreateNumericArray(4, d4, mxUINT8_CLASS, mxREAL);
    if (nlhs > 1) { plhs[1] = mxCreateDoubleMatrix(1, nl, mxREAL); count = mxGetPr(plhs[1]); }
    ret = pvm_segment(&M, optval(opt, "mrf", 0), (int)optval(opt, "nit", 10), vx,
      (unsigned char*)mxGetData(plhs[0]), count);
    if (ret) mexErrMsgTxt("cat_pvm: out of memory or too many classes.");
  } else {
    mexErrMsgTxt("cat_pvm: mode must be 'est' or 'seg'.");
  }

  if (msk) mxFree(msk);
  mxFree(M.gk); mxFree(M.gp); mxFree(M.mg); mxFree(M.mn); mxFree(M.vr); mxFree(M.vf);
  mxFree(M.la); mxFree(M.lb); mxFree(M.lo); mxFree(M.hi); mxFree(M.lw);
}

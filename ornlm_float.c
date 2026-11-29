/* ______________________________________________________________________
 *
 * Christian Gaser, Robert Dahnke
 * Structural Brain Mapping Group (https://neuro-jena.github.io)
 * Departments of Neurology and Psychiatry
 * Jena University Hospital
 * ______________________________________________________________________
 * $Id$
 *
 *
 * This code is a modified version of ornlm.c
 * from Pierrick Coupe and Jose V. Manon
 *
 * Original authors :
 * Pierrick Coupe - pierrick.coupe@gmail.com
 * Jose V. Manjon - jmanjon@fis.upv.es
 * Brain Imaging Center, Montreal Neurological Institute.
 * Mc Gill University
 *
 * Copyright (C) 2008 Pierrick Coupe and Jose V. Manjon
 *
 *
 *                          Details on ONLM filter
 ***************************************************************************
 *  The ONLM filter is described in:                                       *
 *                                                                         *
 *  P. Coupe, P. Yger, S. Prima, P. Hellier, C. Kervrann, C. Barillot.     *
 *  An Optimized Blockwise Non Local Means Denoising Filter for 3D Magnetic*
 *  Resonance Images. IEEE Transactions on Medical Imaging, 27(4):425-441, *
 *  April 2008                                                             *
 ***************************************************************************
 *
 *
 *                      Details on Rician adaptation
 ***************************************************************************
 *  The adaptation to Rician noise is described in:                        *
 *                                                                         *
 *  N. Wiest-Daessle, S. Prima, P. Coupe, S.P. Morrissey, C. Barillot.     *
 *  Rician noise removal by non-local means filtering for low              *
 *  signal-to-noise ratio MRI: Applications to DT-MRI. In 11th             *
 *  International Conference on Medical Image Computing and                *
 *  Computer-Assisted Intervention, MICCAI'2008,                           *
 *  Pages 171-179, New York, USA, September 2008                           *
 ***************************************************************************
 *
 * Changes to the original:
 *  - weights relative to the best patch, w = exp(-(d - dmin)/h^2), with
 *    double accumulation (no float underflow at small h; the common factor
 *    cancels)
 *  - Rician estimate A^2 = min(m2 - 2 sigma^2, m1^2 - sigma^2) with the
 *    weighted mean m1 and mean of squares m2, floor 0.01*m2 (no RMS bias
 *    where different intensities are averaged, no new zeros); sigma is an
 *    optional scalar or map, otherwise sigma = h
 *  - blocks without similar patch keep the (signed) input
 *  - threads over block slices: slices of one phase (r % (f+1)) never write
 *    the same voxel, so the result does not depend on the number of threads
 *  - fast path for patches inside the volume; the estimate is accumulated in
 *    the output and divided by the block count of the voxel
 *
 * Classic mode (classic = 1, RD20261129): the estimator of the version before
 * 08a4dda0 for the results of the former callers (e.g. cat_vol_pbtsimpleCS4,
 * cat_surf_createCS4): absolute float weights w = exp(-d/h^2) (underflow to
 * 0, i.e. almost no filtering at small h), Rician estimate
 * sqrt(max(0, m2 - 2 sigma^2)) for all blocks (low intensities and NaN become
 * 0, the sign is lost), variance without the neighbours of the first slice.
 * The double accumulation and the threads remain (differences ~1e-6).
 *
 * NaN (nanrep = 1): voxels that are NaN in the input get the value nanval in
 * the output (e.g. 0 as the classic mode, or NaN in the classic mode).
 */

#include "cat_glibc_compat.h"
#include <math.h>
#include <stdlib.h>

#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#include <process.h>
#else
#include <pthread.h>
#endif

#define ORNLM_NTHREADS 8

typedef struct {
  const float *ima, *means, *variances, *sig;
  float *fima;
  const int *dims, *off;
  int v, f, nsig, Ndims, phase, nphase, tid, nthreads, classic;
  float h;
  double hh;
} ornlm_arg;

/* patch of (x,y,z) completely inside the volume (x - dims[1], y - dims[0]) */
static int inside(int x, int y, int z, int f, const int *d)
{
  return x-f>=0 && x+f<d[1] && y-f>=0 && y+f<d[0] && z-f>=0 && z+f<d[2];
}

/* mean squared distance of two patches, mirrored at the volume border */
static float distance_border(const float* ima, int x, int y, int z, int nx, int ny, int nz, int f, int sx, int sy, int sz)
{
  float distancetotal = 0, acu = 0, df;
  int i, j, k, ni1, nj1, ni2, nj2, nk1, nk2;

  for(k=-f; k<=f; k++) for(i=-f; i<=f; i++) for(j=-f; j<=f; j++)
  {
    ni1=x+i; nj1=y+j; nk1=z+k; ni2=nx+i; nj2=ny+j; nk2=nz+k;
    if(ni1<0) ni1=-ni1;
    if(nj1<0) nj1=-nj1;
    if(nk1<0) nk1=-nk1;
    if(ni2<0) ni2=-ni2;
    if(nj2<0) nj2=-nj2;
    if(nk2<0) nk2=-nk2;
    if(ni1>=sx) ni1=2*sx-ni1-1;
    if(nj1>=sy) nj1=2*sy-nj1-1;
    if(nk1>=sz) nk1=2*sz-nk1-1;
    if(ni2>=sx) ni2=2*sx-ni2-1;
    if(nj2>=sy) nj2=2*sy-nj2-1;
    if(nk2>=sz) nk2=2*sz-nk2-1;
    df = ima[nk1*(sx*sy)+(ni1*sy)+nj1] - ima[nk2*(sx*sy)+(ni2*sy)+nj2];
    distancetotal += df*df;
    acu += 1;
  }
  return distancetotal/acu;
}

/* mean squared distance of two inner patches (same order as above) */
static float distance_inside(const float* ima, int c1, int c2, const int *off, int n)
{
  float distancetotal = 0, df;
  int t;
  for (t=0; t<n; t++) { df = ima[c1+off[t]] - ima[c2+off[t]]; distancetotal += df*df; }
  return distancetotal/(float)n;
}

/* weighted sums of the values (a1) and squared values (a2) of a patch;
   outside voxels use the patch center */
static void average_block(const float *ima, int x, int y, int z, int f, double *a1, double *a2, double w, const int* d, const int *off, int n, int classic)
{
  int a, b, c, xp, yp, zp, cnt, ci;
  double val;
  float vf;

  if (classic) {   /* float accumulation of the squares as before (a1 unused) */
    for (c=-f, cnt=0; c<=f; c++) for (a=-f; a<=f; a++) for (b=-f; b<=f; b++, cnt++) {
      xp = x+a; yp = y+b; zp = z+c;
      if (zp<0 || zp>d[2]-1 || yp<0 || yp>d[0]-1 || xp<0 || xp>d[1]-1) vf = ima[z*(d[0]*d[1])+(x*d[0])+y];
      else vf = ima[zp*(d[0]*d[1])+(xp*d[0])+yp];
      a2[cnt] = (double)((float)a2[cnt] + vf*vf*(float)w);
    }
    return;
  }
  if (inside(x,y,z,f,d)) {
    ci = z*d[0]*d[1] + x*d[0] + y;
    for (cnt=0; cnt<n; cnt++) { val = (double)ima[ci+off[cnt]]; a1[cnt] += val*w; a2[cnt] += val*val*w; }
    return;
  }
  cnt = 0;
  for (c=-f; c<=f; c++) for (a=-f; a<=f; a++) for (b=-f; b<=f; b++) {
    xp = x+a; yp = y+b; zp = z+c;
    if (zp<0 || zp>d[2]-1 || yp<0 || yp>d[0]-1 || xp<0 || xp>d[1]-1)
      val = (double)ima[z*(d[0]*d[1])+(x*d[0])+y];
    else
      val = (double)ima[zp*(d[0]*d[1])+(xp*d[0])+yp];
    a1[cnt] += val*w; a2[cnt] += val*val*w; cnt++;
  }
}

/* Rician corrected estimate; hh = 2 sigma^2, hh = 0 gives the signed mean;
   classic: sqrt(max(0, m2 - hh)) (also for hh = 0, NaN -> 0) */
static float rician_value(double s1, double s2, double gs, double hh, int classic)
{
  double m1 = s1/gs, m2 = s2/gs, a2;

  if (classic) { float df = (float)s2/(float)gs - (float)hh; return (df > 0) ? (float)sqrt(df) : 0.0f; }
  if (hh <= 0.0) return (float)m1;
  a2 = m2 - hh;
  if (m1*m1 - 0.5*hh < a2) a2 = m1*m1 - 0.5*hh;
  if (a2 < 0.01*m2) a2 = 0.01*m2;
  return (a2 > 0) ? (float)sqrt(a2) : 0.0f;
}

/* add the block estimate to the voxels of the block inside the volume */
static void value_block(float *E, int x, int y, int z, int f, const double *a1, const double *a2, double gs, const int* d, const int *off, int n, double hh, int classic)
{
  int a, b, c, xp, yp, zp, cnt, ci;

  if (inside(x,y,z,f,d)) {
    ci = z*d[0]*d[1] + x*d[0] + y;
    for (cnt=0; cnt<n; cnt++) E[ci+off[cnt]] += rician_value(a1[cnt],a2[cnt],gs,hh,classic);
    return;
  }
  cnt = 0;
  for (c=-f; c<=f; c++) for (a=-f; a<=f; a++) for (b=-f; b<=f; b++) {
    xp = x+a; yp = y+b; zp = z+c;
    if (!(zp<0 || zp>d[2]-1 || yp<0 || yp>d[0]-1 || xp<0 || xp>d[1]-1))
      E[zp*(d[0]*d[1])+(xp*d[0])+yp] += rician_value(a1[cnt],a2[cnt],gs,hh,classic);
    cnt++;
  }
}

/* number of block centers (even index) within +-f of x in [0,n) */
static int nblocks(int x, int f, int n)
{
  int lo = x-f, hi = x+f;
  if (lo<0) lo = 0;
  if (hi>n-1) hi = n-1;
  lo += lo & 1; hi -= hi & 1;
  return (hi>=lo) ? (hi-lo)/2 + 1 : 0;
}

/* filter all blocks of slice k */
static void process_slice(const ornlm_arg *A, int k, double *a1, double *a2, int *cni, int *cnj, int *cnk, float *cd)
{
  const float *ima = A->ima, *means = A->means, *variances = A->variances;
  const int *d = A->dims, *off = A->off;
  const int sxy = d[0]*d[1], v = A->v, f = A->f, n = A->Ndims;
  const float epsilon = 0.00001f, mu1 = 0.9f, var1 = 0.5f;
  const double h2 = (double)A->h*(double)A->h;
  const float hf2 = A->h*A->h;   /* classic: float weights as before */
  int i, j, ii, jj, kk, ni, nj, nk, nc, ci, c0, cin, t;
  float d0, dmin, t1, t2;
  double w, totalweight, wmax, hb;

  for (i=0; i<d[1]; i+=2) for (j=0; j<d[0]; j+=2)
  {
    c0 = k*sxy + i*d[0] + j;
    for (t=0; t<n; t++) { a1[t] = 0.0; a2[t] = 0.0; }
    totalweight = 0.0;
    hb = (A->sig != NULL && A->nsig > 1) ? 2.0*(double)A->sig[c0]*(double)A->sig[c0] : A->hh;

    if (means[c0]>epsilon && variances[c0]>epsilon)
    {
      /* pass 1: preselected candidates and their patch distances */
      nc = 0; dmin = -1.0f; cin = inside(i,j,k,f,d);
      for(kk=-v; kk<=v; kk++) for(ii=-v; ii<=v; ii++) for(jj=-v; jj<=v; jj++)
      {
        ni=i+ii; nj=j+jj; nk=k+kk;
        if(ii==0 && jj==0 && kk==0) continue;
        if(ni>=0 && nj>=0 && nk>=0 && ni<d[1] && nj<d[0] && nk<d[2])
        {
          ci = nk*sxy + ni*d[0] + nj;
          if (means[ci]>epsilon && variances[ci]>epsilon)
          {
            t1 = means[c0]/means[ci];
            t2 = variances[c0]/variances[ci];
            if(t1>mu1 && t1<(1/mu1) && t2>var1 && t2<(1/var1))
            {
              if (cin && inside(ni,nj,nk,f,d)) d0 = distance_inside(ima, c0, ci, off, n);
              else d0 = distance_border(ima, i, j, k, ni, nj, nk, f, d[1], d[0], d[2]);
              cni[nc] = ni; cnj[nc] = nj; cnk[nc] = nk; cd[nc] = d0; nc++;
              if (dmin<0 || d0<dmin) dmin = d0;
            }
          }
        }
      }

      /* pass 2: weights relative to the best patch */
      wmax = 0.0;
      for (ci=0; ci<nc; ci++)
      {
        if (A->classic) w = (double)(float)exp(-(double)(cd[ci]/hf2));
        else            w = exp(-((double)cd[ci] - (double)dmin)/h2);
        if (w>wmax) wmax = w;
        average_block(ima, cni[ci], cnj[ci], cnk[ci], f, a1, a2, w, d, off, n, A->classic);
        if (A->classic) totalweight = (double)((float)totalweight + (float)w); else totalweight += w;
      }
      if (wmax==0.0) wmax = 1.0;

      /* the block itself with the maximum weight */
      average_block(ima, i, j, k, f, a1, a2, wmax, d, off, n, A->classic);
      if (A->classic) totalweight = (double)((float)totalweight + (float)wmax); else totalweight += wmax;
      value_block(A->fima, i, j, k, f, a1, a2, totalweight, d, off, n, (A->classic || nc>0) ? hb : 0.0, A->classic);
    }
    else
    {
      /* flat block: keep the input */
      average_block(ima, i, j, k, f, a1, a2, 1.0, d, off, n, A->classic);
      value_block(A->fima, i, j, k, f, a1, a2, 1.0, d, off, n, A->classic ? hb : 0.0, A->classic);
    }
  }
}

/* thread: block slices of one phase, interleaved over the threads */
#if defined(_WIN32) || defined(_WIN64)
static unsigned __stdcall worker(void *p)
#else
static void *worker(void *p)
#endif
{
  const ornlm_arg *A = (const ornlm_arg*)p;
  int nc = (2*A->v+1)*(2*A->v+1)*(2*A->v+1), r, nr = (A->dims[2]+1)/2, q = 0;
  double *a1 = (double*)malloc(A->Ndims*sizeof(double));
  double *a2 = (double*)malloc(A->Ndims*sizeof(double));
  int *cni = (int*)malloc(nc*sizeof(int)), *cnj = (int*)malloc(nc*sizeof(int)), *cnk = (int*)malloc(nc*sizeof(int));
  float *cd = (float*)malloc(nc*sizeof(float));

  for (r=A->phase; r<nr; r+=A->nphase, q++)
    if (q % A->nthreads == A->tid) process_slice(A, 2*r, a1, a2, cni, cnj, cnk, cd);

  free(a1); free(a2); free(cni); free(cnj); free(cnk); free(cd);
  return 0;
}

void ornlm(float* ima, float* fima, int v, int f, float h, const float* sig, int nsig, const int* dims, int classic, int nanrep, float nanval)
{
  float *means, *variances, mean, var, m, df;
  int *off, Ndims, vol, sxy, i, j, k, ii, jj, kk, ni, nj, nk, indice, t, p, nthreads, nphase, cnt, ck, cki, c, id;
  int *started;
  double hh;
  ornlm_arg *A;
#if defined(_WIN32) || defined(_WIN64)
  HANDLE *th;
#else
  pthread_t *th;
#endif

  vol = dims[0]*dims[1]*dims[2];
  sxy = dims[0]*dims[1];

  /* no filtering without smoothing parameter */
  if (!(h > 0)) {
    for (i=0; i<vol; i++) fima[i] = (nanrep && ima[i] != ima[i]) ? nanval : ima[i];
    return;
  }

  /* Rician term 2 sigma^2 (sig map: per block) */
  if (sig == NULL) hh = classic ? (double)(2.0f*h*h) : 2.0*(double)h*(double)h;
  else if (nsig == 1) hh = 2.0*(double)sig[0]*(double)sig[0];
  else hh = 0;
  Ndims = (2*f+1)*(2*f+1)*(2*f+1);

  /* patch offsets (order z, x, y) */
  off = (int*)malloc(Ndims*sizeof(int));
  cnt = 0;
  for (kk=-f; kk<=f; kk++) for (ii=-f; ii<=f; ii++) for (jj=-f; jj<=f; jj++)
    off[cnt++] = kk*sxy + ii*dims[0] + jj;

  means = (float*)malloc(vol*sizeof(float));
  variances = (float*)malloc(vol*sizeof(float));
  for (i=0; i<vol; i++) fima[i] = 0.0f;

  /* local 3x3x3 mean (mirrored border) and variance */
  for(k=0; k<dims[2]; k++) for(i=0; i<dims[1]; i++) for(j=0; j<dims[0]; j++)
  {
    mean = 0; indice = 0;
    for(ii=-1; ii<=1; ii++) for(jj=-1; jj<=1; jj++) for(kk=-1; kk<=1; kk++)
    {
      ni=i+ii; nj=j+jj; nk=k+kk;
      if(ni<0) ni=-ni;
      if(nj<0) nj=-nj;
      if(nk<0) nk=-nk;
      if(ni>=dims[1]) ni=2*dims[1]-ni-1;
      if(nj>=dims[0]) nj=2*dims[0]-nj-1;
      if(nk>=dims[2]) nk=2*dims[2]-nk-1;
      mean += ima[nk*sxy+(ni*dims[0])+nj]; indice++;
    }
    means[k*sxy+(i*dims[0])+j] = mean/(float)indice;
  }
  for(k=0; k<dims[2]; k++) for(i=0; i<dims[1]; i++) for(j=0; j<dims[0]; j++)
  {
    m = means[k*sxy+(i*dims[0])+j];
    var = 0; indice = 0;
    for(ii=-1; ii<=1; ii++) for(jj=-1; jj<=1; jj++) for(kk=-1; kk<=1; kk++)
    {
      ni=i+ii; nj=j+jj; nk=k+kk;
      if(ni>=0 && nj>=0 && nk>=(classic ? 1 : 0) && ni<dims[1] && nj<dims[0] && nk<dims[2])
      { df = ima[nk*sxy+(ni*dims[0])+nj] - m; var += df*df; indice++; }
    }
    variances[k*sxy+(i*dims[0])+j] = (indice>1) ? var/(float)(indice-1) : 0.0f;
  }

  /* filter: f+1 phases of independent block slices */
  nphase   = f+1;
  nthreads = ORNLM_NTHREADS;
  A        = (ornlm_arg*)calloc(nthreads,sizeof(ornlm_arg));
  started  = (int*)calloc(nthreads,sizeof(int));
#if defined(_WIN32) || defined(_WIN64)
  th = (HANDLE*)calloc(nthreads,sizeof(HANDLE));
#else
  th = (pthread_t*)calloc(nthreads,sizeof(pthread_t));
#endif
  for (p=0; p<nphase; p++)
  {
    for (t=0; t<nthreads; t++)
    {
      A[t].ima = ima; A[t].means = means; A[t].variances = variances; A[t].sig = sig;
      A[t].fima = fima; A[t].dims = dims; A[t].off = off; A[t].v = v; A[t].f = f;
      A[t].nsig = nsig; A[t].Ndims = Ndims; A[t].phase = p; A[t].nphase = nphase;
      A[t].tid = t; A[t].nthreads = nthreads; A[t].h = h; A[t].hh = hh; A[t].classic = classic;
#if defined(_WIN32) || defined(_WIN64)
      th[t] = (HANDLE)_beginthreadex(NULL, 0, &worker, &A[t], 0, NULL);
      started[t] = (th[t] != 0);
#else
      started[t] = (pthread_create(&th[t], NULL, worker, &A[t]) == 0);
#endif
      if (!started[t]) worker(&A[t]);   /* no thread: run it here */
    }
    for (t=0; t<nthreads; t++)
    {
      if (!started[t]) continue;
#if defined(_WIN32) || defined(_WIN64)
      WaitForSingleObject(th[t], INFINITE); CloseHandle(th[t]);
#else
      pthread_join(th[t], NULL);
#endif
    }
  }

  /* aggregation: mean of the block estimates of each voxel */
  for(k=0; k<dims[2]; k++)
  {
    ck = nblocks(k,f,dims[2]);
    for(i=0; i<dims[1]; i++)
    {
      cki = ck*nblocks(i,f,dims[1]);
      for(j=0; j<dims[0]; j++)
      {
        c  = cki*nblocks(j,f,dims[0]);
        id = k*sxy+(i*dims[0])+j;
        if (c==0) fima[id] = ima[id]; else fima[id] /= (float)c;
        if (nanrep && ima[id] != ima[id]) fima[id] = nanval;
      }
    }
  }

  free(A); free(started); free(th); free(off); free(means); free(variances);
}

/* ______________________________________________________________________
 *
 * Christian Gaser, Robert Dahnke
 * Structural Brain Mapping Group (https://neuro-jena.github.io)
 * Departments of Neurology and Psychiatry
 * Jena University Hospital
 * ______________________________________________________________________
 * $Id$ 
 *
 */

#include "math.h"
#include "mex.h"
#include <stdlib.h>

extern void ornlm(float* ima, float* fima, int v, int f, float h, const float* sig, int nsig, const int* dims);

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{

/* Declarations */
float *ima, *fima, *sig = NULL;
float h;
int   nsig = 0;
int   i, v, f, ndim, dims2[3];
const mwSize *dims;

/* check inputs */
if (nrhs!=4 && nrhs!=5)
  mexErrMsgTxt("4 or 5 inputs required.");
else if (nlhs>1)
  mexErrMsgTxt("Too many output arguments.");
  
if (!mxIsSingle(prhs[0]))
	mexErrMsgTxt("First argument must be single.");

/* get input image */
ima = (float*)mxGetData(prhs[0]);

ndim = mxGetNumberOfDimensions(prhs[0]);
if (ndim!=2 && ndim!=3)
  mexErrMsgTxt("Image must have 2 or 3 dimensions.");
  
dims = mxGetDimensions(prhs[0]);

/* get parameters */
v = (int)(mxGetScalar(prhs[1]));
f = (int)(mxGetScalar(prhs[2]));
h = (float)(mxGetScalar(prhs[3]));
if (v<0 || f<0)
  mexErrMsgTxt("Search (v) and patch (f) radius must be >= 0.");

/* optional noise SD for the Rician bias term (scalar or map) */
if (nrhs==5 && !mxIsEmpty(prhs[4])) {
  if (!mxIsSingle(prhs[4]))
    mexErrMsgTxt("Fifth argument (sigma) must be single.");
  nsig = (int)mxGetNumberOfElements(prhs[4]);
  if (nsig!=1 && nsig!=(int)mxGetNumberOfElements(prhs[0]))
    mexErrMsgTxt("Sigma must be a scalar or have the size of the image.");
  sig = (float*)mxGetData(prhs[4]);
}

/*Allocate memory and assign output pointer*/
plhs[0] = mxCreateNumericArray(ndim, dims, mxSINGLE_CLASS, mxREAL);

/*Get a pointer to the data space in our newly allocated memory*/
fima = (float*)mxGetData(plhs[0]);

/* we need to convert dims to int */
for(i = 0; i < 3; i++) dims2[i] = (i < ndim) ? (int)dims[i] : 1; 

ornlm(ima, fima, v, f, h, sig, nsig, dims2); 

return;

}


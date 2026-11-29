function out = cat_ornlm(in, v, f, h, sigma, opt)
% FORMAT out = cat_ornlm(in, v, f, h[, sigma, opt])
% 
% Optimized Blockwise Non Local Means Denoising Filter
%
% v     - size of search volume (M in paper)
% f     - size of neighborhood (d in paper)
% h     - smoothing parameter
% sigma - noise SD for the Rician bias correction, single scalar or map of
%         the image size (default h)
% opt   - struct with (RD20261129)
%   .classic - estimator of the version before 08a4dda0 (default 1 for the
%              4-argument call, i.e. the former callers keep their results,
%              otherwise 0): absolute weights exp(-d/h^2) (almost no
%              filtering at small h), Rician estimate sqrt(max(0,m2-2h^2))
%              for all blocks (low intensities and NaN become 0, the sign of
%              negative values is lost)
%   .nanval  - output value of voxels that are NaN in the input (default:
%              unchanged, i.e. 0 in the classic mode and NaN otherwise; NaN
%              voxels are never used as similar patches)
%
% Estimator without classic:
% Rician estimate sqrt(min(m2 - 2*sigma^2, m1^2 - sigma^2)) with the
% weighted mean m1 and mean of squares m2, at least 0.1*sqrt(m2) (no new
% zeros); weights relative to the best patch (no underflow at small h);
% blocks without similar patch keep the input (also negative values);
% h <= 0 returns the input.  Multi-threaded (8 threads).
%
%                          Details on ONLM filter                        
% ***************************************************************************
%  The ONLM filter is described in:                                       
%                                                                         
%  P. Coupe, P. Yger, S. Prima, P. Hellier, C. Kervrann, C. Barillot.     
%  An Optimized Blockwise Non Local Means Denoising Filter for 3D Magnetic
%  Resonance Images. IEEE Transactions on Medical Imaging, 27(4):425-441, 
%  April 2008                                                             
% ***************************************************************************
%
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

rev = '$Rev$';

disp('Compiling cat_ornlm.c')

pth = fileparts(which(mfilename));
p_path = pwd;
cd(pth);
mex('-O','COPTIMFLAGS=-O3 -fwrapv -DNDEBUG','cat_ornlm.c','ornlm_float.c');
cd(p_path);

if nargin < 5, sigma = []; end
if nargin < 6
  if nargin < 5, opt = struct('classic',1); else, opt = struct(); end
end
out = cat_ornlm(in, v, f, h, sigma, opt);

return

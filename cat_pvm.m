%cat_pvm. Partial volume model (PVM) of tissue classes with spatial priors.
%
%  [G,lab,map] = cat_pvm('est',Y,B,msk,G,lab,opt)
%  [P,count]   = cat_pvm('seg',Y,B,msk,G,lab,opt)
%
%  Y     .. image (3D single)
%  B     .. tissue priors (4D single, Kb classes)
%  msk   .. voxels without data (labelled by the priors; [] - none)
%  G     .. Gaussians [class weight mean variance floor (pure)] (nG x 5
%           or 6; the weights sum to 1 within a class; floor = variance
%           floor of the re-estimation relative to the start variance;
%           pure = 1: this Gaussian is the end point of the mixed labels of
%           its class instead of the moment-matched class Gaussian)
%  lab   .. labels [class_a class_b lo hi (weight)] (nl x 4 or 5): pure
%           labels with class_b = 0, mixed labels with the fraction of
%           class_b in [lo hi]; weight scales the label prior (default 1)
%  opt   .. options:
%   .est      .. 'est': EM iterations of the Gaussians (pure labels) [3]
%   .nint     .. integration steps of the mixing fraction [7]
%   .mrf      .. 'seg': MRF weight [0]
%   .nit      .. 'seg': MRF iterations (red-black) [10]
%   .vx       .. 'seg': voxel size [1 1 1]
%   .nthreads .. number of threads [8]
%
%  'est' returns the re-estimated Gaussians G, the labels lab (5 columns)
%  and the maximum a posteriori label map without MRF (uint8, 1..nl, 0 -
%  no data).
%  'seg' returns the posterior weighted tissue fractions P (4D uint8, sum
%  255) after the MRF and the number of voxels of each label.
%
%  Model (see cat_pvm.c): pure label = Gaussian mixture of the class with
%  prior B_a, mixed label a/b = fraction d of b uniform in [lo hi] with the
%  moment-matched class Gaussians and prior sqrt(B_a B_b).  Used by
%  cat_spm_preproc_write8 (SPM write step, subfunction pvm).
%
%  Example:
%   Y = single(ones(40,40,20)); Y(:,21:end,:) = 2; Y = Y + 0.05*randn(size(Y),'single');
%   B = ones([size(Y) 2],'single')/2;
%   G = [1 1 1 0.01 0.25; 2 1 2 0.01 0.25]; lab = [1 0 0 0; 2 0 0 0; 1 2 1/4 3/4];
%   [G,lab,map] = cat_pvm('est',Y,B,[],G,lab,struct('est',3));
%   [P,count]   = cat_pvm('seg',Y,B,[],G,lab,struct('mrf',1,'vx',[1 1 1]));
%
%  Compile: mex -O cat_pvm.c
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

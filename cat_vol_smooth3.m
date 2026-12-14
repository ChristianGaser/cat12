function Y = cat_vol_smooth3(Y,s,vx_vol,nancorr)
% Fast Gaussian smoothing of 1D, 2D, and 3D data.
% ______________________________________________________________________
%
% Y = cat_vol_smooth3(Y[,s,vx_vol,nancorr])
%
% Separable Gaussian filter with replicated borders like smooth3, i.e., a
% constant image stays constant (spm_smooth tends to zero at the border).
% Large filters (s > ~12 voxel) run on a grid reduced by block averaging
% with cubic reinterpolation, where the blurring of the reduction is
% subtracted from the filter and the borders use the replicated edge
% value, so the result stays close to the full-resolution filter.
% NaN/Inf are replaced by the nearest finite value for the filtering
% (cat_vbdist).
%
%  Y       .. 1D, 2D, or 3D input (double stays double, else single)
%  s       .. Gaussian standard deviation in units of vx_vol
%             (default 0.65 like smooth3); for spm_smooth-like use with
%             FWHM in mm: s = fwhm / sqrt(8*log(2))
%  vx_vol  .. voxel size for anisotropic data (default [1 1 1]);
%             Inf avoids smoothing in a dimension (e.g. slice-wise)
%  nancorr .. NaN/Inf voxels after filtering are
%             0 - restored (default) or 1 - kept corrected
%
% See also smooth3, spm_smooth, cat_vol_smooth3X.
% ______________________________________________________________________
%
% Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________

  if ~exist('s','var')       || isempty(s),       s       = 0.65;    end
  if ~exist('vx_vol','var')  || isempty(vx_vol),  vx_vol  = [1 1 1]; end
  if ~exist('nancorr','var') || isempty(nancorr), nancorr = 0;       end
  if ndims(Y) > 3 || ~isscalar(s)
    error('cat_vol_smooth3:input','Only 1D-3D input and uniform (scalar) s are supported.');
  end
  if ~isa(Y,'double'), Y = single(Y); end

  osz = size(Y);
  sz  = [size(Y,1) size(Y,2) size(Y,3)];
  sig = s ./ (double(vx_vol(:)') .* [1 1 1]);   % sigma in voxels
  sig(sz==1 | isinf(sig) | isnan(sig)) = 0;
  if all(sig<=0), return; end

  % replace NaN/Inf by the nearest finite value
  inan = find(~isfinite(Y));
  if ~isempty(inan)
    if numel(inan) == numel(Y), return; end
    if ~nancorr, Ynan = Y(inan); end
    vxd = min(1e3,abs(vx_vol(:)') .* [1 1 1]);
    [~,I] = cat_vbdist(single(isfinite(Y)),true(size(Y)),vxd);
    Y(inan) = Y(I(inan)); clear I;
  end

  % reduction factor per dimension (>=2 voxel sigma on the reduced grid,
  % only from factor 6, i.e. s>~12) and residual sigma (box (f^2-1)/12)
  f  = floor(sig/2.02); f(f<6) = 1;
  sr = sqrt(max(0,sig.^2 - (f.^2-1)/12)) ./ f;

  % separable filtering along each dimension d, large filters on a grid
  % reduced by centered block means with cubic reinterpolation, border by
  % the replicated edge value (2 extra samples of the reduced grid)
  Y = reshape(Y,sz);
  for d = find(sig>0)
    n  = sz(d); e = 2*(f(d)>1); r = ceil(3*sr(d)); I = {':',':',':'};
    ks = [1 1 1]; ks(d) = 2*r+1;
    k  = exp(-(-r:r).^2 / (2*sr(d)^2)); k = reshape(cast(k/sum(k),'like',Y),ks);
    if e
      m  = ceil(n/f(d)); p1 = floor((m*f(d)-n)/2); szr = sz; szr(d) = m;
      I{d} = min(n,max(1,(1:m*f(d)) - p1));
      Yr = reshape(mean(reshape(Y(I{:}),prod(sz(1:d-1)),f(d),m,prod(sz(d+1:3))),2),szr);
      I{d} = ones(1,r+e); Y1 = Y(I{:}); I{d} = n*ones(1,r+e);
      Yr = convn(cat(d,Y1,Yr,Y(I{:})),k,'valid'); clear Y1;
      c  = ((1:n) + p1 - (f(d)+1)/2) / f(d) + 1 + e; i0 = floor(c); t = cast(c - i0,'like',Y);
      w  = [-t.^3+2*t.^2-t; 3*t.^3-5*t.^2+2; -3*t.^3+4*t.^2+t; t.^3-t.^2] / 2; % Keys cubic
      ks(d) = n; Y = 0;
      for j = 1:4, I{d} = i0+j-2; Y = Y + Yr(I{:}) .* reshape(w(j,:),ks); end
      clear Yr;
    else
      I{d} = [ones(1,r) 1:n n*ones(1,r)];
      Y  = convn(Y(I{:}),k,'valid');
    end
  end
  Y = reshape(Y,osz);

  if ~isempty(inan) && ~nancorr, Y(inan) = Ynan; end
end

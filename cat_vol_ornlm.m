function varargout = cat_vol_ornlm(Y,opt)
% Optimized (Rician) blockwise non-local means filter with noise estimation.
% ______________________________________________________________________
%
% Wrapper of the cat_ornlm mex function (Coupe et al. 2008) that filters
% the bias corrected image with the filter parameter
%
%    h = 2 * strength * NSR,   NSR = sigma / Tth,
%
% where Tth is the intensity of the dominant homogeneous tissue (WM in
% T1w, T2w and PDw) and sigma the noise SD, i.e. strength 0.5 gives
% h = sigma in the normalized image.  The image is normalized by a local
% intensity field of the homogeneous tissues (~2 mm).  The Rician bias of
% the averaged intensities is corrected with the noise SD (see cat_ornlm),
% with the soft floor 0.1 sqrt(E[M^2]) that keeps the background dark but
% varying (SPM masks exact zeros and collapses a Gaussian on a constant
% value); negative intensities are kept.  No
% zeros are added or removed: input zeros stay 0, the remaining voxels that
% become 0 get the smallest step of the input data type (opt.zstep).  The
% output is limited to the 0.01-99.99% intensity percentiles of the input
% (removes single extreme values; also with strength 0 for 3D data).
% 4D data (DWI, fMRI) are first corrected for slice artifacts (opt.slicecorr)
% and then filtered volume by volume (own bias field and noise estimate,
% as cat_vol_sanlm) with strength/4 (RD20261123: the spatial noise
% estimate of EPI is 2.4-3x the temporal noise SD; 4D strength 0: only
% the slice correction).
%
%  Y     = cat_vol_ornlm(Y[,opt])        % volume input (3D or 4D)
%  Pout  = cat_vol_ornlm(P[,opt])        % file input (char/cellstr,
%                                        % .nii or .nii.gz, 3D or 4D,
%                                        % [] to select)
%  [..,info] = cat_vol_ornlm(..)         % noise (NSR), Tth, h, time
%                                        % (4D: one entry per volume)
%
%  opt.strength   .. filter strength (0 - none, 0.5 - h = noise SD,
%                    1 - strong; default 0.5; 4D data are filtered with
%                    strength/4, 4D with 0: only the slice correction)
%  opt.noise      .. external NSR = sigma / Tth for h and the Rician bias
%                    correction (default [] = estimated on Y), e.g. the
%                    noise of the original image if Y was already filtered
%  opt.vx         .. voxel size (mm) of a volume input for the bias field
%                    estimation (default 1; file input: header)
%  opt.v          .. radius of the search volume (default 3)
%  opt.f          .. radius of the patch (default 1)
%  opt.zstep      .. value of input voxels ~= 0 that become 0 by the
%                    filter (default [] = smallest step of the input
%                    data type: integer types the scaling slope (file
%                    input: data type and slope of the header, volume
%                    input: 1 for integer classes), float the single
%                    precision spacing at the maximum intensity)
%  opt.nsrfloor   .. residual noise (NSR) kept by the final blend
%                    (default 0.015)
%  opt.slicecorr  .. 4D slice artifact correction (motion in slice-wise
%                    acquired data biases single slices): 0 - none,
%                    1 - default: removes smooth in-plane intensity
%                    offsets of single slices relative to the median of
%                    the neighbouring slices (Gaussian, 2 scales, slice
%                    direction with the largest correction; volume-wise)
%  opt.prefix     .. prefix of written files (default 'ornlm_')
%  opt.verb       .. be verbose (default 1)
%
%  The filtered files are written as float32 next to the input, gzipped
%  if the input was gzipped.
%
% See also cat_ornlm, cat_vol_sanlm.
% ______________________________________________________________________
%
% Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________

  if ~exist('opt','var'), opt = struct(); end

  def.strength   = 0.5;
  def.noise      = [];
  def.vx         = 1;
  def.v          = 3;
  def.f          = 1;
  def.zstep      = [];
  def.nsrfloor   = 0.015;
  def.slicecorr  = 1; % 0-none, 1-only 4D
  def.prefix     = 'ornlm_';
  def.verb       = 1;
  opt = cat_io_checkinopt(opt,def);


  % file input
  if ~exist('Y','var') || isempty(Y) || ischar(Y) || iscell(Y)
    if ~exist('Y','var') || isempty(Y)
      Y = spm_select(Inf,'any','Select images',{},pwd,'\.nii(\.gz)?$');
    end
    P    = cellstr(Y); clear Y
    Pout = cell(size(P));
    info = cell(size(P)); 

    for fi = 1:numel(P)
      if opt.verb, fprintf('%s: %s\n',mfilename,spm_str_manip(P{fi},'a60')); end
      
      % load image
      [Y,V] = cat_vol_ornlm_load(P{fi});
      
      % call the filter with the voxel size and data type of the header
      o    = opt;
      o.vx = sqrt(sum(V.mat(1:3,1:3).^2));
      if isempty(o.zstep), o.zstep = cat_vol_ornlm_step(spm_type(V.dt(1),'intt'),V.pinfo(1),Y); end
      [Y,info{fi}] = cat_vol_ornlm(Y,o);

      % save image
      Pout{fi} = cat_vol_ornlm_write(Y,V,P{fi},opt.prefix, ...
        sprintf('ornlm(strength=%0.2f,h=%0.3f)',opt.strength,median([info{fi}.h])));

      clear Y;
    end
    varargout{1} = Pout;
    varargout{2} = [info{:}];
    return
  end

  
  % 4D volume input with slice correction volume loop
  if size(Y,4) > 1
    if isempty(opt.zstep), opt.zstep = cat_vol_ornlm_step(isinteger(Y),1,Y); end % before single()
    Y = cat_vol_ornlm_rmslicebias(single(Y),opt.slicecorr);

    opt.strength = opt.strength / 4;  % 4D: weaker filter (RD20261123)

    info = struct('noise',NaN,'Tth',NaN,'h',0,'blend',0,'time',0);
    for ti = 1:size(Y,4) * (opt.strength > 0)   % strength 0: only the slice correction (no percentile clipping)
      if opt.verb, fprintf('  volume %d/%d: ',ti,size(Y,4)); end
      [Y(:,:,:,ti),info(ti)] = cat_vol_ornlm(Y(:,:,:,ti),opt);
    end
     
    if opt.verb, fprintf('%0.1fs\n',sum([info.time])); end
    varargout{1} = Y;
    varargout{2} = info;
    return
  end


  % 3D volumes
  stime = clock; %#ok<CLOCK>

  if isempty(opt.zstep), opt.zstep = cat_vol_ornlm_step(isinteger(Y),1,Y); end % before single()
  Y = single(Y); Y0 = Y==0;
  [Y,BB]  = cat_vol_resize(Y,'reduceBrain',opt.vx,2,~Y0);
  minmaxY = [min(0,cat_stat_prctile(Y(:),.01)), cat_stat_prctile(Y(:),99.99)];

  % bias field and intensity of the dominant tissue (Tth) 
  [Yw,Tth] = cat_vol_ornlm_bias(Y,opt.vx);
  Ym = Y ./ Yw;

  % estimate noise to set basic filter strength
  if isempty(opt.noise), noise = cat_vol_ornlm_noise(Y,Ym) / Tth; else, noise = opt.noise; end
  if ~isfinite(noise)
    warning('cat_vol_ornlm:noise','Noise estimation failed (no homogeneous tissue), image not filtered.');
  end
  h = 2 * opt.strength * noise;

  if opt.verb
    fprintf('Filter (NSR=%0.3f, SNR=%0.1f, h=%0.3f): ',noise,1/max(eps,noise),h);
  end

  fb = 0;
  if h > 0
    % noise SD of the Rician bias correction in the normalized image
    sig = min(noise * Tth ./ Yw, 10*noise);              % limit at the edges of Yw
    Ys  = cat_ornlm(Ym, opt.v, opt.f, h, single(sig)); clear sig

    % final blend with a residual noise floor: the change
    % is applied with f = 1 - nsrfloor/NSR, i.e. a natural noise of about
    % nsrfloor is kept, low-noise images change only little and high-noise
    % images get nearly the full filter (the former strength*Tsd^.25 was
    % ~0.35 for all images and kept 70-90% of the noise)
    keepLightNoise = 0.25;
    fb = min(1, 2 * opt.strength * max(0, 1 - opt.nsrfloor / max(eps,noise)));
    Yn = Ys - Ym; 
    Ys = Ym + sign(Yn) .* abs(Yn).^(1 + .2*keepLightNoise) * fb; % keep some more details 
  
    % readd bias
    Y  = Ys .* Yw;
  end

  % restore masked image
  Y = cat_vol_resize(Y,'dereduceBrain',BB);
  Y(Y0) = 0;

  % keep intensity range and zeros as they were (SPM masks exact zeros)
  Y = max(minmaxY(1),min(minmaxY(2),Y));
  Y(Y==0 & ~Y0) = opt.zstep;

  info = struct('noise',noise,'Tth',Tth,'h',h,'blend',fb,'time',etime(clock,stime)); %#ok<DETIM,CLOCK>
  if opt.verb, fprintf('%0.1fs\n',info.time); end
  varargout{1} = Y;
  varargout{2} = info;
end
%=======================================================================
function [Y,sd] = cat_vol_ornlm_rmslicebias(Y,slicecorr)
% correction of slice artifacts (4D only; slicecorr 0: none)

  sd = 0;
  if slicecorr == 0 || size(Y,4) == 1, return; end
  fsx = [12 6]; % filter size
  sc  = @(x,y) sign(x) .* max(0,abs(x) - y); % lower filter limit to avoid small (anatomical) changes
  for i = 1:size(Y,4)
    Yi  = Y(:,:,:,i); 
    md  = [ 0 0 0 ]; % correction size per direction (sd .. slice direction of the series)
    for fsi = 1:numel(fsx) 
      fs = fsx(fsi);
      if sd==0 || sd==1
        if fsi==1, Yi = Y(:,:,:,i); end
        %Yi = Yi - smooth3(Yi - median(cat(4,Yi,Yi([1 1 1:end-2],:,:),Yi([3:end end end],:,:)),4),'gaussian',1+[0 4*fs 4*fs],fs); % this filters anatomy
        Yi = Yi - smooth3(Yi - median(cat(4,Yi,Yi([1 1:end-1],:,:),Yi([2:end end],:,:)),4),'gaussian',1+[0 4*fs 4*fs],fs); 
        md(1) = cat_stat_prctile(abs(smooth3(Yi - Y(:,:,:,i))),20); Yis{1} = Yi; 
      end
      if sd==0 || sd==2
        if fsi==1, Yi = Y(:,:,:,i); end
        %Yi =  Yi - smooth3(Yi - median(cat(4,Yi,Yi(:,[1 1 1:end-2],:),Yi(:,[3:end end end],:)),4),'gaussian',1+[4*fs 0 4*fs],fs); 
        Yi =  Yi - smooth3(Yi - median(cat(4,Yi,Yi(:,[1 1:end-1],:),Yi(:,[2:end end],:)),4),'gaussian',1+[4*fs 0 4*fs],fs); 
        md(2) = cat_stat_prctile(abs(smooth3(Yi - Y(:,:,:,i))),20); Yis{2}=Yi; 
      end
      if sd==0 || sd==3
        if fsi==1, Yi = Y(:,:,:,i); end
        %Yi = Yi - smooth3(Yi - median(cat(4,Yi,Yi(:,:,[1 1 1:end-2]),Yi(:,:,[3:end end end])),4),'gaussian',1+[4*fs 4*fs 0],fs);
        Yi = Yi - smooth3(Yi - median(cat(4,Yi,Yi(:,:,[1 1:end-1]),Yi(:,:,[2:end end])),4),'gaussian',1+[4*fs 4*fs 0],fs);
        md(3) = cat_stat_prctile(abs(smooth3(Yi - Y(:,:,:,i))),20); Yis{3}=Yi; 
      end
      if sd == 0 % RD20261123: the first volume with a clear direction (2nd/1st <= .9) sets sd of the series;
                 % volumes before stay uncorrected (a per-volume check switched the correction on/off, NKI-TRT)
        [ms,mi] = sort(md,'descend');
        if ms(2) / max(eps,ms(1)) > .9, Yi = Y(:,:,:,i); break; end
        sd = mi(1);
      end
      Yi = Yis{sd};
    end
    Y(:,:,:,i) = Y(:,:,:,i) + sc(Yi - Y(:,:,:,i),.02 .* cat_vol_smooth3X(Yi,1.6)); 
  end
end
%=======================================================================
function [Yw,Tth] = cat_vol_ornlm_bias(Y,vx)
% Local intensity field Yw (Y./Yw ~ 1 in all homogeneous tissues; RD20261121:
% approximation of the low-gradient head voxels Yh on ~2 mm, min. 32 voxels,
% smoothed by 2 mm) and the intensity Tth of the dominant homogeneous tissue
% (absolute histogram peak in Yh).  The head mask excludes the background
% noise (2 x median of the image border).
  [Yr,res] = cat_vol_resize(Y,'reduceV',vx,2,32,'meanm');
  Yg  = cat_vol_grad(Yr) ./ max(eps,Yr);                     % relative gradient
  p90 = cat_stat_prctile(Yr(Yr>0),90);
  Yb  = true(size(Yr)); Yb(2:end-1,2:end-1,2:end-1) = false; % image border
  bg  = median([0; Yr(Yb & Yr>0)]);                          % background noise level
  Yf  = Yr > min(0.5*p90, max(0.2*p90, 2*bg));               % rough head mask
  Yh  = Yf & Yg < cat_stat_prctile(Yg(Yf),30) * 2;           % homogeneous voxels
  % RD20261121: Tth = absolute intensity of the dominant tissue (histogram
  % peak of Yr in Yh); relative to the local field Tth was ~1, i.e. NSR and
  % h were in absolute intensity units (h >> noise, saturated weights)
  [n,e] = histcounts(log(Yr(Yh)),64);
  [~,i] = max(conv(n,[1 2 3 2 1]/9,'same'));
  Tth   = exp((e(i) + e(i+1)) / 2);                          % dominant tissue
  % local field (the former 3 iterations gave the same field)
  Yw  = cat_vol_smooth3X(cat_vol_approx(Yr .* (Yh & Yg < .3)), 2/mean(res.vx_volr));
  Yw  = max(eps,cat_vol_resize(Yw,'dereduceV',res));
end
%=======================================================================
function sigY = cat_vol_ornlm_noise(Y,Ym)
% Noise SD of the original image Y: robust SD of the residual to the
% local 3x3x3 mean (var = 26/27 sigma^2; Rician ~ Gaussian at high SNR)
% in the homogeneous dominant tissue of the bias corrected image Ym.
  Ys = smooth3(Ym,'gaussian',5,1.5);
  Yg = cat_vol_grad(Ys); Yg = Yg ./ max(eps,Ys);
  Yh = Yg < .15 & abs(Ys - 1) < .1 & cat_vol_morph(Y~=0,'e',2);
  Yh = cat_vol_morph(cat_vol_morph(Yh,'c'),'e',1);
  r  = Y - smooth3(Y,'box',3); r = double(r(Yh));
  sigY = 1.4826 * median(abs(r - median(r))) * sqrt(27/26);
end
%=======================================================================
function s = cat_vol_ornlm_step(isint,slope,Y)
% smallest positive step of the data type: integer types the scaling slope,
% float the single precision spacing at the maximum intensity
  if isint, s = abs(double(slope)); if s == 0, s = 1; end
  else,     s = double(eps(single(max(abs(Y(:))))));
  end
end
%=======================================================================
function [Y,V] = cat_vol_ornlm_load(P)
% load all volumes of a .nii or .nii.gz file as single (Y 4D for 4D files,
% V header of the first volume); volume-wise to avoid a double copy
  P  = spm_file(P,'number','');
  gz = strcmpi(spm_file(P,'ext'),'gz');
  if gz
    tdir = tempname; mkdir(tdir);
    P    = char(gunzip(P,tdir));
  end
  Vi = spm_vol(P);
  Y  = zeros([Vi(1).dim numel(Vi)],'single');
  for vi = 1:numel(Vi)
    for p = 1:Vi(vi).dim(3) % plane-wise as single (same values as spm_read_vols)
      Y(:,:,p,vi) = single(spm_slice_vol(Vi(vi),spm_matrix([0 0 p]),Vi(vi).dim(1:2),0));
    end
  end
  V = Vi(1);
  if gz, delete(P); rmdir(tdir); end
end
%=======================================================================
function Pout = cat_vol_ornlm_write(Y,V,P,prefix,descrip)
% write Y (3D or 4D) with prefix as float32 (gzipped if the input was gzipped)
  P  = spm_file(P,'number','');
  gz = strcmpi(spm_file(P,'ext'),'gz');
  if gz, P = spm_file(P,'ext',''); end
  Pout = spm_file(P,'prefix',prefix);
  if exist(Pout,'file'), delete(Pout); end
  N = nifti; 
  N.dat = file_array(Pout,size(Y),[spm_type('float32') spm_platform('bigend')],0,1,0);
  N.mat = V.mat; N.mat0 = V.mat; N.descrip = descrip;
  if size(Y,4) > 1 && isfield(V,'private') && isa(V.private,'nifti') && ~isempty(V.private.timing)
    N.timing = V.private.timing;                         % TR of 4D data
  end
  create(N); N.dat(:,:,:,:) = Y;
  if gz, gzip(Pout); delete(Pout); Pout = [Pout '.gz']; end
end

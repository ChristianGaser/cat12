function varargout = cat_spm_preproc_run(job,action)
% Segment a bunch of images
% FORMAT spm_preproc_run(job)
% job.channel(n).vols{m}
% job.channel(n).biasreg
% job.channel(n).biasfwhm
% job.channel(n).write
% job.tissue(k).tpm
% job.tissue(k).ngaus
% job.tissue(k).native
% job.tissue(k).warped
% job.warp.mrf
% job.warp.cleanup
% job.warp.affreg
% job.warp.reg
% job.warp.fwhm
% job.warp.samp
% job.warp.write
% job.warp.bb
% job.warp.vox
% job.warp.nproc   .. number of background processes (0 - this process)
% job.warp.pmethod .. parallelization by cat_parallelize (1, simple split)
%                     or by cat_parallelize2 (2, queue, default)
% job.warp.refined .. processing level of cat_spm_preproc8 (0 - original
%                     SPM, 1 - CAT (default), 2 - refined CAT), where
%                     CAT and refined CAT use the log-scaled affine
%                     registration (only if the field is given, i.e. not
%                     for the internal CAT calls)
% job.warp.denoise .. SANLM denoising of the input for the segmentation (0)
%                     in the temporary file m*.nii that is replaced by the
%                     bias corrected image (or deleted)
% job.warp.noise   .. minimum noise level of the estimation (0 - off; e.g.
%                     0.01 = Gaussian noise of 1% of the WM intensity is
%                     added to the sampled data, see cat_spm_preproc8)
% job.warp.pvm     .. partial volume model (PVM) of all classes in the write
%                     step instead of the SPM MRF (RD20261127):
%                     struct with .do (0 - off, default; 1 - on), .c0 (write
%                     the brain label map c0 CSF=1, GM=2, WM=3); further
%                     options see cat_spm_preproc_write8 (pvm); the MRF weight is
%                     job.warp.mrf (Inf = auto: noise adaptive weight 0-1,
%                     also without PVM; auto if the PVM is on and job.warp.mrf
%                     is not given), the cleanup job.warp.cleanup
% job.warp.wpcorr  .. GM class weight correction for disturbed images (0 - off,
%                     1 - MR-ART rule strength; see cat_spm_preproc8 obj.wpcorr)
% job.warp.wpcorrmode .. trigger of the correction (RD20261119): 'mix' (WM
%                     spread of the mixture, cat_spm_preproc8, default) or
%                     'mcr' (motion-to-contrast ratio of the IQMs, applied
%                     here after the estimation); job.warp.wpcorrpar =
%                     [slope, motion-free MCR, maximum excess] of 'mcr'
% job.warp.iqm     .. image quality measures (subfunction preproc_iqm) of the
%                     bias corrected image and the tissue maps in res.IQM
%                     (linear, relative to the minimum tissue contrast: NSR,
%                     NCR, ICR, MCR, ECR, eres) and res.lIQM (dB: SNR, CNR,
%                     CIR, CMR); needs an additional write pass in memory
%                     (default 0; always with wpcorrmode 'mcr')
% job.warp.noisetype .. type of the added noise: 'auto' (default; Rician for
%                     magnitude data, Gaussian for data with relevant
%                     negative values), 'rician' or 'gauss'
% job.warp.samp    .. sampling distance (mm); a vector (e.g. [6 3]) runs
%                     the estimation from coarse to fine, each level
%                     initialized by the previous one (RD20261119)
% job.warp.tpmdeg  .. B-spline degree of the TPM interpolation (RD20261201):
%                     0 - SPM (degree 1 coefficients of log(TPM) sampled with
%                     degree 2, i.e. an additional smoothing of the TPM), d > 0 -
%                     interpolating B-spline of degree d of log(TPM) (estimation,
%                     affine registration and write step)
% job.warp.maffweight .. class weights of the affine registration (RD20261201,
%                     cat_spm_maff8 cw): 0 - none (spm_maff8, default), 1 - linear
%                     slope over the TPM classes, 2 - geometric slope, or one
%                     weight per TPM class (normalised to sum 1); reduces the
%                     influence of head and background (fat, chemical shift,
%                     children); only in the refinement of the affine
%                     registration (the initial search is unweighted)
% job.warp.bbox    .. estimation (cat_spm_preproc8) only with the voxels within
%                     the TPM box (after the affine registration) plus a margin
%                     in mm (NaN - off, default; the bottom limit of SPM stays),
%                     so that scans with different field of view use the same
%                     region; the write step uses all voxels (RD20261201)
% job.warp.intnorm .. write the intensity normalized bias corrected image
%                     nm*.nii (0, see intensity_normalization)
% job.iterations
% job.alpha
%
% See the batch interface for a description of the fields.
%
% See also spm_preproc8.m amd spm_preproc_write8.m
%__________________________________________________________________________
% Copyright (C) 2008-2015 Wellcome Trust Centre for Neuroimaging
% John Ashburner
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$


if nargin == 1, action = 'run'; verb = 1; else, verb = 0; end % RD20261109: batch call
if ~isfield(job,'Yclsout'), job.Yclsout = repmat(~(nargout==0 || verb),1,numel(job.tissue)); end %% ADDED RD (RD20261110: one per class)
switch lower(action)
    case 'run'
        if isfield(job.warp,'nproc') && job.warp.nproc>0 && ~isfield(job,'process_index')
            varargout{1} = run_parallel(job);
        else
            if isfield(job,'process_index'), job = worker_job(job); end
            varargout{1} = run_job(job,verb);
        end
    case 'check'
        varargout{1} = check_job(job);
    case 'vfiles'
        varargout{1} = vfiles_job(job);
    case 'vout'
        varargout{1} = vout_job(job);
    otherwise
        error('Unknown argument ("%s").', action);
end


%==========================================================================
% Run
%==========================================================================
function vout = run_job(job,verb)
if nargin<2, verb = 0; end

vout = vout_job(job);
tpm  = strvcat(cat(1,job.tissue(:).tpm));
tpm  = spm_load_priors8(tpm);
if ~isfield(job.warp,'tpmdeg'), job.warp.tpmdeg = 0; end
if ~isfield(job.warp,'maffweight'), job.warp.maffweight = 0; end % RD20261201: class weights of the affine registration (cat_spm_maff8)
if ~isfield(job.warp,'bbox'),       job.warp.bbox       = NaN; end % RD20261201: estimation only within the TPM box (+ margin in mm)
maffw = ~isequal(job.warp.maffweight,0) && ~isempty(job.warp.maffweight);
tpm  = tpmdegree(tpm,job.warp.tpmdeg); % RD20261201: B-spline degree of the TPM interpolation

if ~isfield(job,'iterations'),   nit              =  1; else nit   = job.iterations; end
if ~isfield(job,'alpha'),        alpha            = 12; else alpha = job.alpha;      end
if ~isfield(job.warp,'fwhm'),    job.warp.fwhm    =  1; end
if ~isfield(job.warp,'bb'),      job.warp.bb      =  NaN(2,3); end
if ~isfield(job.warp,'vox'),     job.warp.vox     =  1.5; end
if ~isfield(job.warp,'cleanup'), job.warp.cleanup =  0; end
mrfgiven = isfield(job.warp,'mrf');
if ~isfield(job.warp,'mrf'),     job.warp.mrf     =  0; end
% RD20261109: log-scaled affine registration only if refined is given (batch)
logaff = isfield(job.warp,'refined') && job.warp.refined>0;
if ~isfield(job.warp,'refined'), job.warp.refined =  1; end
if ~isfield(job.warp,'denoise'), job.warp.denoise =  0; end
if ~isfield(job.warp,'intnorm'), job.warp.intnorm =  0; end
if ~isfield(job.warp,'noise'),   job.warp.noise   =  0; end
if ~isfield(job.warp,'wpcorr'),  job.warp.wpcorr  =  0; end  % RD20261118: GM class weight correction (cat_spm_preproc8 obj.wpcorr)
% RD20261119: IQMs, MCR-based correction, noise type, multi-resolution
if ~isfield(job.warp,'wpcorrmode'), job.warp.wpcorrmode = 'mix'; end
if ~isfield(job.warp,'wpcorrpar'),  job.warp.wpcorrpar  = [5.7 0.025 0.05]; end   % slope, motion-free MCR, max. excess (MRARTfull: 288 pairs, paired slope -5.7, r -0.62; standard MCR median .0225, p75 .0245)
if ~isfield(job.warp,'iqm'),        job.warp.iqm        = 0; end
if ~isfield(job.warp,'noisetype'),  job.warp.noisetype  = 'auto'; end
if ~isfield(job.warp,'pvm'),        job.warp.pvm        = struct('do',0); end % RD20261127: partial volume model of all classes in the write step (cat_spm_preproc_write8)
% RD20261127: PVM without given MRF weight -> auto (Inf) instead of 0
if isstruct(job.warp.pvm) && (~isfield(job.warp.pvm,'do') || job.warp.pvm.do) && ~mrfgiven, job.warp.mrf = Inf; end
mcrmode = job.warp.wpcorr>0 && strcmpi(job.warp.wpcorrmode,'mcr');
samps   = job.warp.samp(:)';

if nit > 1
    orig_priors = tpm;
end

for iter=1:nit
    for subj=1:numel(job.channel(1).vols)
        if verb
            fprintf('Segment %s\n',job.channel(1).vols{subj}); % also for the subject detection of cat_parallelize
        end
        
        images = cell(numel(job.channel),1);
        for n=1:numel(job.channel)
            images{n} = job.channel(n).vols{subj};
        end
        obj.image    = spm_vol(char(images));
        spm_check_orientations(obj.image);
        Vorg         = obj.image;
        if job.warp.denoise
            [obj.image,Pden] = denoise_images(obj.image,cat(1,job.channel(:).write)); % RD20261110
        end

        obj.fwhm     = job.warp.fwhm;
        obj.bbox     = job.warp.bbox; % RD20261201: estimation within the TPM box (cat_spm_preproc8)
        obj.biasreg  = cat(1,job.channel(:).biasreg);
        obj.biasfwhm = cat(1,job.channel(:).biasfwhm);
        obj.tpm      = tpm;
        obj.lkp      = [];
        if all(isfinite(cat(1,job.tissue.ngaus)))
            for k=1:numel(job.tissue),
                obj.lkp = [obj.lkp ones(1,job.tissue(k).ngaus)*k];
            end;
        end
        obj.reg      = job.warp.reg;
        obj.samp     = samps(end);
        obj.refined  = job.warp.refined;
        obj.noise    = job.warp.noise; % RD20261113
        obj.wpcorr   = job.warp.wpcorr * ~mcrmode; % RD20261118 (mixture trigger in cat_spm_preproc8)
        obj.noisetype  = job.warp.noisetype;  % RD20261119

        if iter==1 
            % Initial affine registration.
            Affine  = eye(4);
            if ~isempty(job.warp.affreg)
                if isfield(job.warp,'Affine')
                    Affine = job.warp.Affine;
                elseif logaff
                    Affine = run_affine_refined(obj.image(1),job,tpm);
                else
                    % Sometimes the image origins are poorly specified, in which case it might be worth trying
                    % the centre of the field of view instead. The idea here is to run a coarse registration
                    % using two sets of starting estimates, and pick the one producing the better objective function.

                    % Run using origin at centre of the field of view
                    im1            = obj.image(1);
                    M              = im1.mat;
                    c              = (im1.dim+1)/2;
                    im1.mat(1:3,4) = -M(1:3,1:3)*c(:);
                    warning('off','MATLAB:RandStream:ActivatingLegacyGenerators')
                    [Affine1,ll1]  = spm_maff8(im1,8,(obj.fwhm+1)*16,tpm,[],job.warp.affreg); % Closer to rigid
                    Affine1        = Affine1*(im1.mat/M);

                    % Run using the origin from the header
                    im1            = obj.image(1);
                    [Affine2,ll2]  = spm_maff8(im1,8,(obj.fwhm+1)*16,tpm,[],job.warp.affreg); % Closer to rigid

                    % Pick the result with the best fit and use as starting estimate
                    if ll1>ll2
                        Affine  = Affine1;
                    else
                        Affine  = Affine2;
                    end
                end
                warning('off','MATLAB:RandStream:ActivatingLegacyGenerators')
                if logaff
                    % RD20261110: wider class histograms (see run_affine_refined)
                    Affine = cat_spm_maff8(obj.image(1),samps(end),(obj.fwhm+1)*16,tpm,Affine,job.warp.affreg,[],3.5,job.warp.maffweight); % Closer to rigid
                    Affine = cat_spm_maff8(obj.image(1),samps(end), obj.fwhm,     tpm,Affine,job.warp.affreg,[],3.5,job.warp.maffweight);
                elseif maffw
                    Affine = cat_spm_maff8(obj.image(1),samps(end),(obj.fwhm+1)*16,tpm,Affine,job.warp.affreg,[],[],job.warp.maffweight); % Closer to rigid
                    Affine = cat_spm_maff8(obj.image(1),samps(end), obj.fwhm,     tpm,Affine,job.warp.affreg,[],[],job.warp.maffweight);
                else
                    Affine = spm_maff8(obj.image(1),samps(end),(obj.fwhm+1)*16,tpm,Affine,job.warp.affreg); % Closer to rigid
                    Affine = spm_maff8(obj.image(1),samps(end), obj.fwhm,     tpm,Affine,job.warp.affreg);
                end
            end
            obj.Affine = Affine;
        else
            % Load results from previous iteration for use with next round of
            % iterations, with the new group-specific tissue probability map.
            [pth,nam] = fileparts(job.channel(1).vols{subj});
            res       = load(fullfile(pth,[nam '_seg8.mat']));
            obj.Affine = res.Affine;
            obj.Twarp  = res.Twarp;
            obj.Tbias  = res.Tbias;
            if ~isempty(obj.lkp)
                obj.lkp    = res.lkp; % RD20261110: maybe reduced by redgaus
                obj.mg     = res.mg;
                obj.mn     = res.mn;
                obj.vr     = res.vr;
            end
        end
        
        % in case masking is needed (e.g. CFM for lesions)
        if isfield(job,'msk')
            obj.msk = job.msk ;
        end

        if isfield(job,'tol')
            obj.tol = job.tol;
        end
        % RD20261119: multi-resolution estimation (job.warp.samp as vector)
        for li = 1:numel(samps)
            objl = obj; objl.samp = samps(li);   % level copy (the init fields must not reach the next subject)
            if li>1
                objl.Affine = res.Affine; objl.Twarp = res.Twarp; objl.Twarpsk = res.sk; objl.Tbias = res.Tbias;
                if isfield(res,'mg'), objl.lkp = res.lkp; objl.mg = res.mg; objl.mn = res.mn; objl.vr = res.vr; end
                objl.wp = res.wp;
            end
            res = cat_spm_preproc8(objl);
        end
        clear objl
        resw = res;
        if job.warp.tpmdeg, resw.tpmdeg = job.warp.tpmdeg; end % RD20261201
        if job.warp.denoise
            % RD20261110: The outputs and the seg8 file refer to the original
            % images, whereas the write step uses the denoised images in
            % memory, so that the bias corrected image can replace the
            % temporary file.
            res.image   = Vorg;
            res.denoise = 1;
            resw.image  = Vorg;
            for n=1:numel(Vorg)
                resw.image(n).dat   = single(spm_read_vols(obj.image(n)));
                resw.image(n).dt    = [spm_type('float32') 0];
                resw.image(n).pinfo = [1;0;0];
            end
        end

        if (job.warp.iqm || mcrmode) && isfield(res,'mg') && max(res.lkp)>=3 && numel(res.image)==1 % RD20261119
            Kb = max(res.lkp);
            [Ymi,Yci] = cat_spm_preproc_write8(resw,zeros(Kb,4),zeros(numel(res.image),2),[0 0],job.warp.mrf, ...
                job.warp.cleanup,job.warp.bb,job.warp.vox,[1 1 1 zeros(1,Kb-3)]);
            Pi = single(cat(4,Yci{1},Yci{2},Yci{3})); if max(Pi(:))>1.5, Pi = Pi/255; end
            vxi = sqrt(sum(res.image(1).mat(1:3,1:3).^2));
            [res.IQM,res.lIQM] = preproc_iqm(Ymi,Pi,vxi,single(spm_read_vols(Vorg(1))));
            clear Ymi Yci Pi
            if mcrmode
                par = job.warp.wpcorrpar;
                ex  = min(par(3),max(0,res.IQM.MCR - par(2)));
                res.wpraw = res.wp;
                res.wp(1) = res.wp(1) * exp(job.warp.wpcorr*par(1)*ex);
                res.wp    = res.wp/sum(res.wp);
                res.wpcorr = struct('mode','mcr','strength',job.warp.wpcorr,'par',par,'excess',ex);
                resw.wp   = res.wp;
            end
        end

        if ~isfield(job,'savemat') || job.savemat==1
            try
                [pth,nam] = fileparts(job.channel(1).vols{subj});
                save(fullfile(pth,[nam '_seg8.mat']),'-struct','res', spm_get_defaults('mat.format'));
            catch
            end
        end

        if iter==nit
            % Final iteration, so write out the required data.
            if isstruct(job.warp.pvm), resw.pvm = job.warp.pvm; end % RD20261127
            tmp1 = [cat(1,job.tissue(:).native) cat(1,job.tissue(:).warped)];
            tmp2 =  cat(1,job.channel(:).write);
            tmp3 = job.warp.write;
            if any(job.Yclsout) %% ADDED RD
              [vout.Ym,vout.Ycls] = cat_spm_preproc_write8(resw,tmp1,tmp2,tmp3,job.warp.mrf,job.warp.cleanup,job.warp.bb,job.warp.vox,job.Yclsout);
            else
              vout.Ym = cat_spm_preproc_write8(resw,tmp1,tmp2,tmp3,job.warp.mrf,job.warp.cleanup,job.warp.bb,job.warp.vox);
            end
            vout.res = res; %% ADDED RD
            if job.warp.intnorm && (~isfield(res,'mg') || max(res.lkp)<4)
                warning('cat_spm_preproc_run:intnorm',...
                    'No intensity normalization without Gaussians or with less than 4 classes.');
            elseif job.warp.intnorm % RD20261110
                for n=1:numel(Vorg)
                    [Yn,vout.res.intnorm(n)] = intensity_normalization(vout.Ym(:,:,:,n),res,n);
                    write_intnorm(Vorg,n,Yn);
                end
                clear Yn
            end
        else
            % Not the final iteration, so compute sufficient statistics for
            % re-estimating the template data.
            N    = numel(job.channel);
            K    = numel(job.tissue);
            % RD20261110: current API of spm_preproc_write8 (as spm_preproc_run)
            tmp1 = zeros(K,8);
            tmp1(:,8) = 1;
            [~,~,~,cls] = spm_preproc_write8(resw,tmp1,zeros(N,2),[0 0],job.warp.mrf,...
                                          job.warp.cleanup,job.warp.bb,job.warp.vox);
            M1  = cls{2};
            cls = cls{1};

            if subj==1
                % Sufficient statistics for possible generation of group-specific
                % template data.
                SS = zeros([size(cls{1}),numel(cls)],'single');
            end

            for k=1:K
                SS(:,:,:,k) = SS(:,:,:,k) + cls{k};
            end
        end

        if job.warp.denoise
            % RD20261110: remove the temporary denoised images that were not
            % replaced by the bias corrected images
            for n=1:numel(Pden)
                [pth,nam] = spm_fileparts(Vorg(n).fname);
                replaced  = iter==nit && job.channel(n).write(2) && strcmp(Pden{n},fullfile(pth,['m' nam '.nii']));
                if ~replaced && exist(Pden{n},'file')
                    delete(Pden{n});
                end
            end
        end
    end
    if iter<nit && nit>1
         % Treat the tissue probability maps as Dirichlet priors, and compute the 
         % MAP estimate of group tissue probability map using the sufficient
         % statistics.
         [x1,x2] = ndgrid(1:size(SS,1),1:size(SS,2));
         for i=1:size(SS,3)
             M  = orig_priors.M\M1;
             y1 = M(1,1)*x1 + M(1,2)*x2 + M(1,3)*i + M(1,4);
             y2 = M(2,1)*x1 + M(2,2)*x2 + M(2,3)*i + M(2,4);
             y3 = M(3,1)*x1 + M(3,2)*x2 + M(3,3)*i + M(3,4);
             b  = spm_sample_priors8(orig_priors,y1,y2,y3);
             msk = (y1<1) | (y1>orig_priors.V(1).dim(1)) | ...
                   (y2<1) | (y2>orig_priors.V(1).dim(2)) | ...
                   (y3<1) | (y3>orig_priors.V(1).dim(3));
             for k=1:K
                 bk      = b{k}*alpha;
                 bk(msk) = bk(msk)*0.01;
                 SS(:,:,i,k) = SS(:,:,i,k) + bk;
             end
         end
         save SS.mat SS M1
         tpm.M = M1;
         s     = sum(SS,4);
         for k=1:K
             tmp        = SS(:,:,:,k)./s;
             tpm.bg1(k) = mean(mean(tmp(:,:,1)));
             tpm.bg2(k) = mean(mean(tmp(:,:,end)));
             tpm.dat{k} = spm_bsplinc(log(tmp+tpm.tiny),[ones(1,3)*(tpm.deg-1)  0 0 0]);
         end
    end
end


%==========================================================================
function tpm = tpmdegree(tpm,deg)
% RD20261201: interpolating B-spline of degree deg of the log TPM.
% spm_load_priors8 stores degree 1 coefficients (= the log TPM values) and
% samples them with degree 2 (tpm.deg = 2), which smooths the TPM.  Sampling
% in the log domain keeps the probabilities positive (overshoots at edges are
% removed by the normalisation in spm_sample_priors8).
if ~deg || tpm.deg - 1 ~= 1, return; end
for k = 1:numel(tpm.dat)
    tpm.dat{k} = spm_bsplinc(tpm.dat{k},[deg deg deg 0 0 0]);
end
tpm.deg = deg;


%==========================================================================
% Image quality measures
%==========================================================================
function [IQM,lIQM] = preproc_iqm(Ym,P,vx,Yo,opt)
% RD20261119: Image quality measures of a segmented T1w image (job.warp.iqm,
% wpcorrmode 'mcr'; formerly cat_spm_preproc_iqm).
%
%  Ym  .. bias corrected image (3D)
%  P   .. tissue probabilities [x y z 3] of GM, WM, CSF (0..1)
%  vx  .. voxel size (mm)
%  Yo  .. original (not bias corrected) image for the bias measure (opt.)
%  opt .. options
%   .svd   .. 3x3x3 median filter before the motion band to suppress the
%             salt-and-pepper texture of small vessels (default 1)
%   .wmh   .. exclude GM-like (hypointense) WM areas, e.g. WMHs, from the
%             deep WM (default 1; detected on the smoothed median image)
%
%  All linear measures (IQM) are relative to the main (minimum) contrast
%  between the brain tissues C = min(|WM-GM|,|GM-CSF|) of the bias
%  corrected image, i.e. like the BWP noise levels (1 = one tissue step):
%   NSR  .. classic noise-to-signal ratio: noise / WM intensity
%   NCR  .. noise-to-contrast ratio: noise / C; noise = robust SD of the
%           high-frequency residual (< ~2 mm, Ym - G2) in the deep WM
%   ICR  .. inhomogeneity-to-contrast ratio: robust SD of the bias field
%           (Yo/Ym) in the brain * WM intensity / C (very low frequency)
%   MCR  .. motion-to-contrast ratio: robust SD of the mid-frequency band
%           (2-6 mm, G2 - G6 of the median filtered image) in the deep WM
%           without the part expected from white noise (leakage of the
%           high-frequency noise, estimated on a white-noise volume with
%           the same voxel size and filters) / C.  Motion artifacts
%           (ghosting, blurring) are mainly mid-frequent, thermal noise
%           high-frequent and the bias low-frequent.
%   ECR  .. edge-contrast ratio: median gradient (per mm) at the boundary
%           of the minimum-contrast tissue pair / C (higher = sharper)
%   eres .. effective resolution 1/ECR (mm, width of the tissue edge)
%  The log-scaled measures (lIQM, in dB) are the classic ratios:
%   SNR = 20*log10(WM/noise), CNR = 20*log10(C/noise),
%   CIR = 20*log10(C/bias), CMR = 20*log10(C/motion)
%  Deep WM: smoothed (FWHM 6 mm) WM mask (P > 0.5) > 0.98, i.e. ~3 mm from
%  GM/CSF (without WMHs).
if ~exist('opt','var'), opt = struct(); end
def.svd = 1; def.wmh = 1;
opt = cat_io_checkinopt(opt,def);
if ~exist('Yo','var'), Yo = []; end

Ym  = single(Ym); Ym(~isfinite(Ym)) = 0;
P   = single(P);
sm  = @(X,f) smo(X,f./vx);
rsd = @(X,M) 1.4826 * median(abs(X(M) - median(X(M))));

% tissue intensities (cores) and the minimum contrast
T = zeros(1,3);
for k = 1:3, M = P(:,:,:,k) > 0.95; if nnz(M) < 100, M = P(:,:,:,k) > 0.5; end; T(k) = median(Ym(M)); end
[C,cp] = min([abs(T(2)-T(1)) abs(T(1)-T(3))]);       % cp 1: GM/WM, 2: GM/CSF
C = max(C,eps);

% deep WM (without WMH)
Mwm = sm(single(P(:,:,:,2) > 0.5),6) > 0.98;
nwmh = 0;
Yd  = Ym;
if opt.svd, Yd = cat_vol_median3(Ym,Ym~=0,Ym~=0); end
if opt.wmh   % WMHs are larger GM-like areas -> detected on the smoothed median image (not single noisy voxels)
    Mh   = Mwm & sm(Yd,2) < T(2) - 0.5*abs(T(2)-T(1));
    nwmh = nnz(Mh) / max(1,nnz(Mwm));
    Mh   = smo(single(Mh),[1 1 1]) > 0.01;               % small dilation (voxel units)
    Mwm  = Mwm & ~Mh;
end
if nnz(Mwm) < 1000, Mwm = P(:,:,:,2) > 0.95; end

% noise (high band) and motion (mid band of the median filtered image)
G2  = sm(Ym,2);  hi  = rsd(Ym - G2,Mwm);
B   = sm(Yd,2) - sm(Yd,6); mid = rsd(B,Mwm);
k   = leakage(vx,opt.svd);
mot = sqrt(max(0,mid^2 - (k*hi)^2));

% bias
bias = NaN;
if ~isempty(Yo)
    Mb = sum(P,4) > 0.5 & Ym > 0 & isfinite(Yo);
    bf = single(Yo(Mb)) ./ Ym(Mb);
    bf = bf / median(bf);
    bias = 1.4826 * median(abs(bf - 1)) * T(2);
end

% edge contrast at the boundary of the minimum contrast pair
if cp == 1, Me = P(:,:,:,1) > 0.25 & P(:,:,:,2) > 0.25; else, Me = P(:,:,:,1) > 0.25 & P(:,:,:,3) > 0.25; end
[gx,gy,gz] = gradient(double(Yd)); g = sqrt((gx/vx(1)).^2 + (gy/vx(2)).^2 + (gz/vx(3)).^2);
ECR = median(g(Me)) / C;

IQM  = struct('NSR',hi/T(2),'NCR',hi/C,'ICR',bias/C,'MCR',mot/C,'ECR',ECR,'eres',1/ECR, ...
              'contrast',C,'contrastpair',cp,'T',T,'noise',hi,'mid',mid,'leak',k,'motion',mot,'bias',bias, ...
              'WMHfrac',nwmh,'nWM',nnz(Mwm));
db   = @(x) 20*log10(max(x,eps));
lIQM = struct('SNR',db(T(2)/hi),'CNR',db(C/hi),'CIR',db(C/bias),'CMR',min(80,db(C/max(mot,eps))));


%==========================================================================
function k = leakage(vx,svd)
% ratio mid/high band of white noise for this voxel size and pipeline
persistent cache
key = sprintf('%.3f_%.3f_%.3f_%d',vx,svd);
if isempty(cache), cache = containers.Map; end
if isKey(cache,key), k = cache(key); return; end
rs = RandStream('mt19937ar','Seed',20261119);
N  = single(randn(rs,[96 96 96]));
M  = false(size(N)); M(25:72,25:72,25:72) = true;
Nd = N; if svd, Nd = cat_vol_median3(N + 10,true(size(N)),true(size(N))) - 10; end
hi = rsdl(N - smo(N,2./vx),M);
mi = rsdl(smo(Nd,2./vx) - smo(Nd,6./vx),M);
k  = mi / hi;
cache(key) = k;


%==========================================================================
function s = rsdl(X,M)
s = 1.4826 * median(abs(X(M) - median(X(M))));


%==========================================================================
function S = smo(X,fwhm)
S = zeros(size(X),'single'); spm_smooth(single(X),S,fwhm);


%==========================================================================
% Parallel processing
%==========================================================================
function vout = run_parallel(job)
% RD20261109: Split the subjects into job.warp.nproc background processes
% by cat_parallelize (job.warp.pmethod 1, simple split) or cat_parallelize2
% (2, queue). All channels of a subject are one item of job.data, i.e.
% job.data(subj).vols{n} = job.channel(n).vols{subj} (see worker_job).
vout = vout_job(job);
if isfield(job,'iterations') && job.iterations>1
    % the group-specific TPM of the iterations needs all subjects
    warning('cat_spm_preproc_run:noParallel',...
        'No parallel processing with %d iterations, process the subjects here.',job.iterations);
    job.warp.nproc = 0;
    run_job(job,1);
    return
end
n        = numel(job.channel(1).vols);
job.data = struct('vols',cell(n,1));
for subj=1:n
    job.data(subj).vols = arrayfun(@(c) c.vols{subj},job.channel(:),'UniformOutput',false);
end
job.nproc = job.warp.nproc;
if isfield(job.warp,'pmethod') && job.warp.pmethod==1
    cat_parallelize(job,mfilename,'data');
else
    cat_parallelize2(job,mfilename,'data',struct('output',0));
end


function job = worker_job(job)
% RD20261109: Channels of the subjects of this process (see run_parallel).
if ~isfield(job,'data'), return; end
for n=1:numel(job.channel)
    job.channel(n).vols = arrayfun(@(d) d.vols{n},job.data(:),'UniformOutput',false);
end


%==========================================================================
% Denoising
%==========================================================================
function [V,P] = denoise_images(V0,write)
% RD20261110: SANLM denoising (job.warp.denoise) of each channel in the
% temporary file m*.nii (float), which is later replaced by the bias
% corrected image (or deleted). Zeros and non-finite values are kept, as
% they are masked in the segmentation. Channels of the same (4D) file are
% written as volumes of one file in the order of the channels, as the bias
% corrected image in cat_spm_preproc_write8. If not all channels of a file
% write the bias corrected image, the temporary file gets the suffix
% _denoised to keep existing files.
% The adaptive filter of the CAT preprocessing is used (cat_vol_sanlm with
% NCstr -Inf, "medium"), which limits the filtering in regions with low
% variance. The full SANLM filter (cat_sanlm) removed nearly all noise in
% the background, what troubled the Gaussian mixture (e.g. the bone class
% took the brain of infants or BWP lost WM in SPM).
P   = cell(numel(V0),1);
fn  = {V0.fname};
for n=1:numel(V0)
    [pth,nam] = spm_fileparts(V0(n).fname);
    same      = find(strcmp(fn,V0(n).fname));
    if all(write(same,2))
        P{n}  = fullfile(pth,['m' nam '.nii']);
    else
        P{n}  = fullfile(pth,['m' nam '_denoised.nii']);
    end
    if n==same(1)
        % one (4D) file for all channels of the same input file
        nv            = numel(same);
        Nd            = nifti;
        Nd.dat        = file_array(P{n},[V0(n).dim(1:3) nv*ones(1,nv>1)], ...
                          [spm_type('float32') spm_platform('bigend')],0,1,0);
        Nd.mat        = V0(n).mat;
        Nd.mat0       = V0(n).mat;
        Nd.descrip    = 'SANLM denoised (temporary)';
        create(Nd);
    else
        Nd            = nifti(P{n});
    end
    Y0        = single(spm_read_vols(V0(n)));
    msk       = Y0==0 | ~isfinite(Y0);
    Y         = Y0; Y(msk) = 0;
    Y         = cat_vol_sanlm(struct('NCstr',-Inf,'verb',0),V0(n),1,Y);
    Y(msk)    = Y0(msk);
    Nd.dat(:,:,:,find(same==n)) = Y;
    P{n}      = sprintf('%s,%d',P{n},find(same==n));
end
V = spm_vol(char(P));
P = cellfun(@(p) spm_file(p,'number',''),P,'UniformOutput',false);


%==========================================================================
% Intensity normalization
%==========================================================================
function [Yn,T] = intensity_normalization(Ym,res,n)
% RD20261110: Intensity normalization of the bias corrected image Ym of the
% channel n (job.warp.intnorm) by the SPM tissue means res.mn (mixing
% weighted for classes with more than one Gaussian), so that the contrast
% between the background and the brain tissues is about 1/3, i.e. the BG at
% 0 and the brain tissues (CSF, GM, WM) ordered by intensity at 1/3, 2/3,
% and 1 (e.g. in T1w 0:1/3:1 for BG,CSF,GM,WM). The intensities are linearly
% scaled (BG 0, brightest brain tissue 1) and mapped by a monotone cubic
% interpolation (pchip) of these 4 anchors, with a linear extension below
% the BG and a smooth saturation (tanh, with the same slope at the anchor)
% above the brightest tissue to at most 1.5, what limits the changes in the
% head (e.g. fat in T1w).
% The classes are the SPM TPM order (1 GM, 2 WM, 3 CSF, last BG).
lkp = res.lkp;
mg  = res.mg(:)';
Kb  = max(lkp);
cls = [Kb 3 1 2]; % BG CSF GM WM
mn  = zeros(1,numel(cls));
for ci=1:numel(cls)
    k      = lkp==cls(ci);
    mn(ci) = sum(mg(k).*res.mn(n,k)) / sum(mg(k));
end
if max(mn(2:4)) <= mn(1)
    % e.g. a BG class that models other tissue in skull-stripped images
    warning('cat_spm_preproc_run:intnormBG',...
        'BG intensity above the brain tissues, BG is set to 0 for the intensity normalization.');
    mn(1) = 0;
end
x  = (mn - mn(1)) / (max(mn(2:4)) - mn(1)); % BG 0, brightest tissue 1
xa = [0 sort(x(2:4))];                      % anchors by intensity
for i=2:4, xa(i) = max(xa(i),xa(i-1) + 1e-3); end
ya = (0:3)/3;
pp = pchip(xa,ya);
d  = 1e-3;
s0 = ppval(pp,d) / d;                       % slope at the BG
s1 = (ya(4) - ppval(pp,xa(4)-d)) / d;       % slope at the brightest tissue
b  = 0.5;                                   % maximum above the brightest tissue
Ys = (Ym - mn(1)) / (max(mn(2:4)) - mn(1));
Yn = ppval(pp,min(max(Ys,0),xa(4)));
lo = Ys<0;
hi = Ys>xa(4);
Yn(lo) = s0 * Ys(lo);
Yn(hi) = 1 + b * tanh(s1 * (Ys(hi) - xa(4)) / b);
Yn = single(Yn);
T  = struct('classes',cls,'mn',mn,'x',x,'anchors',[xa;ya],'slopes',[s0 s1],'b',b);


function write_intnorm(V0,n,Yn)
% RD20261110: intensity normalized bias corrected image nm*.nii (channels of
% the same (4D) file as volumes of one file in the order of the channels as
% in cat_spm_preproc_write8)
[pth,nam] = spm_fileparts(V0(n).fname);
P         = fullfile(pth,['nm' nam '.nii']);
same      = find(strcmp({V0.fname},V0(n).fname));
if n==same(1)
    nv         = numel(same);
    Nn         = nifti;
    Nn.dat     = file_array(P,[V0(n).dim(1:3) nv*ones(1,nv>1)], ...
                   [spm_type('float32') spm_platform('bigend')],0,1,0);
    Nn.mat     = V0(n).mat;
    Nn.mat0    = V0(n).mat;
    Nn.descrip = 'Bias corrected and intensity normalized';
    create(Nn);
else
    Nn         = nifti(P);
end
Nn.dat(:,:,:,find(same==n)) = Yn;


%==========================================================================
% Refined affine registration
%==========================================================================
function Affine = run_affine_refined(im,job,tpm)
% RD20261109: Initial affine registration of the CAT processing
% (job.warp.refined>0) as in CAT/spm_preproc_run. The registration uses a
% log-scaled image in memory (robust to the intensity range, noise, and
% artifacts) and three starts: the centre of mass of the head, the centre
% of the field of view, and the origin of the header.
% RD20261110: Each start is the prior of the affine setting (affreg, e.g.
% the mean MNI zooms) and additionally scaled by 1.3 to handle children
% (smaller heads), and the best start is selected by the log-likelihood.
% The centre of mass is placed at the reference of cat_vol_set_com.
% cat_spm_maff8 smoothes the class histograms with 3.5% of the intensity
% range (spm_maff8 1.6%), as the narrow histograms of low-noise (e.g.
% denoised) images gave wrong scalings (e.g. det 1.8 vs. 2.6 in a 1-year-old
% child, 1.06 vs. 1.2 in an adult), whereas 7% failed in other scans.
fwhm   = job.warp.fwhm;
affreg = job.warp.affreg;
scales = [1 1.3];
hfwhm  = 3.5;

Y  = single(spm_read_vols(im));
Yv = Y(Y~=0 & isfinite(Y)); % RD20261110: without zeros (e.g. skull-stripped or padded images)
p  = [cat_stat_prctile(Yv,2) cat_stat_prctile(Yv,90)]; clear Yv
Y  = Y - (p(2) - p(1)) * .15; % get rid of noise & artifacts
Y  = Y ./ (p(2) - (p(2) - p(1)) * .15);
Y  = max(0,min(1.5,log10(max(0,Y) * 9 + 1)));
Y(~isfinite(Y)) = 0;
Vlog       = im;
Vlog.dat   = Y;
Vlog.dt    = [spm_type('float32') 0];
Vlog.pinfo = [1;0;0];
clear Y

% prior of the affine setting and centre of mass of the head (cat_vol_set_com
% returns the translation com - comref)
Aprior = P2M([zeros(6,1); spm_affine_priors(affreg)]);
comref = [0; -20; -15];
evalc('Acom = cat_vol_set_com(Vlog)');
com    = Acom(1:3,4) + comref; %#ok<NODEF>

% centre of the field of view
Vfov            = Vlog;
M               = Vfov.mat;
c               = (Vfov.dim+1)/2;
Vfov.mat(1:3,4) = -M(1:3,1:3)*c(:);

Affine = eye(4); llmax = -Inf;
for si=1:numel(scales)
    A0 = diag([scales(si)*[1 1 1] 1]) * Aprior;

    % Run using the centre of mass of the head
    A        = A0; A(1:3,4) = comref - A(1:3,1:3)*com;
    [A,ll]   = cat_spm_maff8(Vlog,6,(fwhm+1)*16,tpm,A,affreg,20,hfwhm); % Closer to rigid
    if ll>llmax, Affine = A; llmax = ll; end

    % Run using origin at centre of the field of view
    [A,ll]   = cat_spm_maff8(Vfov,6,(fwhm+1)*16,tpm,A0,affreg,20,hfwhm); % Closer to rigid
    A        = A*(Vfov.mat/M);
    if ll>llmax, Affine = A; llmax = ll; end

    % Run using the origin from the header
    [A,ll]   = cat_spm_maff8(Vlog,6,(fwhm+1)*16,tpm,A0,affreg,20,hfwhm); % Closer to rigid
    if ll>llmax, Affine = A; llmax = ll; end
end


function M = P2M(P)
% Polar decomposition parameterisation of affine transform (spm_maff8)
D      = P(1:3);
D      = D(:);
ind    = [2 3 6];
T      = zeros(3);
T(ind) = -P(4:6);
R      = expm(T-T');
ind    = [1 2 3 5 6 9];
T      = zeros(3);
T(ind) = P(7:12);
V      = expm(T+T'-diag(diag(T)));
M      = [V*R D ; 0 0 0 1];


%==========================================================================
% Check
%==========================================================================
function msg = check_job(job)
msg = {};
if numel(job.channel) >1
    k = numel(job.channel(1).vols);
    for i=2:numel(job.channel)
        if numel(job.channel(i).vols)~=k
            msg = {['Incompatible number of images in channel ' num2str(i)]};
            break
        end
    end
elseif numel(job.channel)==0
    msg = {'No data'};
end


%==========================================================================
% Vout
%==========================================================================
function vout = vout_job(job)

n     = numel(job.channel(1).vols);
parts = cell(n,4);

channel = struct('biasfield',{},'biascorr',{});
for i=1:numel(job.channel)
    for j=1:n,
        [parts{j,:}] = spm_fileparts(job.channel(i).vols{j});
    end
    if job.channel(i).write(1)
        channel(i).biasfield = cell(n,1);
        for j=1:n
            channel(i).biasfield{j} = fullfile(parts{j,1},['BiasField_',parts{j,2},'.nii']);
        end
    end
    if job.channel(i).write(2)
        channel(i).biascorr = cell(n,1);
        for j=1:n
            channel(i).biascorr{j} = fullfile(parts{j,1},['m',parts{j,2},'.nii']);
        end
    end
end

for j=1:n
    [parts{j,:}] = spm_fileparts(job.channel(1).vols{j});
end
param = cell(n,1);
for j=1:n
    param{j} = fullfile(parts{j,1},[parts{j,2},'_seg8.mat']);
end

tiss = struct('c',{},'rc',{},'wc',{},'mwc',{});
for i=1:numel(job.tissue)
    if job.tissue(i).native(1)
        tiss(i).c = cell(n,1);
        for j=1:n
            tiss(i).c{j} = fullfile(parts{j,1},['c',num2str(i),parts{j,2},'.nii']);
        end
    end
    if job.tissue(i).native(2)
        tiss(i).rc = cell(n,1);
        for j=1:n
            tiss(i).rc{j} = fullfile(parts{j,1},['rc',num2str(i),parts{j,2},'.nii']);
        end
    end
    if job.tissue(i).warped(1)
        tiss(i).wc = cell(n,1);
        for j=1:n
            tiss(i).wc{j} = fullfile(parts{j,1},['wc',num2str(i),parts{j,2},'.nii']);
        end
    end
    if job.tissue(i).warped(2)
        tiss(i).mwc = cell(n,1);
        for j=1:n
            tiss(i).mwc{j} = fullfile(parts{j,1},['mwc',num2str(i),parts{j,2},'.nii']);
        end
    end
end

if job.warp.write(1)
    invdef = cell(n,1);
    for j=1:n
        invdef{j} = fullfile(parts{j,1},['iy_',parts{j,2},'.nii']);
    end
else
    invdef = {};
end

if job.warp.write(2)
    fordef = cell(n,1);
    for j=1:n
        fordef{j} = fullfile(parts{j,1},['y_',parts{j,2},'.nii']);
    end
else
    fordef = {};
end

vout  = struct('channel',channel,'tiss',tiss,'param',{param},'invdef',{invdef},'fordef',{fordef});


%==========================================================================
% Vfiles
%==========================================================================
function vf = vfiles_job(job)
vout = vout_job(job);
vf   = vout.param;
if ~isempty(vout.invdef), vf = {vf{:}, vout.invdef{:}}; end
if ~isempty(vout.fordef), vf = {vf{:}, vout.fordef{:}}; end
for i=1:numel(vout.channel)
    if ~isempty(vout.channel(i).biasfield), vf = {vf{:}, vout.channel(i).biasfield{:}}; end
    if ~isempty(vout.channel(i).biascorr),  vf = {vf{:}, vout.channel(i).biascorr{:}};  end
end

for i=1:numel(vout.tiss)
    if ~isempty(vout.tiss(i).c),   vf = {vf{:}, vout.tiss(i).c{:}};   end
    if ~isempty(vout.tiss(i).rc),  vf = {vf{:}, vout.tiss(i).rc{:}};  end
    if ~isempty(vout.tiss(i).wc),  vf = {vf{:}, vout.tiss(i).wc{:}};  end
    if ~isempty(vout.tiss(i).mwc), vf = {vf{:}, vout.tiss(i).mwc{:}}; end
end
vf = reshape(vf,numel(vf),1);

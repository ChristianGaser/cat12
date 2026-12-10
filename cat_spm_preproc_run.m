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
% job.iterations
% job.alpha
%
% See the batch interface for a description of the fields.
%
% See also spm_preproc8.m amd spm_preproc_write8.m
%__________________________________________________________________________
%
% CAT version of spm_preproc_run (SPM 2022 layout, RD20261204) with
% cat_spm_preproc8 and cat_spm_preproc_write8.  Missing CAT fields get the
% default of the processing level job.warp.CAT:
%  job.warp.CAT       .. 0 - original SPM, 1 - CAT legacy (default, internal
%                        CAT calls), 2 - CAT-SPM
%  job.channel(n).write .. [field corrected] as SPM, plus the intensity
%                        normalized bias corrected image [.. native warped]
%                        (nm*.nii, wnm*.nii, see cat_spm_preproc_write8)
%  job.warp.mrf       .. MRF weight as SPM; Inf - noise adaptive (CAT-SPM 
%                        default)
%  job.warp.cleanup   .. 0-2 as SPM; 3 - light + brain-specific cleanup
%                        (CAT-SPM default)
%  job.warp.samp      .. sampling distance (mm); a vector (e.g. [6 3]) runs
%                        the estimation from coarse to fine
%  job.warp.denoise   .. denoising of the input of the segmentation: 0 - 
%                        none, 1 - SANLM, 2 - ORNLM (CAT-SPM default); 
%                        the outputs refer to the original image
%  job.warp.noise     .. minimum noise level of the estimation (expert; NaN 
%                        - default of the level, see cat_spm_preproc8)
%  job.warp.pvm       .. partial volume model of the write step (0/1, or a
%                        struct with options, see cat_spm_preproc_write8)
%  job.warp.c0        .. write the brain label map c0*.nii (CSF=1, GM=2, WM=3)
%  job.warp.nproc     .. number of background processes (0 - this process)
%  job.warp.pmethod   .. cat_parallelize (1) or cat_parallelize2 (2, default)
%  job.popts          .. options of cat_parallelize2, e.g. workdir,
%                        gunzipin, gzipout (default: none, see there)
%  test options (no GUI):
%  job.warp.maffweight .. class weights of the affine registration 
%                        (cat_spm_maff8; CAT-SPM default 1, otherwise 0)
%  job.warp.maffbias  .. temporary bias correction for the affine
%                        registration: the fine steps are repeated on the
%                        image corrected by the bias field of a quick
%                        unified segmentation (samp 6); CAT-SPM default 1
%                        (RD20261206), otherwise 0
%  job.warp.bbox      .. estimation only within the TPM box plus a margin in
%                        mm (cat_spm_preproc8; CAT-SPM default 0, otherwise
%                        NaN = off)
%  job.warp.regsched  .. warping regularisation schedule 'spm' or 'cat'
%  job.tol, job.Yclsout .. tolerance, classes in memory (internal CAT calls)
% CAT-SPM also estimates image quality measures (res.IQM, res.lIQM, see
% preproc_iqm).  vout.Ym, vout.Ycls, and vout.res are the bias corrected
% images, classes, and seg8 structure of the last subject in memory.
% [cls,rc,wc,mwc,Ym,y,res] = cat_spm_preproc_run(job,'inmem') .. one subject
% without files and denoising (outputs of cat_spm_preproc_write8 + res)
%__________________________________________________________________________

% John Ashburner
% Copyright (C) 2008-2022 Wellcome Centre for Human Neuroimaging
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$


if nargin == 1, action = 'run'; end
verb = nargin == 1; % CAT: batch call (internal calls give the action and are quiet)
if ~isfield(job,'Yclsout'), job.Yclsout = repmat(~(nargout==0 || verb),1,numel(job.tissue)); end % CAT

switch lower(action)
    case 'run'
        if verb, spm('FnBanner',mfilename); end
        varargout{1} = run_job(job,verb);
        if verb, fprintf('%-40s: %30s\n','Completed',spm('time')); end %-#
    case 'check'
        varargout{1} = check_job(job);
    case 'vfiles'
        varargout{1} = vfiles_job(job);
    case 'vout'
        varargout{1} = vout_job(job);
    case 'inmem'
        [varargout{1:nargout}] = run_inmem(job);
    case 'affine' % CAT: only the initial affine registration (e.g. cat_vol_savg, RD20261208)
        varargout{1} = run_affine_only(job);
    otherwise
        error('Unknown argument ("%s").', action);
end


%==========================================================================
% Run
%==========================================================================
function vout = run_job(job,verb)
if isfield(job,'process_index'), job = worker_job(job); end % CAT: subjects of this process
vout = vout_job(job);
if isfield(job.warp,'nproc') && job.warp.nproc>0 && ~isfield(job,'process_index') && run_parallel(job), return; end % CAT
mem  = run_seg_multi(job,verb);
for fn = fieldnames(mem)', vout.(fn{1}) = mem.(fn{1}); end % CAT: in memory outputs

%==========================================================================
% Actually Run
%==========================================================================
function mem = run_seg_multi(job,verb)
if nargin<2, verb = 0; end
tpm = strvcat(cat(1,job.tissue(:).tpm));
tpm = spm_load_priors8(tpm);
job = add_missing(job);
nit = job.iterations;
if nit > 1, orig_priors = tpm; end
mem = struct(); % CAT: in memory outputs of the last subject
chw = cell2mat(arrayfun(@(c) [c.write(:)' zeros(1,4-numel(c.write))],job.channel(:),'UniformOutput',false)); % CAT: 4 columns
warning('off','MATLAB:RandStream:ActivatingLegacyGenerators')

for iter=1:nit
    for subj=1:numel(job.channel(1).vols)
        if verb, fprintf('Segment %s\n',job.channel(1).vols{subj}); end % CAT: also the subject detection of cat_parallelize

        obj = job2obj(job,tpm,subj); 

        % CAT: denoising of the input of the estimation (temporary files m*.nii)
        Vorg = obj.image;
        if job.warp.denoise
            [obj.image,Pden,dinfo] = denoise_images(obj.image,chw(:,2),job.warp.denoise);
        end

        if iter==1
            % Initial affine registration.
            obj.Affine = run_affine(obj.image(1),job,tpm);
        else
            % Load results from previous iteration for use with next round of
            % iterations, with the new group-specific tissue probability map.
            [pth,nam]  = fileparts(job.channel(1).vols{subj});
            res        = load(fullfile(pth,[nam '_seg8.mat']));
            obj.Affine = res.Affine;
            obj.Twarp  = res.Twarp;
            obj.Tbias  = res.Tbias;
            if ~isempty(obj.lkp)
                obj.mg = res.mg;
                obj.mn = res.mn;
                obj.vr = res.vr;
            end
        end
 
        % in case masking is needed (e.g. CFM for lesions)
        if isfield(job,'msk')
            obj.msk = job.msk ;
        end

        res = run_estimate(obj,job.warp.samp); % CAT

        % CAT: the outputs and the seg8 file refer to the original images,
        % whereas the write step uses the denoised images in memory, so that
        % the bias corrected image can replace the temporary file
        resw = res;
        if job.warp.denoise
            res.image   = Vorg;
            res.denoise = dinfo;
            resw        = res;
            for n=1:numel(Vorg)
                resw.image(n).dat   = single(spm_read_vols(obj.image(n)));
                resw.image(n).dt    = [spm_type('float32') 0];
                resw.image(n).pinfo = [1;0;0];
            end
        end
        resw.pvm = job.warp.pvm; % CAT
        resw.c0  = job.warp.c0;

        if ~isfield(job,'savemat') || job.savemat==1
            try
                [pth,nam] = fileparts(job.channel(1).vols{subj});
                save(fullfile(pth,[nam '_seg8.mat']),'-struct','res', spm_get_defaults('mat.format'));
            catch
            end
        end

        if iter==nit
            % Final iteration, so write out the required data.
            % CAT: classes in memory (job.Yclsout and GM/WM/CSF for the IQM of CAT-SPM)
            K     = numel(job.tissue);
            doiqm = job.warp.CAT==2 && isfield(res,'mg') && max(res.lkp)>=3 && numel(res.image)==1;
            tmp1 = [cat(1,job.tissue(:).native) cat(1,job.tissue(:).warped) (job.Yclsout(:)>0 | (doiqm & (1:K)'<=3)) zeros(K,3)];
            tmp2 =  chw;
            tmp3 = job.warp.write;
            [cls,~,~,~,mem.Ym] = cat_spm_preproc_write8(resw,tmp1,tmp2,tmp3,job.warp.mrf,job.warp.cleanup,job.warp.bb,job.warp.vox);
            cls = cls{1};
            if doiqm
                % CAT-SPM: image quality measures of the bias corrected image and the final classes
                [res.IQM,res.lIQM] = preproc_iqm(mem.Ym(:,:,:,1),single(cat(4,cls{1:3}))/255, ...
                    sqrt(sum(res.image(1).mat(1:3,1:3).^2)),single(spm_read_vols(Vorg(1))));
                if ~isfield(job,'savemat') || job.savemat==1
                    iq = struct('IQM',res.IQM,'lIQM',res.lIQM); %#ok<NASGU>
                    try, save(fullfile(pth,[nam '_seg8.mat']),'-struct','iq','-append'); catch, end
                end
            end
            if any(job.Yclsout), cls(~job.Yclsout(:)') = {[]}; mem.Ycls = cls; end
            mem.res = res;
            clear cls
        else
            % Not the final iteration, so compute sufficient statistics for
            % re-estimating the template data.
            N    = numel(job.channel);
            K    = numel(job.tissue);
            tmp1 = zeros(K,8);
            tmp1(:,8) = 1;
            [uu1,uu2,uu3,cls] = cat_spm_preproc_write8(resw,tmp1,zeros(N,2),[0 0],job.warp.mrf,...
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
            % CAT: remove the temporary denoised images that were not
            % replaced by the bias corrected images
            for n=1:numel(Pden)
                [pth1,nam1] = spm_fileparts(Vorg(n).fname);
                replaced    = iter==nit && chw(n,2) && strcmp(Pden{n},fullfile(pth1,['m' nam1 '.nii']));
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
                 bk      = b{k}*job.alpha;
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
% Run in memory for a single subject
%==========================================================================
function [varargout] = run_inmem(job)
tpm = strvcat(cat(1,job.tissue(:).tpm));
tpm = spm_load_priors8(tpm);
job = add_missing(job);

if (numel(job.channel(1).vols)>1), error('This option only does one subject at a time.'); end

obj        = job2obj(job,tpm,1);
obj.Affine = run_affine(obj.image(1),job,tpm);
res        = run_estimate(obj,job.warp.samp); % CAT

tmp1 = [false(numel(job.tissue),4) cat(1,job.tissue(:).native) cat(1,job.tissue(:).warped)];
tmp2 =  false(numel(job.channel),2);
tmp3 = [false false];
res.pvm = job.warp.pvm; % CAT (no files, i.e. no c0)
out  = cell(1,6);
[out{1:max(1,min(nargout,6))}] = cat_spm_preproc_write8(res,tmp1,tmp2,tmp3,job.warp.mrf,job.warp.cleanup,job.warp.bb,job.warp.vox);
varargout = [out(1:min(nargout,6)) {rmfield(res,'pvm')}]; % CAT: res as 7th output
varargout = varargout(1:max(1,nargout));



function job = add_missing(job)
if ~isfield(job,'iterations'),   job.iterations   =  1; end % CAT: SPM set job.niterations, but read job.iterations
if ~isfield(job,'alpha'),        job.alpha        = 12; end
if ~isfield(job.warp,'fwhm'),    job.warp.fwhm    =  1; end
if ~isfield(job.warp,'bb'),      job.warp.bb      =  NaN(2,3); end
if ~isfield(job.warp,'vox'),     job.warp.vox     =  NaN; end
% CAT: processing level and the defaults of CAT-SPM (RD20261204)
if ~isfield(job.warp,'CAT'),     job.warp.CAT     =  1; end % internal CAT calls
if job.warp.CAT==2
    if ~isfield(job.warp,'cleanup'),    job.warp.cleanup    =  3;  end % light + brain-specific cleanup
    if ~isfield(job.warp,'mrf'),        job.warp.mrf        = Inf; end % noise adaptive MRF
    if ~isfield(job.warp,'denoise'),    job.warp.denoise    =  2;  end % ORNLM
    if ~isfield(job.warp,'maffweight'), job.warp.maffweight =  1;  end % class-weighted affine registration
    if ~isfield(job.warp,'maffbias'),   job.warp.maffbias   =  1;  end % temporary bias correction of the affine (RD20261206)
    if ~isfield(job.warp,'bbox'),       job.warp.bbox       =  0;  end % estimation within the TPM box
end
if ~isfield(job.warp,'cleanup'), job.warp.cleanup =  0; end
if ~isfield(job.warp,'mrf'),     job.warp.mrf     =  0; end
if ~isfield(job.warp,'denoise'),    job.warp.denoise    =   0; end % CAT
if ~isfield(job.warp,'maffweight'), job.warp.maffweight =   0; end
if ~isfield(job.warp,'maffbias'),   job.warp.maffbias   =   0; end
if ~isfield(job.warp,'bbox'),       job.warp.bbox       = NaN; end
if ~isfield(job.warp,'noise'),      job.warp.noise      = NaN; end % default of the level (cat_spm_preproc8)
if ~isfield(job.warp,'pvm'),        job.warp.pvm        =   0; end
if ~isfield(job.warp,'c0'),         job.warp.c0         =   0; end


function obj = job2obj(job,tpm,subj)
if nargin<3, subj=1; end
images = cell(numel(job.channel),1);
for n=1:numel(job.channel)
    images{n} = job.channel(n).vols{subj};
end
obj.image    = spm_vol(char(images));
spm_check_orientations(obj.image);
obj.fwhm     = job.warp.fwhm;
obj.biasreg  = cat(1,job.channel(:).biasreg);
obj.biasfwhm = cat(1,job.channel(:).biasfwhm);
obj.tpm      = tpm;
obj.lkp      = [];
if all(isfinite(cat(1,job.tissue.ngaus)))
    for k=1:numel(job.tissue)
        obj.lkp = [obj.lkp ones(1,job.tissue(k).ngaus)*k];
    end
end
obj.reg      = job.warp.reg;
obj.samp     = job.warp.samp(end); % CAT: finest level of the multi-resolution estimation
% CAT: processing level and options of cat_spm_preproc8
obj.CAT      = job.warp.CAT;
obj.noise    = job.warp.noise;
obj.bbox     = job.warp.bbox;
if isfield(job.warp,'regsched'), obj.regsched = job.warp.regsched; end
if isfield(job,'tol'),           obj.tol      = job.tol;           end


function res = run_estimate(obj,samp)
% CAT: cat_spm_preproc8, with a vector samp from coarse to fine, where each
% level is initialized by the previous one (RD20261119)
for li = 1:numel(samp)
    objl = obj; objl.samp = samp(li);
    if li>1
        objl.Affine = res.Affine; objl.Twarp = res.Twarp; objl.Twarpsk = res.sk; objl.Tbias = res.Tbias;
        if isfield(res,'mg'), objl.lkp = res.lkp; objl.mg = res.mg; objl.mn = res.mn; objl.vr = res.vr; end
        objl.wp = res.wp;
    end
    res = cat_spm_preproc8(objl);
end


function Affine = run_affine(im,job,tpm)
Affine  = eye(4);
fwhm    = job.warp.fwhm;
affreg  = job.warp.affreg;
samp    = job.warp.samp(end); % CAT: finest level
maffw   = job.warp.maffweight; % CAT: class weights (cat_spm_maff8)

if ~isempty(affreg)
    if isfield(job.warp,'Affine')
        Affine = job.warp.Affine;
    else
        % Sometimes the image origins are poorly specified, in which case it might be worth trying
        % the centre of the field of view instead. The idea here is to run a coarse registration
        % using two sets of starting estimates, and pick the one producing the better objective function.

        % Run using origin at centre of the field of view
       %im1            = obj.image(1);
        im1            = im;
        M              = im1.mat;
        c              = (im1.dim+1)/2;
        im1.mat(1:3,4) = -M(1:3,1:3)*c(:);
        [Affine1,ll1]  = spm_maff8(im1,8,(fwhm+1)*16,tpm,[],affreg); % Closer to rigid
        Affine1        = Affine1*(im1.mat/M);

        % Run using the origin from the header
        im1            = im;
        [Affine2,ll2]  = spm_maff8(im1,8,(fwhm+1)*16,tpm,[],affreg); % Closer to rigid

        % Pick the result with the best fit and use as starting estimate
        if ll1>ll2
            Affine  = Affine1;
        else
            Affine  = Affine2;
        end
    end
    Affine = fine_affine(im,samp,fwhm,tpm,Affine,affreg,maffw);

    % CAT: temporary bias correction (job.warp.maffbias, RD20261205): the
    % bias field of the inhomogeneous image biases the intensity model of
    % the registration, which caused small offsets (about 1 mm, 1 degree)
    % between scans of the same subject (ONharmony scanner test)
    if isfield(job.warp,'maffbias') && job.warp.maffbias
        try
            imc    = affine_biascorr(im,job,tpm,Affine);
            Affine = fine_affine(imc,samp,fwhm,tpm,Affine,affreg,maffw);
            delete(imc.fname); rmdir(fileparts(imc.fname));
        catch e % e.g. "Matrix must be positive definite" in spm_preproc8 (RD20261207)
            fprintf('  maffbias failed (%s) - affine without temporary bias correction\n',e.message);
        end
    end
end


function Affine = run_affine_only(job)
% CAT (RD20261208): affine registration (run_affine with the options of the
% job, e.g. maffweight and maffbias of CAT-SPM) of the first channel of each
% subject without segmentation; returns a cell of 4x4 matrices that map the
% world space of the image to MNI space (e.g. for cat_vol_savg)
tpm    = spm_load_priors8(strvcat(cat(1,job.tissue(:).tpm))); %#ok<DSTRVCT>
job    = add_missing(job);
Affine = cell(numel(job.channel(1).vols),1);
warning('off','MATLAB:RandStream:ActivatingLegacyGenerators')
for subj = 1:numel(job.channel(1).vols)
    obj          = job2obj(job,tpm,subj);
    Affine{subj} = run_affine(obj.image(1),job,tpm);
end


function Affine = fine_affine(im,samp,fwhm,tpm,Affine,affreg,maffw)
% fine affine registration of run_affine (CAT: optional class weights)
if isempty(maffw) || isequal(maffw,0)
    Affine = spm_maff8(im,samp,(fwhm+1)*16,tpm,Affine,affreg); % Closer to rigid
    Affine = spm_maff8(im,samp, fwhm,      tpm,Affine,affreg);
else % CAT: class-weighted refinement (the initial search is unweighted)
    Affine = cat_spm_maff8(im,samp,(fwhm+1)*16,tpm,Affine,affreg,[],maffw); % Closer to rigid
    Affine = cat_spm_maff8(im,samp, fwhm,      tpm,Affine,affreg,[],maffw);
end


function imc = affine_biascorr(im,job,tpm,Affine)
% CAT (RD20261205): image im corrected by the bias field of a quick unified
% segmentation (spm_preproc8, samp 6, bias and warping settings of the job)
% in a temporary file (float)
ng = cat(1,job.tissue(:).ngaus);
if all(isfinite(ng)), lkp = repelem(1:numel(ng),ng(:)'); else, lkp = 1:numel(job.tissue); end
obj = struct('image',im,'fwhm',0,'biasreg',job.channel(1).biasreg,'biasfwhm',job.channel(1).biasfwhm, ...
    'tpm',tpm,'lkp',lkp,'reg',job.warp.reg,'samp',max(6,job.warp.samp(end)),'Affine',Affine);
res = spm_preproc8(obj);
d   = im.dim;
T   = res.Tbias{1};
B1  = spm_dctmtx(d(1),size(T,1));
B2  = spm_dctmtx(d(2),size(T,2));
B3  = spm_dctmtx(d(3),size(T,3));
Y   = single(spm_read_vols(im));
for z=1:d(3)
    t1 = reshape(reshape(T,size(T,1)*size(T,2),size(T,3))*B3(z,:)',size(T,1),size(T,2));
    Y(:,:,z) = Y(:,:,z).*single(exp(B1*t1*B2'));
end
pth       = tempname; mkdir(pth);
imc       = im;
imc.fname = fullfile(pth,'maffbias.nii');
imc.n     = [1 1];
imc.dt    = [spm_type('float32') spm_platform('bigend')];
imc.pinfo = [1;0;0];
imc       = spm_write_vol(imc,Y);

%==========================================================================
% Image quality measures
%==========================================================================
function [IQM,lIQM] = preproc_iqm(Ym,P,vx,Yo,opt)
% RD20261119: Image quality measures of a segmented T1w image (CAT-SPM;
% formerly cat_spm_preproc_iqm).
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
function done = run_parallel(job)
% CAT (RD20261109): Split the subjects into job.warp.nproc background
% processes by cat_parallelize (job.warp.pmethod 1, simple split) or
% cat_parallelize2 (2, queue). All channels of a subject are one item of
% job.data, i.e. job.data(subj).vols{n} = job.channel(n).vols{subj} (see
% worker_job). Not with iterations (the group-specific TPM needs all
% subjects), done = false.
done = ~isfield(job,'iterations') || job.iterations<=1;
if ~done
    warning('cat_spm_preproc_run:noParallel',...
        'No parallel processing with %d iterations, process the subjects here.',job.iterations);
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
% CAT (RD20261109): Channels of the subjects of this process (see run_parallel).
if ~isfield(job,'data'), return; end
for n=1:numel(job.channel)
    job.channel(n).vols = arrayfun(@(d) d.vols{n},job.data(:),'UniformOutput',false);
end


%==========================================================================
% Denoising
%==========================================================================
function [V,P,info] = denoise_images(V0,writec,method)
% CAT (RD20261110/RD20261204): Denoising (job.warp.denoise) of each channel
% in the temporary file m*.nii (float), which is later replaced by the bias
% corrected image (or deleted). Zeros and non-finite values are kept, as
% they are masked in the segmentation. Channels of the same (4D) file are
% written as volumes of one file in the order of the channels, as the bias
% corrected image in cat_spm_preproc_write8. If not all channels of a file
% write the bias corrected image (writec), the temporary file gets the
% suffix _denoised to keep existing files.
%  method 1 .. SANLM: adaptive filter of the CAT preprocessing (cat_vol_sanlm 
%              with NCstr -Inf, "medium"), which limits the filtering in
%              regions with low variance (the full SANLM filter removed
%              nearly all noise in the background, what troubled the
%              Gaussian mixture)
%  method 2 .. ORNLM: cat_vol_ornlm with its defaults (as the evaluated
%              CAT-SPM pipeline), the zero step of the data type as for a
%              file input
%  info     .. method and the ORNLM information (noise = NSR, Tth, h)
P    = cell(numel(V0),1);
fn   = {V0.fname};
mstr = {'sanlm','ornlm'};
info = struct('method',mstr{method},'info',[]);
for n=1:numel(V0)
    [pth,nam] = spm_fileparts(V0(n).fname);
    same      = find(strcmp(fn,V0(n).fname));
    if all(writec(same))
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
        Nd.descrip    = sprintf('%s denoised (temporary)',upper(info.method));
        create(Nd);
    else
        Nd            = nifti(P{n});
    end
    Y0        = single(spm_read_vols(V0(n)));
    msk       = Y0==0 | ~isfinite(Y0);
    Y         = Y0; Y(msk) = 0;
    if method==2
        o     = struct('verb',0,'vx',sqrt(sum(V0(n).mat(1:3,1:3).^2)));
        if spm_type(V0(n).dt(1),'intt')
            o.zstep = abs(double(V0(n).pinfo(1))); if o.zstep==0, o.zstep = 1; end
        else
            o.zstep = double(eps(single(max(abs(Y0(isfinite(Y0)))))));
        end
        [Y,inf1]  = cat_vol_ornlm(Y,o);
        info.info = [info.info inf1];
    else
        Y     = cat_vol_sanlm(struct('NCstr',-Inf,'verb',0),V0(n),1,Y);
    end
    Y(msk)    = Y0(msk);
    Nd.dat(:,:,:,find(same==n)) = Y;
    P{n}      = sprintf('%s,%d',P{n},find(same==n));
end
V = spm_vol(char(P));
P = cellfun(@(p) spm_file(p,'number',''),P,'UniformOutput',false);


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

channel = struct('biasfield',{},'biascorr',{},'intnorm',{},'wintnorm',{});
for i=1:numel(job.channel)
    for j=1:n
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
    if numel(job.channel(i).write)>2 && job.channel(i).write(3) % CAT: intensity normalized
        channel(i).intnorm = cell(n,1);
        for j=1:n
            channel(i).intnorm{j} = fullfile(parts{j,1},['nm',parts{j,2},'.nii']);
        end
    end
    if numel(job.channel(i).write)>3 && job.channel(i).write(4)
        channel(i).wintnorm = cell(n,1);
        for j=1:n
            channel(i).wintnorm{j} = fullfile(parts{j,1},['wnm',parts{j,2},'.nii']);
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
    if ~isempty(vout.channel(i).intnorm),   vf = {vf{:}, vout.channel(i).intnorm{:}};   end % CAT
    if ~isempty(vout.channel(i).wintnorm),  vf = {vf{:}, vout.channel(i).wintnorm{:}};  end
end

for i=1:numel(vout.tiss)
    if ~isempty(vout.tiss(i).c),   vf = {vf{:}, vout.tiss(i).c{:}};   end
    if ~isempty(vout.tiss(i).rc),  vf = {vf{:}, vout.tiss(i).rc{:}};  end
    if ~isempty(vout.tiss(i).wc),  vf = {vf{:}, vout.tiss(i).wc{:}};  end
    if ~isempty(vout.tiss(i).mwc), vf = {vf{:}, vout.tiss(i).mwc{:}}; end
end
vf = reshape(vf,numel(vf),1);

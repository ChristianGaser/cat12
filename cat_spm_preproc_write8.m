function varargout = cat_spm_preproc_write8(res,tc,bf,df,mrf,cleanup,bb,vx,odir)
% Write out VBM preprocessed data
% FORMAT [cls,rc,wc,mwc,Ym,y] = cat_spm_preproc_write8(res,tc,bf,df,mrf,cleanup,bb,vx,odir)
%
% CAT version of spm_preproc_write8 (SPM12/25 layout and API, 2022).
%
% res     - results of cat_spm_preproc8 (seg8 structure); res.CAT selects
%           the version of the blocks that differ from SPM (see below)
% tc      - tissue classes x [native, imported, warped, warped-mod; and
%           return native, imported, warped, warped-mod] (missing columns
%           are false, i.e. 4 columns write files only)
% bf      - channels x [bias field, bias corrected] files (CAT: further columns
%           [.. intensity normalized, warped intensity normalized] nm*/wnm*.nii,
%           missing columns are false; see intensity_normalization)
% df      - [inverse, forward] deformation files
% mrf     - MRF weight (0 - none; CAT==2: Inf or <0 - noise adaptive)
% cleanup - ad hoc cleanup (0 - none, 1 - light, 2 - thorough; CAT==2: 3 -
%           light + brain-specific cleanup, otherwise light)
% bb, vx  - bounding box and voxel size of the normalised outputs (NaN -
%           TPM)
% odir    - output directory (default: directory of the image)
%
% cls     - {native classes (uint8, empty if not returned), M0}
% rc      - {imported classes, M1, mat0}
% wc      - {warped classes, M1}
% mwc     - {modulated warped classes, M1}
% Ym      - bias corrected images in memory (single, [dim N]; CAT)
% y       - deformation (image voxels to TPM voxels, i.e. before the
%           adjustment to bb/vx) in memory (CAT)
%
% res.CAT .. processing level (results.CAT of cat_spm_preproc8, RD20261204):
%   0 - original SPM (spm_preproc_write8 of 2022)
%   1 - CAT legacy (cat_main, APP initialisation; default without res.CAT,
%       except for old seg8 files with res.refined==0): ad hoc cleanup only
%       with more than 5 classes, 3 multigrid cycles in the smoothing of the
%       warped classes
%   2 - CAT-SPM (cat_spm_preproc_run with job.warp.CAT 2; default for old
%       seg8 files with res.refined==0): SPM with 3 multigrid cycles, plus the noise
%       adaptive MRF (mrf Inf), the partial volume model (res.pvm, 0/1 or a
%       struct with options, see pvm), and the brain-specific cleanup
%       (cleanup 3)
% res.c0  .. write the brain label map c0 (CSF=1, GM=2, WM=3; all levels)
%__________________________________________________________________________
% Copyright (C) 2008-2022 Wellcome Centre for Human Neuroimaging
%
% modified version of
% John Ashburner
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

% Prior adjustment factor.
% This is a fudge factor to weaken the effects of the tissue priors.  The
% idea here is that the bias from the tissue priors probably needs to be
% reduced because of the spatial smoothing typically used in VBM studies.
% Having the optimal bias/variance tradeoff for each voxel is not the same
% as having the optimal tradeoff for weighted averages over several voxels.

% RD20261204: Restructured to the layout and API of the SPM 2022 version
% (subfunctions gen_q, clean_write_tissues, write_imported_tissues,
% warped_tissues, write_inv_def; tc with 8 columns, odir, outputs as SPM)
% with the CAT differences in res.CAT blocks.  Removed: the refined
% labelling of masked voxels and of voxels outside the TPM (res.refined==2,
% res.bgprior), the TPM interpolation degree (res.tpmdeg), and the input
% Yclsout (= tc(:,5)).

if isfield(res,'mg')
    lkp = res.lkp;
    Kb  = max(lkp);
else
    Kb  = size(res.intensity(1).lik,2);
end
N       = numel(res.image);

% RD20261204: processing level (see help; res.refined of old seg8 files)
if isfield(res,'CAT') && ~isempty(res.CAT)
    CAT = res.CAT;
elseif isfield(res,'refined') && isequal(res.refined,0)
    CAT = 2;
else
    CAT = 1;
end

if nargin<2, tc = true(Kb,4); end % native, import, warped, warped-mod
if nargin<3, bf = false(N,2); end % field, corrected
if nargin<4, df = false(1,2); end % inverse, forward
if nargin<5, mrf = 1;         end % MRF parameter
if nargin<6, cleanup = 1;     end % Run the ad hoc cleanup
if nargin<7, bb = NaN(2,3);   end % Default to TPM bounding box
if nargin<8, vx = NaN;        end % Default to TPM voxel size
if nargin<9, odir = [];       end % Output directory

tc = [tc false(size(tc,1),8-size(tc,2))];
bf = [bf false(size(bf,1),4-size(bf,2))]; % CAT: intensity normalized outputs
donm = bf(:,3:4)>0;                        % (bf is reused for the bias field below)

% Read essentials from tpm (it will be cleared later)
tpm = res.tpm;
if ~isstruct(tpm) || ~isfield(tpm, 'bg1')
    tpm = spm_load_priors8(tpm);
end
d1      = size(tpm.dat{1});
d1      = d1(1:3);
M1      = tpm.M;

% Define orientation and field of view of any "normalised" space
% data that may be generated (wc*.nii, mwc*.nii, rc*.nii & y_*.nii).
if any(isfinite(bb(:))) || any(isfinite(vx))
    % If a bounding box is supplied, combine this with the closest
    % bounding box derived from the dimensions and orientations of
    % the tissue priors.
    [bb1,vx1] = spm_get_bbox(tpm.V(1), 'old');
    bb(~isfinite(bb)) = bb1(~isfinite(bb));
    if ~isfinite(vx), vx = abs(prod(vx1))^(1/3); end
    bb(1,:) = vx*round(bb(1,:)/vx);
    bb(2,:) = vx*round(bb(2,:)/vx);
    odim    = abs(round((bb(2,1:3)-bb(1,1:3))/vx))+1;

    mm  = [[bb(1,1) bb(1,2) bb(1,3)
            bb(2,1) bb(1,2) bb(1,3)
            bb(1,1) bb(2,2) bb(1,3)
            bb(2,1) bb(2,2) bb(1,3)
            bb(1,1) bb(1,2) bb(2,3)
            bb(2,1) bb(1,2) bb(2,3)
            bb(1,1) bb(2,2) bb(2,3)
            bb(2,1) bb(2,2) bb(2,3)]'; ones(1,8)];
    vx3 = [[1       1       1
            odim(1) 1       1
            1       odim(2) 1
            odim(1) odim(2) 1
            1       1       odim(3)
            odim(1) 1       odim(3)
            1       odim(2) odim(3)
            odim(1) odim(2) odim(3)]'; ones(1,8)];
    mat    = mm/vx3;
else
    % Use the actual dimensions and orientations of
    % the tissue priors.
    odim = tpm.V(1).dim;
    mat  = tpm.V(1).mat;
end


[pth,nam] = fileparts(res.image(1).fname);
if ~isempty(odir) && ischar(odir), pth = odir; end
d    = res.image(1).dim(1:3);

[x1,x2,o] = ndgrid(1:d(1),1:d(2),1);
x3 = 1:d(3);

chan(N) = struct('B1',[],'B2',[],'B3',[],'T',[],'Nc',[],'Nf',[],'ind',[],'indc',[],'indf',[]);
for n=1:N
    d3         = [size(res.Tbias{n}) 1];
    chan(n).B3 = spm_dctmtx(d(3),d3(3),x3);
    chan(n).B2 = spm_dctmtx(d(2),d3(2),x2(1,:)');
    chan(n).B1 = spm_dctmtx(d(1),d3(1),x1(:,1));
    chan(n).T  = res.Tbias{n};

    % RD20261110: Channels of the same (4D) file are written as volumes of
    %             one file in the order of the channels (volume k = k-th
    %             channel of this file with this output, i.e. no empty
    %             volumes), whereas SPM wrote a 3D file for each channel
    %             (overwriting each other).
    [pth1,nam1] = fileparts(res.image(n).fname);
    if ~isempty(odir) && ischar(odir), pth1 = odir; end
    chan(n).ind  = res.image(n).n;
    same         = find(strcmp({res.image(1:N).fname},res.image(n).fname));
    samec        = same(bf(same,2)>0);
    samef        = same(bf(same,1)>0);
    chan(n).indc = find(samec==n);
    chan(n).indf = find(samef==n);
    firstc       = samec(1:min(1,end));
    firstf       = samef(1:min(1,end));

    if bf(n,2) && n~=firstc
        chan(n).Nc = chan(firstc).Nc;
    elseif bf(n,2)
        chan(n).Nc      = nifti;
        chan(n).Nc.dat  = file_array(fullfile(pth1,['m', nam1, '.nii']),...
                                     [res.image(n).dim(1:3) numel(samec)*ones(1,numel(samec)>1)],...
                                     [spm_type('float32') spm_platform('bigend')],...
                                     0,1,0);
        chan(n).Nc.mat  = res.image(n).mat;
        chan(n).Nc.mat0 = res.image(n).mat;
        chan(n).Nc.descrip = 'Bias corrected';
        create(chan(n).Nc);
    end

    if bf(n,1) && n~=firstf
        chan(n).Nf = chan(firstf).Nf;
    elseif bf(n,1)
        chan(n).Nf      = nifti;
        chan(n).Nf.dat  = file_array(fullfile(pth1,['BiasField_', nam1, '.nii']),...
                                     [res.image(n).dim(1:3) numel(samef)*ones(1,numel(samef)>1)],...
                                     [spm_type('float32') spm_platform('bigend')],...
                                     0,1,0);
        chan(n).Nf.mat  = res.image(n).mat;
        chan(n).Nf.mat0 = res.image(n).mat;
        chan(n).Nf.descrip = 'Estimated Bias Field';
        create(chan(n).Nf);
    end
end

do_cls   = any(tc(:));

prm     = [3 3 3 0 0 0];
Coef    = cell(1,3);
Coef{1} = spm_bsplinc(res.Twarp(:,:,:,1),prm);
Coef{2} = spm_bsplinc(res.Twarp(:,:,:,2),prm);
Coef{3} = spm_bsplinc(res.Twarp(:,:,:,3),prm);

do_defs = any(df);
do_defs = do_cls | do_defs | any(donm(:,2)); % CAT: warped intensity normalized
if do_defs
    if df(1)
        Ndef      = nifti;
        Ndef.dat  = file_array(fullfile(pth,['iy_', nam, '.nii']),...
                               [res.image(1).dim(1:3),1,3],...
                               [spm_type('float32') spm_platform('bigend')],...
                               0,1,0);
        Ndef.mat  = res.image(1).mat;
        Ndef.mat0 = res.image(1).mat;
        Ndef.descrip = 'Inverse Deformation';
        create(Ndef);
    end
    if df(2) || any(any(tc(:,[2,3,4]))) || nargout>=1 || any(donm(:,2))
        y = zeros([res.image(1).dim(1:3),3],'single');
    end
end

% RD20261127: CAT-SPM partial volume model of all classes (res.pvm, see
% subfunction pvm; needs the priors of the write step) and noise adaptive
% MRF (mrf Inf or <0, see subfunction mrfauto); both use the bias corrected
% image Ym that is also returned as fifth output
dopvm   = CAT==2 && do_cls && isfield(res,'pvm') && isfield(res,'mg') && N==1 && ...
          ((isstruct(res.pvm) && (~isfield(res.pvm,'do') || res.pvm.do)) || (~isstruct(res.pvm) && any(res.pvm(:))));
automrf = CAT==2 && do_cls && ~dopvm && (~isfinite(mrf) || mrf<0);
doYm    = nargout>=5 || dopvm || automrf || any(donm(:));
Ym = []; Bp = []; Mk = [];
if doYm,  Ym = zeros([d(1:3) N],'single'); end
if dopvm, Bp = zeros([d(1:3),Kb],'single'); Mk = false(d(1:3)); end

spm_progress_bar('init',length(x3),['Working on ' nam],'Planes completed');
M = M1\res.Affine*res.image(1).mat;

if do_cls, Q = zeros([d(1:3),Kb],'single'); end

for z=1:length(x3)

    % Bias corrected image
    cr = cell(1,N);
    for n=1:N
        f          = spm_sample_vol(res.image(n),x1,x2,o*x3(z),0);
        bf         = exp(transf(chan(n).B1,chan(n).B2,chan(n).B3(z,:),chan(n).T));
        cr{n}      = bf.*f;
        if doYm, Ym(:,:,z,n) = cr{n}; end
        if ~isempty(chan(n).Nc)
            % Write a plane of bias corrected data
            chan(n).Nc.dat(:,:,z,chan(n).indc) = cr{n};
        end
        if ~isempty(chan(n).Nf)
            % Write a plane of bias field
            chan(n).Nf.dat(:,:,z,chan(n).indf) = bf;
        end
    end

    if do_defs
        % Compute the deformation (mapping voxels in image to voxels in TPM)
        [t1,t2,t3] = defs(Coef,z,res.MT,prm,x1,x2,x3,M);

        if exist('Ndef','var')
            % Write out the deformation to file, adjusting it so mapping is
            % to voxels (voxels in image to mm in TPM)
            Ndef.dat(:,:,z,1,1) = M1(1,1)*t1 + M1(1,2)*t2 + M1(1,3)*t3 + M1(1,4);
            Ndef.dat(:,:,z,1,2) = M1(2,1)*t1 + M1(2,2)*t2 + M1(2,3)*t3 + M1(2,4);
            Ndef.dat(:,:,z,1,3) = M1(3,1)*t1 + M1(3,2)*t2 + M1(3,3)*t3 + M1(3,4);
        end

        if exist('y','var')
            % If needed later, save in variable y
            y(:,:,z,1) = t1;
            y(:,:,z,2) = t2;
            y(:,:,z,3) = t3;
        end

        if do_cls
            if dopvm
                [Q(:,:,z,:),Bp(:,:,z,:),Mk(:,:,z)] = gen_q(cr,res,tpm,t1,t2,t3);
            else
                Q(:,:,z,:) = gen_q(cr,res,tpm,t1,t2,t3);
            end
        end
    end
    spm_progress_bar('set',z);
end
spm_progress_bar('clear');
clear tpm

M0   = res.image(1).mat;
rc   = cell(size(tc,1),1);
wc   = rc;
mwc  = rc;
mat0 = M0;
cls  = rc;
if do_cls
    cls = clean_write_tissues(Q,mrf,cleanup,pth,nam,M0,tc(:,1),CAT,res,Ym,Bp,Mk);
    clear Q Bp Mk
end
% CAT (RD20261204): intensity normalized bias corrected images (nm*.nii)
for n=find(donm(:,1))'
    Yn = intensity_normalization(Ym(:,:,:,n),res,n);
    if ~isempty(Yn), write_channel(Yn,res.image,n,donm(:,1),'nm',res.image(n).mat,odir,'Bias corrected and intensity normalized'); end
    clear Yn
end
yout = [];
if exist('y','var')
    if nargout>=6, yout = y; end % RD20261204: CAT output in TPM voxels (before the adjustment)

    if do_cls
        [rc,mat0] = write_imported_tissues(tc(:,[2 6]),d,M0,y,M1,cls,mat,vx,res,pth,nam,odim);
    end

    % Adjust stuff so that warped data (and deformations) have the
    % desired bounding box and voxel sizes, instead of being the same
    % as those of the tissue probability maps.
    M = mat\M1;
    for i=1:size(y,3)
        t1         = y(:,:,i,1);
        t2         = y(:,:,i,2);
        t3         = y(:,:,i,3);
        y(:,:,i,1) = M(1,1)*t1 + M(1,2)*t2 + M(1,3)*t3 + M(1,4);
        y(:,:,i,2) = M(2,1)*t1 + M(2,2)*t2 + M(2,3)*t3 + M(2,4);
        y(:,:,i,3) = M(3,1)*t1 + M(3,2)*t2 + M(3,3)*t3 + M(3,4);
    end
    M1 = mat;
    d1 = odim;

    if do_cls
        [wc, mwc] = warped_tissues(tc(:,[3 4 7 8]),cls,y,d1,M0,M1,pth,nam,2 + (CAT>0));
    end

    if df(2), write_inv_def(y,d1,M0,pth,nam,M1); end

    % CAT (RD20261204): warped intensity normalized images (wnm*.nii) as
    % the weighted mean of the pushed intensities (as the warped classes)
    for n=find(donm(:,2))'
        Yn    = intensity_normalization(Ym(:,:,:,n),res,n);
        if isempty(Yn), continue; end
        [c,w] = spm_diffeo('push',Yn,y,d1(1:3)); clear Yn
        spm_field('boundary',1);
        c     = spm_field(w,c,[sqrt(sum(M1(1:3,1:3).^2)) 1e-6 1e-4 0 2+(CAT>0) 2]); clear w
        write_channel(c,res.image,n,donm(:,2),'wnm',M1,odir,'Warped bias corrected and intensity normalized');
    end
end
if do_cls
    for k=1:numel(cls), if ~tc(k,5), cls{k} = []; end; end
end
varargout = {{cls,M0},{rc,M1,mat0},{wc,M1},{mwc,M1},Ym,yout};



function [q,bp,msk] = gen_q(cr,res,tpm,t1,t2,t3)
% Generate variable Q if tissue classes are needed
% RD20261127: optional priors bp (warped TPM x wp, sum 1) and mask msk of
% the voxels without data for the partial volume model (CAT-SPM)
msk = (cr{1}==0) | ~isfinite(cr{1});
for n=2:numel(cr)
    msk = msk |  (cr{n}==0) | ~isfinite(cr{n});
end
d = [size(cr{1},1),size(cr{1},2)];

if isfield(res,'mg')
    % Parametric representation of intensity distributions
    b   = spm_sample_priors8(tpm,t1,t2,t3);
    Kb  = numel(b);
    q   = zeros([d Kb]);
    q1  = likelihoods(cr,[],res.mg,res.mn,res.vr);
    q1  = reshape(q1,[d,numel(res.mg)]);
    wp  = res.wp;
    s   = zeros(size(b{1}));
    for k1 = 1:Kb
        b{k1} = wp(k1)*b{k1};
        s     = s + b{k1};
    end
    for k1=1:Kb
        tmp       = sum(q1(:,:,res.lkp==k1),3);
        tmp(msk)  = 1e-3;
        q(:,:,k1) = tmp.*(b{k1}./s);
    end
    if nargout>1
        bp = zeros([d Kb]);
        for k1=1:Kb, bp(:,:,k1) = b{k1}./s; end
        bp = reshape(bp,[d,1,Kb]);
    end
else
    % Nonparametric representation of intensity distributions
    q   = spm_sample_priors8(tpm,t1,t2,t3);
    Kb  = numel(q);
    wp  = res.wp;
    s   = zeros(size(q{1}));
    for k1 = 1:Kb
        q{k1} = wp(k1)*q{k1};
        s     = s + q{k1};
    end
    for k1 = 1:Kb
        q{k1} = q{k1}./s;
    end
    q   = cat(3,q{:});

    for n=1:numel(cr)
        tmp = round(cr{n}*res.intensity(n).interscal(2) + res.intensity(n).interscal(1));
        tmp = min(max(tmp,1),size(res.intensity(n).lik,1));
        for k1=1:Kb
            likelihood = res.intensity(n).lik(:,k1);
            q(:,:,k1)  = q(:,:,k1).*likelihood(tmp);
        end
    end
end
q = reshape(q,[d,1,Kb]);


function cls = clean_write_tissues(Q,mrf,cleanup,pth,nam,mat,tc,CAT,res,Ym,Bp,Mk)
% RD20261204: CAT level (CAT), seg8 structure (res), bias corrected image
% (Ym), and the priors/mask of the partial volume model (Bp, Mk) for the
% CAT-SPM blocks (noise adaptive MRF, PVM, brain cleanup, c0)
if nargin<8, CAT = 0; end
Kb  = size(Q,4);
d   = [size(Q,1),size(Q,2),size(Q,3)];
cls = cell(1,Kb);
P   = zeros([d(1:3),Kb],'uint8');
dopvm = CAT==2 && nargin>=11 && ~isempty(Bp);
if CAT==2 && ~dopvm && (~isfinite(mrf) || mrf<0)
    % RD20261127: auto MRF (Inf or <0): noise adaptive weight (mrfauto) by
    % the pure voxels of the seg8 posterior (maximum > .9); ramp [nsr0 nsr1
    % weight1] of the SPM MRF calibrated on BWP T1 pn1/5/9 and HR075,
    % original and ORNLM filtered (results/spmmrf 2026-11-27): best weight 0
    % at nsr <= .11 (HR075, BWP pn1; MRF 1 loses cerebellar WM), flat at .14,
    % >= .5 at .19, maximum at nsr >= .3; weight 2 (instead of the SPM
    % maximum 1) at nsr >= .3 would give +.006/.012 Dice in the unfiltered
    % BWP pn5/9 (alternative to test)
    if size(Ym,4)==1 && isfield(res,'mg')
        mrframp  = [0.12 0.25 1];
        [mx,Lp]  = max(Q,[],4); Lp = uint8(Lp) .* uint8(mx ./ (sum(Q,4) + eps) > 0.9); clear mx
        cm  = zeros(1,Kb);
        mgv = double(res.mg(:)); mnv = double(res.mn(1,:)');
        for k1 = 1:Kb, j = res.lkp(:)==k1; cm(k1) = sum(mgv(j).*mnv(j))/sum(mgv(j)); end
        [mrf,nsr,sig] = mrfauto(Ym(:,:,:,1),Lp,cm,mrframp); clear Lp
        pinfo = struct('noise',sig,'nsr',nsr,'mrfw',mrf,'mrframp',mrframp); % saved with c0
    else
        mrf = 1;
    end
end
if dopvm
    % RD20261127: PVM with its own MRF (weight mrf, Inf = auto) instead of spm_mrf
    if isstruct(res.pvm), popt = rmfield(res.pvm,intersect(fieldnames(res.pvm),{'do','c0'})); else, popt = struct(); end
    popt.mrf  = mrf;
    popt.vx   = sqrt(sum(mat(1:3,1:3).^2));
    [P,pinfo] = pvm(Ym(:,:,:,1),Bp,Mk,res,popt);
    clear Bp Mk
elseif mrf==0
    % Normalise to sum to 1
    sQ = (sum(Q,4)+eps)/255;
    for k1=1:size(Q,4)
        P(:,:,:,k1) = uint8(round(Q(:,:,:,k1)./sQ));
    end
    clear sQ
else
    % Use a MRF cleanup procedure
    nmrf_its = 10;
    spm_progress_bar('init',nmrf_its,['MRF: Working on ' nam],'Iterations completed');
    G   = ones([Kb,1],'single')*mrf;
    vx2 = 1./single(sum(mat(1:3,1:3).^2));
    for iter=1:nmrf_its
        spm_mrf(P,Q,G,vx2);
        spm_progress_bar('set',iter);
    end
end
clear Q

if cleanup
    % Use an ad hoc brain cleanup procedure
    if size(P,4) > 3 + 2*(CAT==1) % CAT legacy: only with more than 5 classes
        P = clean_gwc(P,cleanup - 2*(cleanup==3)); % CAT: 3 = light + brain-specific
    else
        warning('Cleanup not done.');
    end

    % RD20261203: brain specific cleanup to remove meninges/skull and fill
    % CSF within the brain mask that was misaligned as bone (CAT-SPM)
    if CAT==2 && cleanup==3
        P = cleanup_brain(P,res);
    end
end

% RD20261127: brain label map c0 (CSF=1, GM=2, WM=3; SPM class order GM,
% WM, CSF) and the PVM/MRF information (res.c0, all levels)
if isfield(res,'c0') && res.c0 && Kb>=3
    Nc0      = nifti;
    Nc0.dat  = file_array(fullfile(pth,['c0', nam, '.nii']),d,[spm_type('float32') spm_platform('bigend')],0,1,0);
    Nc0.mat  = mat;
    Nc0.mat0 = mat;
    Nc0.descrip = 'Brain label map CSF=1, GM=2, WM=3';
    create(Nc0);
    Nc0.dat(:,:,:) = (single(P(:,:,:,3)) + 2*single(P(:,:,:,1)) + 3*single(P(:,:,:,2)))/255;
    if exist('pinfo','var'), save(fullfile(pth,['pvm_', nam, '.mat']),'pinfo'); end
end

% Write tissues if necessary
for k1=1:Kb
    if tc(k1)
        Nt      = nifti;
        Nt.dat  = file_array(fullfile(pth,['c', num2str(k1), nam, '.nii']),...
                             d, [spm_type('uint8') spm_platform('bigend')],...
                             0,1/255,0);
        Nt.mat  = mat;
        Nt.mat0 = mat;
        Nt.descrip = ['Tissue class ' num2str(k1)];
        create(Nt);
        for z=1:d(3)
            Nt.dat(:,:,z) = double(P(:,:,z,k1))/255;
        end
    end
end
spm_progress_bar('clear');

% Put tissue classes into a cell array...
for k1=1:Kb
    cls{k1} = P(:,:,:,k1);
end

function [rc,mat0] = write_imported_tissues(tc,d,M0,y,M1,cls,mat,vx,res,pth,nam,odim)
rc   = cell(size(tc,1),1);
mat0 = eye(4);
if ~any(tc), return; end

% "Imported" tissue class images

% Generate mm coordinates of where deformations map from
x      = affind(rgrid(d),M0);

% Generate mm coordinates of where deformation maps to
y1     = affind(y,M1);

% Procrustes analysis to compute the closest rigid-body
% transformation to the deformation, weighted by the
% interesting tissue classes.
ind        = find(any(tc,2)); % Saved tissue classes
[unused,R] = spm_get_closest_affine(x,y1,single(cls{ind(1)})/255);
clear x y1

mat0   = R\mat; % Voxel-to-world of original image space
rc     = cell(size(cls));
fwhm   = max(vx./sqrt(sum(res.image(1).mat(1:3,1:3).^2))-1,0.01);
for k1=1:size(tc,1)
    if any(tc(k1,:))
        % Low pass filtering to reduce aliasing effects in downsampled images,
        % then reslice and write to disk
        tmp1    = decimate(single(cls{k1}),fwhm);
        tmp2    = zeros(odim,'single');
        for i=1:odim(3)
            tmp2(:,:,i)   = spm_slice_vol(tmp1,M0\mat0*spm_matrix([0 0 i]),odim(1:2),[1,NaN])/255;
        end
        clear tmp1
        if tc(k1,1)
            Ni      = nifti;
            Ni.dat  = file_array(fullfile(pth,['rc', num2str(k1), nam, '.nii']),...
                                 odim,...
                                 [spm_type('float32') spm_platform('bigend')],...
                                 0,1,0);
            Ni.mat         = mat;
            Ni.mat_intent  = 'Aligned';
            Ni.mat0        = mat0;
            Ni.mat0_intent = 'Aligned';
            Ni.descrip     = ['Imported Tissue ' num2str(k1)];
            create(Ni);
            Ni.dat(:,:,:) = tmp2;
        end
        if tc(k1,2)
            rc{k1} = tmp2;
        end
        clear tmp2
    end
end


function [wc, mwc] = warped_tissues(tc,cls,y,d1,M0,M1,pth,nam,ncyc)
% RD20261204: ncyc multigrid cycles of the smoothing (SPM 2, CAT 3)
if nargin<9, ncyc = 2; end
Kb  = numel(cls);
wc  = cell(size(cls));
mwc = cell(size(cls));
if ~any(tc(:)), return; end

if any(any(tc(:,[1 3])))
    C = zeros([d1,Kb],'single');
end

volsc = abs(det(M0(1:3,1:3))/det(M1(1:3,1:3)));
spm_progress_bar('init',Kb,'Warped Tissue Classes','Classes completed');
for k1 = 1:Kb
    if ~isempty(cls{k1})
        c = single(cls{k1})/255;
        if any(any(tc(:,[1 3])))
            [c,w]       = spm_diffeo('push',c,y,d1(1:3));
            vx          = sqrt(sum(M1(1:3,1:3).^2));
            spm_field('boundary',1);
            C(:,:,:,k1) = spm_field(w,c,[vx  1e-6 1e-4 0  ncyc 2]);
            c = c*volsc;
            clear w
        elseif any(any(tc(k1,[2 4])))
            c      = spm_diffeo('push',c,y,d1(1:3))*volsc;
        end

        if tc(k1,4), wc{k1} = c; end
        if tc(k1,2)
            N      = nifti;
            N.dat  = file_array(fullfile(pth,['mwc', num2str(k1), nam, '.nii']),...
                                d1,...
                                [spm_type('float32') spm_platform('bigend')],...
                                0,1,0);
            N.mat  = M1;
            N.mat0 = M1;
            N.descrip = ['Jac. sc. warped tissue class ' num2str(k1)];
            create(N);
            N.dat(:,:,:) = c;
        end
        spm_progress_bar('set',k1);
    end
end
spm_progress_bar('Clear');

if any(any(tc(:,[1 3])))
    Kb = size(C,4);
    d1 = [size(C,1),size(C,2),size(C,3)];
    C  = max(C,eps);
    s  = sum(C,4);
    spm_progress_bar('init',Kb,'Writing Warped Tis Cls','Classes completed');
    for k1=1:Kb
        if any(any(tc(k1,[1 3])))
            c = C(:,:,:,k1)./s;
            if tc(k1,3), mwc{k1} = c; end
            if tc(k1,1)
                N      = nifti;
                N.dat  = file_array(fullfile(pth,['wc', num2str(k1), nam, '.nii']),...
                                    d1,'uint8',0,1/255,0);
                N.mat  = M1;
                N.mat0 = M1;
                N.descrip = ['Warped tissue class ' num2str(k1)];
                create(N);
                N.dat(:,:,:) = c;
            end
        end
        spm_progress_bar('set',k1);
    end
    spm_progress_bar('Clear');
end


%==========================================================================
% 
%==========================================================================
function write_inv_def(y,d1,M0,pth,nam,M1)
y         = spm_diffeo('invdef',y,d1,eye(4),M0);
y         = spm_extrapolate_def(y,M1);
N         = nifti;
N.dat     = file_array(fullfile(pth,['y_', nam, '.nii']),...
                       [d1,1,3],'float32',0,1,0);
N.mat     = M1;
N.mat0    = M1;
N.descrip = 'Deformation';
create(N);
N.dat(:,:,:,:,:) = reshape(y,[d1,1,3]);


%==========================================================================
% function P = cleanup_brain( P , res )
%==========================================================================
function P = cleanup_brain( P , res )
% Brain specific correction to remove reminding head tissue 
% but also avoid bone (the head class might include blood vessels)
% in high prob CSF areas!
% The correction defines a mask area and transfer tissue probabilities.
% The masking depends on brain size, the dilation is to keep the partial 
% volumes, whereas the smooth3(X).^4 is used soften the edges slightly.
  
    vx_vol = sqrt(sum(res.image(1).mat(1:3,1:3).^2));  
  
    % 1. Remove thin tissue (GM+WM) structures and add them to CSF.
    %    Here, we need to be careful with thin cerebellar structures!
    Pb = uint8(sum(P(:,:,:,1:2),4));
    Pc = single(cat_vol_morph(Pb>240,'l')); % high prob connected area (eg. cerebellum)
    Pb = max( Pc, cat_vol_morph( cat_vol_morph(smooth3(Pb)>128,'do',1.2,vx_vol), 'dd',1)) ; 
    for i = 1:2
      Pc = uint8( single(P(:,:,:,i)) .* smooth3(1 - Pb).^4);
      P(:,:,:,3) = P(:,:,:,3) + Pc;
      P(:,:,:,i) = P(:,:,:,i) - Pc; 
    end
  
    % 2. Remove thin brain (CSF+GM+WM) structures and add them to bone.
    %    Quite often, brain tissues are leaking slightly into bone and vice versa. 
    %    However, we can assume that the brain-mask is a smooth connected structure.
    Pb = uint8(sum(P(:,:,:,1:3),4));
    Pe = single(cat_vol_morph(cat_vol_morph(Pb>128,'lo',2,vx_vol),'dd',2)); % remove eye balls 
    Pc = single(cat_vol_morph(Pb==255,'l')); 
    Pb = Pe .* max( Pc, cat_vol_morph( cat_vol_morph(smooth3(Pb)>192,'do',2.9,vx_vol) , 'dd',1)); 
    for i = 1:3
      Pc = uint8( single(P(:,:,:,i)) .* smooth3(1 - Pb).^4);
      P(:,:,:,4) = P(:,:,:,4) + Pc;
      P(:,:,:,i) = P(:,:,:,i) - Pc; 
    end
  
    % 3. Remove thin bone peaks to add them to the CSF. 
    Pb = 255 - (sum(P(:,:,:,1:3),4)); 
    Pb = cat_vol_morph( cat_vol_morph(smooth3(Pb)>192,'do',2,vx_vol) , 'dd',1); 
    Pc = uint8( single(P(:,:,:,4)) .* smooth3(1 - Pb).^4);
    P(:,:,:,4) = P(:,:,:,4) - Pc;
    P(:,:,:,3) = P(:,:,:,3) + Pc; 

return
%==========================================================================
% function [P,info] = pvm(Y,B,msk,res,opt)
%==========================================================================
function [P,info] = pvm(Y,B,msk,res,opt)
% Partial volume model (PVM) of all tissue classes (res.pvm = job.warp.pvm,
% RD/Claude 2026-11-27/29; C core cat_pvm).
%
%  Y    .. bias corrected image (single channel)
%  B    .. tissue priors of the write step (warped TPM x wp, sum 1; 4D)
%  msk  .. voxels without data (labelled by the priors only)
%  res  .. seg8 structure (mg, mn, vr, lkp)
%  opt  .. options (defaults in brackets)
%   .est      .. EM iterations of the pure Gaussians (only pure labels) [3]
%   .pureg    .. classes whose seg8 Gaussian furthest from GM (pure CSF
%                in T1w/T2w, WM peak without WMH/PVS) is the end point of
%                the mixed classes; [] - moment-matched class Gaussian []
%   .single   .. classes with one moment-matched Gaussian; [] - keep the
%                seg8 Gaussians, e.g. meninges (CSF) and WMH/PVS (WM) []
%   .pairthr  .. TPM overlap threshold of a mixed class [0.1]
%   .mincon   .. minimum contrast of a mixed class (pooled class SD) [1]
%   .mrf      .. MRF weight; Inf or <0 - auto (mrfauto) [Inf]
%   .mrfadapt .. nsr ramp [n0 n1] of the auto MRF (BWP T1, HR075) [.06 .15]
%   .nit      .. MRF iterations (red-black) [10]
%   .nint     .. integration steps of the mixing fraction [7]
%   .vx       .. voxel size [1 1 1]
%  P    .. uint8 tissue fractions (4D, sum 255)
%  info .. pairs, labels, class moments, label counts, noise, MRF weight
%
%  Model: one pure label per class (seg8 Gaussians, prior B_k) and one
%  mixed label per pair of neighbouring classes (fraction d of b uniform
%  in [1/4 3/4], moment-matched class Gaussians, prior sqrt(B_a B_b)).
%  Pairs: TPM overlap (Bhattacharyya O > .pairthr), neighbours in the
%  relative neighbourhood graph of O (e.g. GM/bone is explained by CSF
%  between them), and contrast > .mincon * pooled SD.  Soft fractions after
%  a mean-field MRF (red-black as spm_mrf).
%
%  Evaluation (MRData2 quick test 2026-11-27, ngaus [1 2 2 4 5 7], ORNLM;
%  PVM vs. no PVM): mean Dice BWP .883 vs .862 (CAT .876), SliceArt .861
%  vs .843, Rusak .909 vs .898, rescan CV GM 1.93 vs 2.34 %, IXI WM/TIV R2
%  .43 vs .19.  Known weakness: Rusak GM +7.9 % (CAT-SPM +2.2 %; CSF -> GM
%  shift at the GM/CSF boundary, same atrophy difference); BWP T1 GM
%  -1.4..-4.2 %.
%  Alternatives (not better on average): .single 1:3, fixed MRF, .est 0,
%  .pureg [2 3] (BWP Dice +.002, GM -3.8 vs -5.3 %; Rusak Dice -.004, GM
%  +7.3 vs +5.7 %; WM part untested on WMH data).
%  Tested and removed: hard labels, fixed pairs, 2 subclasses per pair
%  (also cat_amap2), no spatial prior, noise floor, background only outside
%  the head, tempered TPM, edge-preserving MRF, EM weights of the mixed classes,
%  mixing range [.1 .9]/[0 1] (CSF Dice and PV RMSE worse), variance floor
%  1 and fixed CSF Gaussians (Rusak and BWP in opposite directions),
%  re-estimation only from eroded pure regions (CSF darker, GM +13 % on
%  Rusak, Dice worse on both) (2026-11-29, results2/quick/pvm_rusak|pvm_bwp).

  t0  = clock; %#ok<CLOCK>
  def = struct('est',3,'pureg',[],'single',[],'pairthr',0.1,'mincon',1, ...
    'mrf',Inf,'mrfadapt',[0.06 0.15],'nit',10,'nint',7,'vx',[1 1 1]);
  if nargin<5 || isempty(opt), opt = struct(); end
  for fn = fieldnames(def)', if ~isfield(opt,fn{1}), opt.(fn{1}) = def.(fn{1}); end, end

  Y   = single(Y); B = single(B); Kb = size(B,4);
  msk = msk | ~isfinite(Y);
  opt.single = opt.single(opt.single<=Kb);

  %% Gaussians G = [class weight mean variance floor]; classes with one Gaussian (moment matched)
  lkp = res.lkp(:); mg = double(res.mg(:)); mn = double(res.mn(1,:))'; vr = double(squeeze(res.vr(1,1,:)));
  G   = [lkp mg mn vr 0.25*ones(size(mg))];
  for k = opt.single(:)'
    j = G(:,1)==k; w = G(j,2)/sum(G(j,2)); m1 = sum(w.*G(j,3)); v1 = sum(w.*(G(j,4)+G(j,3).^2)) - m1^2;
    G = [G(~j,:); k 1 m1 v1 0.01];
  end
  G = sortrows(G,1);   % stable: Gaussians of a class keep their order
  % pure Gaussian (furthest from GM) as end point of the mixed classes
  G(:,6) = 0; [cm,cs] = pvm_moments(G,Kb);
  for k = opt.pureg(:)'
    j = find(G(:,1)==k); if numel(j)<2 || k>Kb, continue; end
    [~,jj] = max(abs(G(j,3) - cm(1))); G(j(jj),6) = 1;
  end

  %% mixed class pairs (relative neighbourhood graph of the TPM overlaps)
  in = find(~msk);
  Bi = zeros(numel(in),Kb,'single'); for k = 1:Kb, Bk = B(:,:,:,k); Bi(:,k) = Bk(in); end; clear Bk
  O  = zeros(Kb); sB = sum(double(Bi),1);
  for a = 1:Kb, for b = a+1:Kb, O(a,b) = sum(sqrt(double(Bi(:,a)).*double(Bi(:,b)))) / sqrt(sB(a)*sB(b) + eps); O(b,a) = O(a,b); end, end
  clear Bi
  pairs = zeros(0,2);
  for a = 1:Kb, for b = a+1:Kb
    c   = setdiff(1:Kb,[a b]);
    rng = isempty(c) || O(a,b) >= max(min(O(a,c),O(b,c)));
    if rng && O(a,b) > opt.pairthr && abs(cm(a)-cm(b)) > opt.mincon * sqrt((cs(a)^2+cs(b)^2)/2), pairs(end+1,:) = [a b]; end %#ok<AGROW>
  end, end

  %% labels [class a, class b (0 = pure), fraction range of b, prior weight]
  lab = [(1:Kb)' zeros(Kb,3) ones(Kb,1)];
  lab = [lab; pairs repmat([1/4 3/4],size(pairs,1),1) ones(size(pairs,1),1)];

  %% re-estimation of the pure Gaussians and MAP labels without MRF (MEX)
  [G,lab,map] = cat_pvm('est',Y,B,msk,G,lab,struct('est',opt.est,'nint',opt.nint));
  [cm,cs] = pvm_moments(G,Kb);

  %% MRF weight: noise of pure brain voxels and noise-to-contrast ratio
  kb  = 1:min(3,Kb);
  Lf  = zeros(size(map),'uint8'); pl = map>0; pl(pl) = lab(map(pl),2)==0 & ismember(lab(map(pl),1),kb);
  Lf(pl) = lab(map(pl),1); clear map pl
  bp  = pairs(all(ismember(pairs,kb),2),:); if isempty(bp), bp = nchoosek(kb,2); end
  [mrfa,nsr,sig] = mrfauto(Y,Lf,cm,opt.mrfadapt,bp); clear Lf
  if ~isfinite(opt.mrf) || opt.mrf < 0
    mrfw = mrfa;
  else
    mrfw = opt.mrf;
  end

  %% posterior with MRF and tissue fractions (MEX)
  [P,count] = cat_pvm('seg',Y,B,msk,G,lab,struct('mrf',mrfw,'nit',opt.nit,'nint',opt.nint,'vx',opt.vx));

  info = struct('pairs',pairs,'overlap',O,'lab',lab,'count',count, ...
    'cmean',cm,'csd',cs,'mn',G(:,3)','vr',G(:,4)','mg',G(:,2)','lkp',G(:,1)','pure',G(:,6)','noise',sig,'nsr',nsr,'mrfw',mrfw, ...
    'opt',opt,'time',etime(clock,t0)); %#ok<CLOCK>
return;

%==========================================================================
% function [cm,cs] = pvm_moments(G,Kb)
%==========================================================================
function [cm,cs] = pvm_moments(G,Kb)
% moment-matched Gaussian of each class
  cm = zeros(1,Kb); cs = zeros(1,Kb);
  for k = 1:Kb
    j = G(:,1)==k; w = G(j,2)/sum(G(j,2));
    cm(k) = sum(w.*G(j,3));
    cs(k) = sqrt(max(eps, sum(w.*(G(j,4) + G(j,3).^2)) - cm(k)^2));
  end
return;


%==========================================================================
% function [mrfw,nsr,sig,con] = mrfauto(Y,L,cm,ramp,bp)
%==========================================================================
function [mrfw,nsr,sig,con] = mrfauto(Y,L,cm,ramp,bp)
% Noise adaptive MRF weight (auto MRF, RD/Claude 2026-11-27).
%
%  Y    .. bias corrected image
%  L    .. label map of pure tissue voxels (class, 0 - no pure voxel)
%  cm   .. mean intensity of each class
%  ramp .. [n0 n1 w1]: weight 0 below nsr n0, linear to w1 (1) at n1
%  bp   .. brain class pairs for the contrast [all pairs of 1:3]
%  mrfw .. MRF weight; nsr .. noise-to-contrast ratio (MAD of the residual
%          to the 6-neighbour mean of pure GM/WM/CSF voxels / smallest
%          brain class contrast); sig .. noise SD; con .. contrast
%
%  The MRF removes fine structures (cerebellar folia, insula) in clean or
%  denoised data but is required in noisy data.  PVM: pure PVM labels, ramp
%  [.06 .15]; SPM MRF: seg8 posterior > .9, ramp [.12 .25 1] (the seg8 nsr
%  is ~15 % higher and the SPM MRF removes less detail).

  kb = 1:min(3,numel(cm));
  if nargin<5 || isempty(bp), bp = nchoosek(kb,2); end
  if numel(ramp)<3, ramp(3) = 1; end
  d   = size(Y); Y(~isfinite(Y)) = 0;
  [Ys,Ns] = deal(zeros(d,'single'));
  for k = kb
    Mk = single(L==k); sy = mrf_neighbours(Y.*Mk); sn = mrf_neighbours(Mk);
    Ys(L==k) = sy(L==k); Ns(L==k) = sn(L==k);
  end
  sel = Ns==6; r = double(Y(sel) - Ys(sel)/6);
  sig = 1.4826 * median(abs(r - median(r))) / sqrt(1 + 1/6);
  con = min(abs(cm(bp(:,1)) - cm(bp(:,2))));
  nsr  = sig / max(eps,con);
  if ~isfinite(nsr), nsr = 0; end
  mrfw = min(ramp(3), max(0, ramp(3) * (nsr - ramp(1)) / max(eps,ramp(2)-ramp(1))));
return;

%==========================================================================
% function S = mrf_neighbours(F)
%==========================================================================
function S = mrf_neighbours(F)
% sum of the 6 neighbours (zero outside)
  S = zeros(size(F),'single');
  S(2:end,:,:)   = S(2:end,:,:)   + F(1:end-1,:,:);
  S(1:end-1,:,:) = S(1:end-1,:,:) + F(2:end,:,:);
  S(:,2:end,:)   = S(:,2:end,:)   + F(:,1:end-1,:);
  S(:,1:end-1,:) = S(:,1:end-1,:) + F(:,2:end,:);
  S(:,:,2:end)   = S(:,:,2:end)   + F(:,:,1:end-1);
  S(:,:,1:end-1) = S(:,:,1:end-1) + F(:,:,2:end);
return;



%==========================================================================
% function [x1,y1,z1] = defs(sol,z,MT,prm,x0,y0,z0,M)
%==========================================================================
function [x1,y1,z1] = defs(sol,z,MT,prm,x0,y0,z0,M)
iMT = inv(MT);
x1  = x0*iMT(1,1)+iMT(1,4);
y1  = y0*iMT(2,2)+iMT(2,4);
z1  = (z0(z)*iMT(3,3)+iMT(3,4))*ones(size(x1));

% Eliminate NaNs (see email from Pratik on 01/09/23)
x1  = min(max(x1,1),size(sol{1},1));
y1  = min(max(y1,1),size(sol{1},2));
z1  = min(max(z1,1),size(sol{1},3));

x1a = x0    + spm_bsplins(sol{1},x1,y1,z1,prm);
y1a = y0    + spm_bsplins(sol{2},x1,y1,z1,prm);
z1a = z0(z) + spm_bsplins(sol{3},x1,y1,z1,prm);
x1  = M(1,1)*x1a + M(1,2)*y1a + M(1,3)*z1a + M(1,4);
y1  = M(2,1)*x1a + M(2,2)*y1a + M(2,3)*z1a + M(2,4);
z1  = M(3,1)*x1a + M(3,2)*y1a + M(3,3)*z1a + M(3,4);
return;


%==========================================================================
% function t = transf(B1,B2,B3,T)
%==========================================================================
function t = transf(B1,B2,B3,T)
if ~isempty(T)
    d2 = [size(T) 1];
    t1 = reshape(reshape(T, d2(1)*d2(2),d2(3))*B3', d2(1), d2(2));
    t  = B1*t1*B2';
else
    t = zeros(size(B1,1),size(B2,1),size(B3,1));
end
return;


%==========================================================================
% function p = likelihoods(f,bf,mg,mn,vr)
%==========================================================================
function p = likelihoods(f,bf,mg,mn,vr)
K  = numel(mg);
N  = numel(f);
M  = numel(f{1});
cr = zeros(M,N);
for n=1:N
    if isempty(bf)
        cr(:,n) = double(f{n}(:));
    else
        cr(:,n) = double(f{n}(:).*bf{n}(:));
    end
end
p  = ones(numel(f{1}),K);
for k=1:K
    amp    = mg(k)/sqrt((2*pi)^N * det(vr(:,:,k)));
    d      = bsxfun(@minus,cr,mn(:,k)')/chol(vr(:,:,k));
    p(:,k) = amp*exp(-0.5*sum(d.*d,2)) + eps;
end
return;


%==========================================================================
% function dat = decimate(dat,fwhm)
%==========================================================================
function dat = decimate(dat,fwhm)
% Convolve the volume in memory (fwhm in voxels).
lim = ceil(2*fwhm);
x  = -lim(1):lim(1); x = spm_smoothkern(fwhm(1),x); x  = x/sum(x);
y  = -lim(2):lim(2); y = spm_smoothkern(fwhm(2),y); y  = y/sum(y);
z  = -lim(3):lim(3); z = spm_smoothkern(fwhm(3),z); z  = z/sum(z);
i  = (length(x) - 1)/2;
j  = (length(y) - 1)/2;
k  = (length(z) - 1)/2;
spm_conv_vol(dat,dat,x,y,z,-[i j k]);
return;


%==========================================================================
% function y1 = affind(y0,M)
%==========================================================================
function y1 = affind(y0,M)
y1 = zeros(size(y0),'single');
for d=1:3
    y1(:,:,:,d) = y0(:,:,:,1)*M(d,1) + y0(:,:,:,2)*M(d,2) + y0(:,:,:,3)*M(d,3) + M(d,4);
end
return;


%==========================================================================
% function x = rgrid(d)
%==========================================================================
function x = rgrid(d)
x = zeros([d(1:3) 3],'single');
[x1,x2] = ndgrid(single(1:d(1)),single(1:d(2)));
for i=1:d(3)
    x(:,:,i,1) = x1;
    x(:,:,i,2) = x2;
    x(:,:,i,3) = single(i);
end
return;


%==========================================================================
% function [P] = clean_gwc(P,level)
%==========================================================================
function write_channel(Y,V0,n,sel,pre,mat,odir,descrip)
% CAT (RD20261110/RD20261204): image of channel n with prefix pre (float),
% channels of the same (4D) file with this output (sel) as volumes of one
% file in the order of the channels (as the bias corrected image)
[pth,nam] = spm_fileparts(V0(n).fname);
if ~isempty(odir) && ischar(odir), pth = odir; end
P    = fullfile(pth,[pre nam '.nii']);
same = find(strcmp({V0.fname},V0(n).fname));
same = same(sel(same));
if n==same(1)
    nv         = numel(same);
    Nn         = nifti;
    Nn.dat     = file_array(P,[size(Y,1) size(Y,2) size(Y,3) nv*ones(1,nv>1)], ...
                   [spm_type('float32') spm_platform('bigend')],0,1,0);
    Nn.mat     = mat;
    Nn.mat0    = mat;
    Nn.descrip = descrip;
    create(Nn);
else
    Nn         = nifti(P);
end
Nn.dat(:,:,:,find(same==n)) = Y;


function Yn = intensity_normalization(Ym,res,n)
% CAT (RD20261110): Intensity normalization of the bias corrected image Ym
% of the channel n (bf(:,3:4)) by the SPM tissue means res.mn (mixing
% weighted for classes with more than one Gaussian), so that the contrast
% between the background and the brain tissues is about 1/3, i.e. the BG at
% 0 and the brain tissues (CSF, GM, WM) ordered by intensity at 1/3, 2/3,
% and 1 (e.g. in T1w 0:1/3:1 for BG,CSF,GM,WM; in T2w/PDw the order of the
% tissue intensities). The intensities are linearly scaled (BG 0, brightest
% brain tissue 1) and mapped by a monotone cubic interpolation (pchip) of
% these 4 anchors, with a linear extension below the BG and a smooth
% saturation (tanh, with the same slope at the anchor) above the brightest
% tissue to at most 1.5, what limits the changes in the head (e.g. fat in
% T1w). The classes are the SPM TPM order (1 GM, 2 WM, 3 CSF, last BG).
% Empty without Gaussians or with less than 4 classes.
Yn = [];
if ~isfield(res,'mg') || max(res.lkp)<4
    warning('cat_spm_preproc_write8:intnorm',...
        'No intensity normalization without Gaussians or with less than 4 classes.');
    return
end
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
    warning('cat_spm_preproc_write8:intnormBG',...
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


function [P] = clean_gwc(P,level)
if nargin<2, level = 1; end

b    = P(:,:,:,2);

% Build a 3x3x3 separable smoothing kernel
%--------------------------------------------------------------------------
kx=[0.75 1 0.75];
ky=[0.75 1 0.75];
kz=[0.75 1 0.75];
sm=sum(kron(kron(kz,ky),kx))^(1/3);
kx=kx/sm; ky=ky/sm; kz=kz/sm;

th1 = 0.15;
if level==2, th1 = 0.2; end
% Erosions and conditional dilations
%--------------------------------------------------------------------------
niter  = 32;
niter2 = 32;
spm_progress_bar('Init',niter+niter2,'Extracting Brain','Iterations completed');
for j=1:niter
    if j>2, th=th1; else th=0.6; end  % Dilate after two its of erosion
    for i=1:size(b,3)
        gp       = double(P(:,:,i,1));
        wp       = double(P(:,:,i,2));
        bp       = double(b(:,:,i))/255;
        bp       = (bp>th).*(wp+gp);
        b(:,:,i) = uint8(round(bp));
    end
    spm_conv_vol(b,b,kx,ky,kz,-[1 1 1]);
    spm_progress_bar('Set',j);
end

% Also clean up the CSF.
if niter2 > 0
    c = b;
    for j=1:niter2
        for i=1:size(b,3)
            gp       = double(P(:,:,i,1));
            wp       = double(P(:,:,i,2));
            cp       = double(P(:,:,i,3));
            bp       = double(c(:,:,i))/255;
            bp       = (bp>th).*(wp+gp+cp);
            c(:,:,i) = uint8(round(bp));
        end
        spm_conv_vol(c,c,kx,ky,kz,-[1 1 1]);
        spm_progress_bar('Set',j+niter);
    end
end

th = 0.05;
for i=1:size(b,3)
    slices = cell(1,size(P,4));
    for k1=1:size(P,4)
        slices{k1} = double(P(:,:,i,k1))/255;
    end
    bp        = double(b(:,:,i))/255;
    bp        = ((bp>th).*(slices{1}+slices{2}))>th;
    slices{1} = slices{1}.*bp;
    slices{2} = slices{2}.*bp;

    if niter2>0
        cp        = double(c(:,:,i))/255;
        cp        = ((cp>th).*(slices{1}+slices{2}+slices{3}))>th;
        slices{3} = slices{3}.*cp;
    end
    tot       = zeros(size(bp))+eps;
    for k1=1:size(P,4)
        tot   = tot + slices{k1};
    end
    for k1=1:size(P,4)
        P(:,:,i,k1) = uint8(round(slices{k1}./tot*255));
    end 
end
spm_progress_bar('Clear');

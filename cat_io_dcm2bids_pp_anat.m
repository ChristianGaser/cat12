function varargout = cat_io_dcm2bids_pp_anat(action,varargin)
%cat_io_dcm2bids_pp_anat. Anatomical and shared processing of cat_io_dcm2bids.
%  Anonymization by defacing (anonymize), basic preprocessing of anatomical
%  scans by the CAT-SPM-PVM segmentation (segmentanat: ORNLM denoising and
%  cat_spm_preproc_run with the partial volume model, see CATsegment; with the tissue volumes of
%  the brain and of the regions of the lotter2025 atlas of CAT, and the
%  label maps of its GM regions and of the hcp1065 tracts in the WM, see
%  regionalVolumes and atlasTable), the affine registration of
%  each session to MNI space with the orientation rating of the session
%  and the coverage rating of its scans (writeSessionAffines, e.g. for the
%  rendering, see cat_io_dcm2bids_render, and cat_io_dcm2bids_overlap, and
%  coregSessionAffine for sessions without anatomical scan) with the
%  left-right test of the anatomical scan by the other scans of the session
%  (flipTest and flipVerdict, quarantine of mirrored sessions, see
%  cat_io_dcm2bids_process), and
%  the test of the phase-encoding reversal of scans with opposite phase-
%  encoding direction, e.g. AP/PA field maps (checkPEreversal), and helper
%  functions of the DWI and rs-fMRI preprocessing (see cat_io_dcm2bids_pp_dwi
%  and cat_io_dcm2bids_pp_rsfmri): the segmented anatomical scan of a
%  session (one per session: T1w, otherwise UNIT1, T2w, or FLAIR, see
%  anatScan) and its segmentation (sessionAnat), its labels in the space of
%  other scans (sampleAnat), the
%  rigid coregistration (coregImages, and coregAnat to the T1w with the
%  test of the registration and the non-linear coregistration, see
%  nonlinCoreg, toT1w), images in MNI space by the deformation of
%  the T1w (warpToMNI), the distortion correction by SCOPE (scopeVDM,
%  unwarpMatrix), and the parameters of the preprocessing level
%  opts.pplevel (levelParameters, levelUpdate).
%
%  varargout = cat_io_dcm2bids_pp_anat(action,varargin)
%
%  Actions (see the help of the local functions):
%    Pout = cat_io_dcm2bids_pp_anat('anonymize',Pin,opts,datatype)
%    [Pq,Prp] = cat_io_dcm2bids_pp_anat('qcFiles',P,opts,datatype)
%    p = cat_io_dcm2bids_pp_anat('levelParameters',level)
%    run = cat_io_dcm2bids_pp_anat('levelUpdate',Pjson,opts)
%    old = cat_io_dcm2bids_pp_anat('levelOutdated',Pjson)
%    ok = cat_io_dcm2bids_pp_anat('hasT1w',Pjson)
%    [Pm,Pc0,Pwc1,Pseg] = cat_io_dcm2bids_pp_anat('segmentanat',Pin,datatype,opts)
%    S = cat_io_dcm2bids_pp_anat('writeSessionAffines',Pdbdirpath,Pdbnii,datatype,suffix,BIDSpathd,sub,ses,opts,BIDSfile,Pprot[,R])
%    R = cat_io_dcm2bids_pp_anat('coregSessionAffine',Pdbnii,Pdbses,Pt1w,datatype,suffix,label,opts)
%    R = cat_io_dcm2bids_pp_anat('checkPEreversal',Pdbnii,Vjson,datatype,BIDSpathd,BIDSfile,opts)
%    i = cat_io_dcm2bids_pp_anat('anatScan',Pdbnii,datatype,suffix)
%    i = cat_io_dcm2bids_pp_anat('anatScans',Pdbnii,datatype,suffix)
%    A = cat_io_dcm2bids_pp_anat('sessionAnat',Pdbnii,datatype,suffix[,i])
%    L = cat_io_dcm2bids_pp_anat('sampleAnat',V,M,A,Patlas,opts,D)
%    M = cat_io_dcm2bids_pp_anat('coregImages',Ysrc,Vsrc,Yref,Vref)
%    [M,Q,D] = cat_io_dcm2bids_pp_anat('coregAnat',Ysrc,Vsrc,A,opts)
%    Q = cat_io_dcm2bids_pp_anat('flipTest',Y,V,T1)
%    F = cat_io_dcm2bids_pp_anat('flipVerdict',LR,names)
%    Yt = cat_io_dcm2bids_pp_anat('toT1w',Y,D)
%    [Yw,Vw] = cat_io_dcm2bids_pp_anat('warpToMNI',Y,V,M,Py,D)
%    R = cat_io_dcm2bids_pp_anat('headRotation',A,M)
%    [vdm,info] = cat_io_dcm2bids_pp_anat('scopeVDM',Ppair,vols,Vt,Yt,flip,TRT,opts)
%    W = cat_io_dcm2bids_pp_anat('unwarpMatrix',dim,vdm,ind)
%    T = cat_io_dcm2bids_pp_anat('atlasTable',name)
%    G = cat_io_dcm2bids_pp_anat('majorTracts')
%    L = cat_io_dcm2bids_pp_anat('lobeVolumes',R,TIV)
%    A = cat_io_dcm2bids_pp_anat('atlasMaps',Y,V,Py)
%
%  See also cat_io_dcm2bids, cat_io_dcm2bids_pp_dwi, cat_io_dcm2bids_pp_rsfmri.

  switch action
    case {'anonymize','qcFiles','levelParameters','levelUpdate','levelOutdated','hasT1w','segmentanat','writeSessionAffines','coregSessionAffine','checkPEreversal', ...
          'anatScan','anatScans','sessionAnat','sampleAnat','coregImages','coregAnat','toT1w','warpToMNI','headRotation','scopeVDM','unwarpMatrix','atlasTable', ...
          'majorTracts','lobeVolumes','atlasMaps','flipTest','flipVerdict'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_pp_anat:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function Pout = anonymize(Pin,opts,datatype)
%anonymize. Defaced copy anon_* of the database image Pin for the
%  anonymization (see defaced), otherwise Pin.

  if ~defaced(opts,datatype)
    Pout = Pin;
    return
  end

  % prepare gz-input and setup prefix for output
  Pout = spm_file(Pin,'prefix','anon_');

  % be lazy if the file already exist
  if exist(Pout,'file') && ~opts.rerun; return; end

  % gunzip raw input file
  Pin = cat_io_dcm2bids_helper('prepNii',Pin,opts,0);

  % defacing
  try
    V = spm_vol(Pin);
    if numel(V)>1
      % create average to run defacing on this one
      Y  = spm_read_vols(V);
      Ym = cat_stat_nanmean(Y,4);

      %%%%%%%%%% this might bias the realignment!
      Vm = V(1); Vm.fname = spm_file(Vm.fname,'prefix','anon_');
      spm_write_vol(Vm,Ym);
      Pmsk = char(spm_deface( struct( 'images' , Vm.fname )));
      Ymsk = spm_read_vols(spm_vol(Pmsk)) > 0;
      delete(Vm.fname); delete(Pmsk);

      % apply masking
      Va   = V;
      for vi = 1:numel(Va)
        Va(vi).fname = spm_file(Va(vi).fname,'prefix','anon_');
        Y(:,:,:,vi) = Y(:,:,:,vi) .* Ymsk;
        spm_write_vol(Va(vi),Y(:,:,:,vi));
      end

    else
      spm_deface( struct( 'images' , Pin ));
    end
  catch e
    cat_io_cprintf('err','  Defacing failed (%s), the image is not defaced.\n',e.message);
    copyfile(Pin,regexprep(Pout,'\.gz$','')); % (zipped below)
    %%% mark as failed?
  end

  % zip the output and remove the unzipped copy of the raw input file
  Pout = cat_io_dcm2bids_helper('prepNiigz',Pout,opts);
  cat_io_dcm2bids_helper('prepNiigz',Pin,opts);

end
% =========================================================================
function d = defaced(opts,datatype)
%defaced. Images of the datatype are defaced for the anonymization level
%  opts.anonymize (anatomical images for level 1, all images for level 2).
  d = opts.anonymize > 1 || (opts.anonymize > 0 && strcmp(datatype,'anat'));
end
% =========================================================================
function [Pq,Prp] = qcFiles(P,opts,datatype)
%qcFiles. Files of the QC (see cat_io_dcm2bids_qc) of the database image P
%  of the datatype: its input Pq, i.e. the defaced copy anon_* of the
%  anonymization (see anonymize, e.g. of all images for level 2) if it
%  exists, otherwise P, and for 4D data the realignment parameters Prp
%  (rp_*.txt) of this input (empty if not available), i.e. the realigned
%  volumes of the DTI and rs-fMRI measures (resliced in memory, see
%  realignedVolumes in cat_io_dcm2bids_helper).
  Pq = P;
  if defaced(opts,datatype) && exist(spm_file(P,'prefix','anon_'),'file'), Pq = spm_file(P,'prefix','anon_'); end
  Prp = spm_file(regexprep(Pq,'\.gz$',''),'prefix','rp_','ext','.txt'); if ~exist(Prp,'file'), Prp = ''; end
end
% =========================================================================
function p = levelParameters(level)
%levelParameters. Parameters of the preprocessing level (opts.pplevel), a
%  continuous level of the accuracy and processing time of the DTI and
%  rs-fMRI measures (the segmentation of the anatomical scan of a session,
%  see anatScan, is the same for all levels):
%    1 - full quality (reference): SPM default parameters of the distortion
%        correction (SCOPE) at the native resolution and all scans
%    2 - optimized: fast settings and a resolution limit of SCOPE
%    3 - quick review: lower resolution of SCOPE and only the first DWI scan
%        of each b-value scheme (protocol) and the first BOLD scan of a session
%    4 - preview: lowest resolution of SCOPE (rough maps)
%    0 - high reliability: level 1 with the rs-fMRI denoising for the
%        test-retest reliability (rsfmri, see below and processScan in
%        cat_io_dcm2bids_pp_rsfmri), i.e. other measures than the levels
%        1 to 4 (the results of the other levels are processed again)
%  The parameters are given for the levels 1 to 4 and interpolated between
%  them (log-linear, levels below 1 are level 1, levels above 4 are level 4):
%    scope.res    .. resolution limit of SCOPE in mm (see scopeVDM, 1.5 mm
%                    is the native resolution of typical DWI)
%    scope.fwhm   .. spatial scales of SCOPE in mm (SPM default [8 4 2 1 0]
%                    for level 1, otherwise the scales [8 4 2 1] of at least
%                    half the resolution, as the number of conjugate gradient
%                    iterations, i.e. the time, depends little on the
%                    resolution)
%    scope.interp .. B-spline degree of SCOPE (SPM default 2 for level 1,
%                    otherwise linear)
%    onescan      .. only the first DWI scan of each b-value scheme (e.g. the
%                    standard and the advanced protocol) and the first BOLD
%                    scan of a session
%    align        .. spm_coreg settings of the alignment test of the scans
%                    with the T1w (see scannerAlignment and coregImages):
%                    sampling distances sep in mm (SPM default [4 2] below
%                    level 1.5, [6 3] below 2.5, otherwise 6), tolerances tol
%                    (SPM default, 5 times larger from level 2.5), and voxel
%                    size vx of the reference (block average, native below
%                    level 1.5, otherwise 3 mm), and the minimal field of
%                    view minfov (100 mm in each direction for all levels,
%                    otherwise the scan keeps the scanner space)
%    rsfmri       .. denoising of the rs-fMRI (see estimateMeasures in
%                    cat_io_dcm2bids_pp_rsfmri): low-pass filter of the
%                    signal in Hz (lowpass, Inf without), number of motion
%                    regressors (motion, 24 for the parameters, their
%                    derivatives, and their squares, 6 for the parameters),
%                    low-pass filter of the motion parameters in Hz
%                    (rpfilter, Inf without, for the regression and the FD
%                    of the censoring), and the FD limit of the censoring in
%                    mm (censor, Inf without), i.e. levels 1 to 4: 0.1 Hz,
%                    24, Inf, Inf; levels below 1: Inf, 6, 0.1 Hz, 0.5 mm
%
%  Evaluation of the rs-fMRI denoising of level 0 (2026-11-01, NKI-RS
%  multiband test-retest pilot, 22 subjects with T1w and two sessions one
%  week apart, REST_645 (TR 0.645 s, 10 min), REST_1400 (TR 1.4 s, 10 min),
%  and REST_CAP (TR 2.5 s, 5 min), and the mean z-matrix of the 3 scans of
%  a session; ICC(2,1) of the session pairs for the global measures and
%  the edges of the connectivity matrix, the identification rate of the
%  subject by its matrix (Finn et al. 2015), and the median absolute
%  correlation of the edges with the mean FD over the subjects (QC-FC):
%
%    measure (645/1400/CAP/session)  levels 1-4               level 0
%    ICC within-network            0.46/0.49/0.74/0.75   0.60/0.58/0.88/0.84
%    ICC between-network           0.50/0.48/0.83/0.79   0.65/0.57/0.89/0.87
%    ICC segregation               0.59/0.50/0.74/0.78   0.72/0.61/0.78/0.84
%    ICC edges (mean)              0.47/0.42/0.37/0.63   0.50/0.43/0.50/0.67
%    identification                0.91/0.77/0.68/0.95   0.89/0.84/0.75/0.95
%    QC-FC                         0.19/0.19/0.18/0.24   0.23/0.17/0.19/0.20
%
%  The FD of the multiband scans is dominated by the respiration (peak of
%  the motion parameters at 0.28-0.30 Hz, i.e. near the Nyquist frequency
%  at TR 1.4 s with a twice as high FD as at TR 0.645 s, whereas the FD of
%  the low-pass filtered parameters is about 80% lower, see Fair et al.
%  2020, Gratton et al. 2020), i.e. the censoring of the unfiltered FD
%  removes many volumes and lowers the reliability (e.g. the edges of
%  REST_1400 to 0.25 for 0.3 mm), whereas the filtered parameters improve
%  the global measures. The low-pass filter of 0.1 Hz removes most of the
%  degrees of freedom of fast TRs and of short scans (e.g. CAP: edges 0.37
%  vs. 0.45 without), as do the 24 motion regressors. Not used, as they
%  lowered the reliability: aCompCor (5 PCs of WM and CSF, edges 0.39/0.42
%  /0.18), global signal regression (0.43/0.38/0.25), and 200 or 400
%  parcels (edges 0.45/0.40/0.32 for 200, but a higher identification),
%  whereas the average of the scans of a session is the most reliable
%  measure (edges 0.63-0.67).
%
%  Alignment test (2026-10-23, one NKI-RS session, time per scan): sep [6],
%  5 x tol, and the 3 mm reference take 0.6 s instead of 3.4 s (SPM default),
%  sep [6 3] and the 3 mm reference 1.9 s,
%  for a DTI scan with the same alignment (difference < 0.2 mm translation
%  and < 1 degree rotation, Dice -0.001), and 0.7-0.9 s instead of 5-9 s for
%  field maps. The lower resolution of the scan (sep) and of the reference
%  is most important, larger tolerances alone save 20-40%, and other FWHMs
%  of the joint histogram (4-14 instead of 7) save no time (default kept).
%  Note that the coregistration of scans with a small field of view (e.g.
%  field maps with 60 mm in z) is unstable for all settings (local optima
%  with a pitch of -43 to 30 degree and the same Dice).
%
%  Evaluation with the Berlin pilot session of the DZPG (T1w, 2 DWI, and
%  rs-fMRI scans, see 'pplevels' of cat_DCM2BIDS_selftest): processing
%  time of the segmentation, DTI, and rs-fMRI, and the differences to
%  level 1 of the global measures (WM FA, tSNR, and segregation) and the
%  correlation of the FA map and the connectivity matrix with level 1
%  (measures of version 7 of 2026-10-17, times of a run without further
%  load of 2026-10-13, i.e. of version 2):
%
%    level            time   WM FA  r(FA map)  tSNR  segregation  r(conn)
%    1 full quality  26 min  0.372      1      37.8     0.731         1
%    1.5             17 min  +0.000   0.98     -0.1    +0.007       0.999
%    2 optimized      9 min  +0.001   0.98     +0.0    +0.019       0.999
%    2.5              7 min  +0.001   0.96     -0.1    +0.014       0.998
%    3 quick review   4 min  +0.001   0.95     +0.1    +0.018       0.997
%    3.5            2.5 min  +0.001   0.95     -0.2    +0.007       0.996
%    4 preview      2.5 min  +0.001   0.93     +0.2    +0.008       0.996
%
%  I.e., the global measures are the same for all levels (the segregation
%  varies most), whereas the maps differ slightly. The time of the levels 1
%  and 2 is dominated by SCOPE (about 95% of the DTI and rs-fMRI time),
%  whereas the segmentation (about 2 min) and further steps (about 0.5 min
%  per session) limit the speed-up of higher levels (no further speed-up
%  above level 3.5).
%
%  Not used (tested with this session):
%   - Subsets of the volumes save almost no time (reading all volumes takes
%     only seconds, the realignment is part of the QC), but bias the
%     measures: 13 of 64 DWI directions (farthest-point sampling, better
%     than the first or random directions) increase the WM FA by 5%; the
%     first 20% of the rs-fMRI (1.6 min) increase the within-network
%     connectivity by 50% (connectivity matrix r = 0.64 with all volumes);
%     every 5th volume keeps the connectivity pattern (r = 0.90) but lowers
%     the segregation by 26% and the FD is wrong (motion of 4 s).
%   - A larger sampling distance of the segmentation saves little time
%     (102 s for 3 mm, 68 s for 6 mm) but changes the volumes (TIV -4%, CSF
%     -11% for 6 mm), and a lower resolution of the T1w (e.g. 1.5 mm, 30 s)
%     changes the GM and WM volumes by about 20% (partial volume effects).
  lev = [1   2   3   4];                                      % levels
  res = [1.5 2.5 4   6];                                      % SCOPE resolution limit in mm
  L   = min(4,max(1,level));
  p.level      = level;
  p.scope.res  = exp(interp1(lev,log(res),L));
  if L < 1.5
    p.scope.fwhm = [8 4 2 1 0]; p.scope.interp = 2;         % SPM default
  else                                                      % fast: linear, scales of at least half the resolution
    f = [8 4 2 1]; p.scope.fwhm = f(f >= p.scope.res / 2); p.scope.interp = 1;
  end
  p.onescan    = L >= 3;
  tol = [0.02 0.02 0.02 0.001 0.001 0.001];                 % SPM default
  if L < 1.5,     p.align = struct('sep',[4 2],'tol',tol,    'vx',0);
  elseif L < 2.5, p.align = struct('sep',[6 3],'tol',tol,    'vx',3);
  else,           p.align = struct('sep',6,    'tol',5 * tol,'vx',3);
  end
  p.align.minfov = 100;                                     % mm, no coregistration of a smaller field of view
  if level < 1                                              % high reliability (level 0)
    p.rsfmri = struct('lowpass',inf,'motion',6,'rpfilter',0.1,'censor',0.5);
  else
    p.rsfmri = struct('lowpass',0.1,'motion',24,'rpfilter',inf,'censor',inf);
  end
  p.version    = 7; % version of the DTI and rs-fMRI results (older results are processed again, see
                    % levelUpdate): 2 - atlas labels by the inverse deformation (see sampleAnat),
                    % 3 - Schaefer2018 100 parcels of the rs-fMRI (before 200), 4 - coregistration to
                    % the brain-masked T1w (see coregAnat) and the maps in MNI space (DEC, b0, mean EPI),
                    % 5 - only voxels with signal in all volumes (e.g. not the edge slices of the field of
                    % view that are missing in some volumes after the realignment), 6 - realignment of
                    % the DWI without the shift of the diffusion-weighted volumes (see cat_io_dcm2bids_qc)
                    % and the non-linear coregistration to the T1w (see nonlinCoreg), 7 - margins of the
                    % choice of the scanner space and the non-linear coregistration (see coregAnat)
end
% =========================================================================
function run = levelUpdate(Pjson,opts)
%levelUpdate. True if the result Pjson of the preprocessing (with the
%  preprocessing level in method.level) has to be (re)processed, i.e. if it
%  does not exist, for opts.rerun, if it was processed with a higher
%  level (lower accuracy) than opts.pplevel (results of a lower level are
%  kept), or by an older version (method.version, see levelParameters).
  run = ~exist(Pjson,'file') || opts.rerun;
  if ~run
    J   = cat_io_json(Pjson);
    run = ~isfield(J,'method') || ~isfield(J.method,'level') || J.method.level > opts.pplevel || levelOutdated(Pjson);
  end
end
% =========================================================================
function old = levelOutdated(Pjson)
%levelOutdated. True if the result Pjson of the preprocessing was processed
%  by an older version (method.version, see levelParameters).
  J   = cat_io_json(Pjson); p = levelParameters(1);
  old = ~isfield(J,'method') || ~isfield(J.method,'version') || J.method.version < p.version;
end
% =========================================================================
function ok = hasT1w(Pjson)
%hasT1w. True if the DTI or rs-fMRI result Pjson used a T1w (method.T1w),
%  i.e. results without T1w are processed again if a T1w is available (e.g.
%  the T1w of another session of the subject, see cat_io_dcm2bids).
  ok = false;
  try
    J  = cat_io_json(Pjson);
    ok = isfield(J,'method') && isfield(J.method,'T1w') && ~isempty(J.method.T1w);
  end
end
% =========================================================================
function [Pm,Pc0,Pwc1,Pseg] = segmentanat(Pin,datatype,opts)

  %% segment on anonymized data!
  Pm = ''; Pc0 = ''; Pwc1 = ''; Pseg = '';

  if ~opts.preprocessing, return; end

  if strcmp( datatype, 'anat')
    % RD20261129: CAT-SPM-PVM denoises the input itself (ORNLM, see
    % CATsegment), i.e. opts.denoise (SANLM) is only used for the DWI and the
    % outputs have no prefix (former versions: 'sanlm_' for opts.denoise)
    prefn = '';
    segm  = 'CAT-SPM-PVM';   % segmentation method (older results are processed again)

    % label maps of former versions (l0 and wl0 of all classes, normalized
    % label map wc0, and the neuromorphometrics atlas), which are not
    % written anymore (see CATsegment and regionalVolumes)
    [pth,nam] = spm_fileparts(regexprep(Pin,'\.gz$',''));
    for pre = {'l0','wl0','wc0','neuromorphometrics_'}
      for p2 = unique({'',prefn})
        for ext = {'.nii','.nii.gz'}
          Po = fullfile(pth,[pre{1} p2{1} nam ext{1}]); if exist(Po,'file'), delete(Po); end
        end
      end
    end

    Pm   = spm_file(Pin,'prefix',['m' prefn]);
    Pc0  = spm_file(Pin,'prefix',['c0' prefn]);
    Pwc1 = spm_file(Pin,'prefix',['wc1' prefn]);
    Py   = spm_file(Pin,'prefix',['y_' prefn]);
    Pl   = spm_file(Pin,'prefix',['lotter2025_' prefn]); Plu = regexprep(Pl,'\.gz$',''); % (atlas labels of the GM
    Pt   = spm_file(Pin,'prefix',['hcp1065_' prefn]);    Ptu = regexprep(Pt,'\.gz$',''); %  and tracts of the WM)
    Pmat = spm_file(strrep(Pin,'.nii.gz','.nii'),'prefix',prefn,'suffix','_seg8','ext','mat');
    Pseg = spm_file(strrep(strrep(Pin,'.nii.gz','.nii'),[filesep 'anon_'], filesep), ...
      'prefix','catDCM2BIDSsegus_','ext','json');

    % (re)processing of segmentations of another method (former versions:
    % SPM segmentation, method.samp only) or another sampling distance; the
    % sampling distance is the same for all preprocessing levels, as the
    % volumes depend on it (e.g. TIV -4% and CSF -11% for 6 mm in SPM,
    % whereas the time is only 1.5 times lower)
    samp = [6 3];
    run  = ~exist(Pc0,'file') || ~exist(Pseg,'file') || opts.rerun;
    if ~run
      J   = cat_io_json(Pseg);
      run = ~isfield(J,'method') || ~isfield(J.method,'segment') || ~strcmp(J.method.segment,segm) || ...
            ~isfield(J.method,'samp') || ~isequal(J.method.samp(:)',samp);
      % regional volumes and atlas label maps of segmentations of older
      % versions (also of another atlas, e.g. neuromorphometrics before
      % 2026-11, or of the GM regions without the nearest region)
      if ~run && (~isfield(J,'regional') || ~isfield(J.method,'atlas') || ~strcmp(J.method.atlas,regionAtlas) || ...
          ~(exist(Pl,'file') || exist(Plu,'file')) || ~(exist(Pt,'file') || exist(Ptu,'file'))) && exist(Py,'file')
        P = cat_io_dcm2bids_helper('prepNii',{Pc0; Py},opts,0);
        try
          V = spm_vol(P{1});
          [J.regional,J.method.atlas,Yl,Yt] = regionalVolumes(spm_read_vols(V),V,P{2});
          J.software_regional = cat_io_dcm2bids_helper('software'); % (update of the segmentation of another version)
          cat_io_json(Pseg,J);
          writeLabelMap(Yl,V,Plu,'lotter2025_aparc'); writeLabelMap(Yt,V,Ptu,'hcp1065'); clear Yl Yt
          if opts.gzipi, cat_io_dcm2bids_helper('prepNiigz',{Plu; Ptu},opts); end
        catch e
          cat_io_cprintf('err','  Regional volumes failed: %s\n',e.message);
        end
        cat_io_dcm2bids_helper('prepNiigz',P,opts);
      end
    end
    if run
      stime = tic;

      % outputs of former versions with the SANLM prefix (opts.denoise)
      for pre = {'','c0','c1','c2','c3','m','y_','wc1','mwc1','lotter2025_','hcp1065_'}
        for ext = {'.nii','.nii.gz'}
          Po = fullfile(pth,[pre{1} 'sanlm_' nam ext{1}]); if exist(Po,'file'), delete(Po); end
        end
      end
      Po = fullfile(pth,['sanlm_' nam '_seg8.mat']); if exist(Po,'file'), delete(Po); end

      % CAT-SPM-PVM segmentation (ORNLM denoising, cat_spm_preproc_run with PVM)
      ornlm = CATsegment( Pin ,opts, samp);


      % CAT QC
      if opts.runqc > 1
        qcversion = 'cat_vol_qa201901x';
        Pqc = cat_io_dcm2bids_helper('prepNii',spm_file({Pin},'prefix',['c0' prefn]),opts,0);
        cat_vol_qa('p0',Pqc,Pqc,Pqc,'','',...
          struct('prefix',[qcversion '_'],'version',qcversion,'rerun',opts.rerun,'verb',0) );
      end


      % evaluate segmentation, i.e. the new (unzipped) label map, as the
      % zipped one of a previous segmentation is only replaced at the end
      seg8 = load(Pmat);
      Pc0u = regexprep(Pc0,'\.gz$','');
      if exist(Pc0u,'file'), Pc0r = Pc0u; else, Pc0r = Pc0; end %#ok<NASGU> (evalc)
      try
        evalc('V = spm_vol( Pc0r );');
      catch
        ornlm = CATsegment( Pin ,opts, samp);   % (former versions: the c0 of the QC as input)
        evalc('V = spm_vol( Pc0u );');
      end
      Y      = spm_read_vols(V);
      vx_vol = sqrt(sum(V(1).mat(1:3,1:3).^2));

      % tissue volumes
      spmus.TIV   = nnz(Y(:)>0.5) * prod(vx_vol) / 1000;
      spmus.aGMV  = nnz(round(Y(:))==2) * prod(vx_vol) / 1000;
      spmus.aWMV  = nnz(round(Y(:))==3) * prod(vx_vol) / 1000;
      spmus.aCSFV = nnz(round(Y(:))==1) * prod(vx_vol) / 1000;
      spmus.rGMV  = spmus.aGMV  ./ spmus.TIV;
      spmus.rWMV  = spmus.aWMV  ./ spmus.TIV;
      spmus.rCSFV = spmus.aCSFV ./ spmus.TIV;

      % tissue intensities
      spmus.iGM   = seg8.mn(seg8.lkp==1) * seg8.mg(seg8.lkp==1);
      spmus.iWM   = max(seg8.mn(seg8.lkp==2));
      spmus.iCSF  = min(seg8.mn(seg8.lkp==3));

      % QC like parameters
      %   ll  = log-likelihood
      %   NCR = noise-to-contrast-ratio as minimum brain tissue variance
      %         divided by the average tissue contrast
      spmus.qc.TPMll  = seg8.ll;
      spmus.qc.NCR    = min( shiftdim(seg8.vr(seg8.lkp(:)<4).^.5) ) ./ ...
                        mean( [ abs(spmus.iGM-spmus.iWM) abs(spmus.iGM-spmus.iCSF) ...
                                abs(spmus.iWM-spmus.iCSF)] * 2 * 3);
      % image quality measures of cat_spm_preproc_run (job.warp.iqm, linear
      % relative to the minimum tissue contrast) and the noise of the input
      % (NSR of the ORNLM filter)
      if isfield(seg8,'IQM'), spmus.qc.IQM = seg8.IQM; end
      if isstruct(ornlm) && isfield(ornlm,'noise'), spmus.qc.ornlmNSR = ornlm.noise; end

      % tissue volumes of the regions of the lotter2025 atlas and the label
      % maps of its GM regions and of the hcp1065 tracts in the WM (in the
      % space of the scan)
      Pyu = regexprep(Py,'\.gz$',''); if ~exist(Pyu,'file'), Pyu = Py; end
      [spmus.regional,atlas,Yl,Yt] = regionalVolumes(Y,V(1),Pyu);
      writeLabelMap(Yl,V(1),Plu,'lotter2025_aparc'); writeLabelMap(Yt,V(1),Ptu,'hcp1065'); clear Yl Yt
      spmus.method    = struct('segment',segm,'samp',samp,'duration',round(toc(stime)),'atlas',atlas);
      spmus.software  = cat_io_dcm2bids_helper('software');
      cat_io_json(Pseg,spmus);

      % zip the segmentation outputs and remove all unzipped copies (also
      % of the input and denoised image, and the unzipped c0 of the CAT QC)
      if opts.gzipi
        prefixes = {'','c0','wc1','mwc1','m','y_','lotter2025_','hcp1065_'};
        prefns   = unique({'',prefn});
        for pri = 1:numel(prefixes)
          for pfi = 1:numel(prefns)
            file = spm_file(strrep(Pin,'.nii.gz','.nii'),'prefix',[prefixes{pri} prefns{pfi}]);
            if exist(file,'file'), cat_io_dcm2bids_helper('prepNiigz',file,opts); end
          end
        end
      end
    end
  end
end
% =========================================================================
function [R,atlas,Yl,Yt] = regionalVolumes(Y,V,Py)
%regionalVolumes. Tissue volumes in ml of the regions of the lotter2025
%  atlas of CAT (FreeSurfer Desikan-Killiany parcellation and segmentation
%  of the MNI template, Lotter 2025) in the native space of the label map Y
%  of the segmentation (V, CSF 1, GM 2, WM 3), i.e. its labels by the
%  inverse of the deformation Py of the segmentation (nearest neighbor, see
%  inverseDeformation), for the tissues of each region (see atlasTable,
%  e.g. Vgm of cortical regions and Vcsf of the ventricles), as structure
%  with the region keys (hemisphere and abbreviation, e.g. lSFG) and the
%  ROIid of the atlas, the label map Yl of its GM regions in the GM of the
%  segmentation (uint16, grid of Y, see writeLabelMap), as the atlas is a
%  GM parcellation, and the label map Yt of the tracts of the hcp1065
%  atlas of CAT (Yeh 2022) in the WM of the segmentation. The GM of the
%  segmentation gets the nearest GM region of the atlas (see sampleAtlas),
%  as its GM is not exactly the GM of the atlas after the registration
%  (otherwise holes and isolated voxels of the GM regions).
  atlas = regionAtlas;
  T   = atlasTable('lotter2025_aparc');

  % atlas labels and tissues of the brain voxels
  b   = find(Y > 0.5);
  iy  = reshape(inverseDeformation(Py,V),[],3);
  mni = [double(iy(b,:))'; ones(1,numel(b))]; clear iy
  lab = sampleAtlas('lotter2025_aparc',mni);       % (WM and CSF regions)
  lgm = sampleAtlas('lotter2025_aparc',mni,'gm');  % (GM regions)
  t   = round(Y(b))';
  vx  = abs(det(V.mat(1:3,1:3))) / 1000;

  R = struct(); fn = {'Vcsf','Vgm','Vwm'};
  for ri = 1:numel(T.id)
    r = struct('ROIid',T.id(ri));
    for ti = find(T.tissue(ri,:))
      if ti == 2, l = lgm; else, l = lab; end
      r.(fn{ti}) = nnz(l == T.id(ri) & t == ti) * vx;
    end
    R.(T.key{ri}) = r;
  end
  if nargout > 2
    gm = t == 2 & lgm > 0;
    Yl = zeros(size(Y),'uint16'); Yl(b(gm)) = lgm(gm);
  end
  if nargout > 3
    wm = t == 3; tr = sampleAtlas('hcp1065',mni);
    Yt = zeros(size(Y),'uint16'); Yt(b(wm)) = tr(wm);
  end
end
% =========================================================================
function atlas = regionAtlas
%regionAtlas. Name of the atlas of the regional volumes (see
%  regionalVolumes), e.g. to update the results of other atlases.
  atlas = 'lotter2025_aparc (CAT, nearest GM region)';
end
% =========================================================================
function lab = sampleAtlas(name,mni,fill)
%sampleAtlas. Labels of the CAT atlas name (templates_MNI152NLin2009cAsym)
%  at the MNI coordinates mni (4 x n, nearest neighbor) as row vector,
%  with fill the label of the nearest GM region (true or 'gm', see
%  atlasTable) or of the nearest region ('all') also outside these regions
%  of the atlas (e.g. its WM and CSF, prepared once).
  persistent cache
  if ~exist('fill','var') || isequal(fill,false), fill = ''; elseif isequal(fill,true), fill = 'gm'; end
  Va  = spm_vol(fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym',[name '.nii']));
  X   = Va.mat \ mni;
  if ~isempty(fill)
    if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
    key = [name '_' fill];
    if ~isKey(cache,key)
      Ya = single(round(spm_read_vols(Va))); T = atlasTable(name);
      if strcmp(fill,'gm'), m = ismember(Ya,T.id(T.tissue(:,2))); else, m = Ya > 0; end
      [~,I] = cat_vbdist(single(m)); cache(key) = Ya(I);
    end
    lab = round(spm_sample_vol(cache(key),X(1,:),X(2,:),X(3,:),0));
  else
    lab = round(spm_sample_vol(Va,X(1,:),X(2,:),X(3,:),0));
  end
end
% =========================================================================
function A = atlasMaps(Y,V,Py)
%atlasMaps. Label maps of the lotter2025 atlas in the grid of the label map
%  Y of the segmentation (V, CSF 1, GM 2, WM 3, by the inverse deformation
%  Py, see regionalVolumes) for the surface reconstruction (see
%  cat_io_dcm2bids_pp_surf): the GM regions of the brain voxels (nearest GM
%  region, uint16) gm, the hemispheres side (1 left, 2 right, 0 cerebellum,
%  brainstem, and fourth ventricle, structures of both hemispheres by the
%  MNI x coordinate, e.g. the corpus callosum), the deep structures fill
%  (basal ganglia, thalamus, ventral diencephalon, ventricles, corpus 
%  callosum, and WM hypointensities, filled as WM, i.e. the medial wall),
%  and the hippocampus and
%  amygdala hc (logical, not filled).
  T   = atlasTable('lotter2025_aparc');
  b   = find(Y > 0.5);
  iy  = reshape(inverseDeformation(Py,V),[],3);
  mni = [double(iy(b,:))'; ones(1,numel(b))]; clear iy
  lab = sampleAtlas('lotter2025_aparc',mni,'all');
  lgm = sampleAtlas('lotter2025_aparc',mni,'gm');
  % hemisphere of each label (both hemispheres by the MNI x coordinate)
  h   = zeros(1,max(T.id)); h(T.id) = cellfun(@(k) max([0 find('lrb' == k(1),1)]),T.key);
  h(T.id(ismember(T.abbr,{'CB','CBWM','BS','V4'}))) = 0;
  s   = zeros(size(lab)); s(lab > 0) = h(lab(lab > 0));
  s(s == 3) = 1 + (mni(1,s == 3) > 0);
  A   = struct('gm',zeros(size(Y),'uint16'),'side',zeros(size(Y),'uint8'),'fill',false(size(Y)),'hc',false(size(Y)));
  A.gm(b)   = lgm;
  A.side(b) = s;
  A.fill(b) = ismember(lab,T.id(ismember(T.abbr,{'THA','CAU','PUT','PAL','NAcc','VDC','LV','ILV','V3','WMH','CCp','CCmp','CCc','CCma','CCa'})));
  A.hc(b)   = ismember(lab,T.id(ismember(T.abbr,{'HIP','AMY'})));
end
% =========================================================================
function writeLabelMap(Yl,V,P,name)
%writeLabelMap. Label map Yl of the atlas name (lotter2025_aparc or
%  hcp1065 of CAT, see regionalVolumes) in the grid V of the label map of
%  the segmentation as uint16 image P (e.g. for the rendering, see
%  cat_io_dcm2bids_render).
  Vl = struct('fname',P,'dim',V.dim(1:3),'mat',V.mat,'dt',[spm_type('uint16') spm_platform('bigend')], ...
    'pinfo',[1;0;0],'descrip',sprintf('%s labels (CAT, inverse deformation of the segmentation)',name));
  if exist(P,'file'), delete(P); end
  spm_write_vol(Vl,Yl);
end
% =========================================================================
function T = atlasTable(name)
%atlasTable. Regions of the CAT atlas name (templates_MNI152NLin2009cAsym/
%  <name>.csv) with their ROIid (id), key (hemisphere l/r/b and
%  abbreviation, e.g. lSFG, as field name of the regional results), short
%  abbreviation (abbr, without hemisphere, e.g. for the labels in the
%  rendering), name (ROIname), color (rgb, 0-1), tissues (logical
%  columns CSF, GM, WM), lobe (e.g. frontal, see lobeVolumes), and group
%  (major tract, see majorTracts). The regions of the lotter2025 atlases
%  (FreeSurfer names) get the common abbreviations of the Desikan-Killiany
%  regions and the aseg structures and their lobes (see dkAbbr), the GM
%  tissue for the cortex and the subcortical structures (also the WM for
%  the brainstem and ventral diencephalon), the WM for white matter and
%  corpus callosum, and the CSF for the ventricles and CSF. The tracts of
%  hcp1065 (abbreviations of DSI Studio) are WM regions, where the major
%  tracts form groups (AF, SLF I-III, IFOF, ILF, UF, CST, and the corpus
%  callosum CC with body, forceps major and minor, and tapetum). Other
%  atlases use the tissue columns of their table (Vcsf, Vgm, Vwm). The
%  tables are read once.
  persistent cache
  if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
  if isKey(cache,name), T = cache(name); return; end
  C   = regexp(fileread(fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym',[name '.csv'])),'\r?\n','split');
  C   = C(~cellfun('isempty',strtrim(C)));
  C   = cellfun(@(l) strsplit(l,';'),C,'UniformOutput',false); hdr = C{1}; C = vertcat(C{2:end});
  col = @(f) strtrim(C(:,strcmp(hdr,f)));
  T   = struct('id',str2double(col('ROIid')),'key',{col('ROIabbr')},'abbr',{col('ROIabbr')}, ...
    'name',{col('ROIname')},'rgb',0.6 * ones(size(C,1),3),'tissue',false(size(C,1),3), ...
    'lobe',{repmat({''},size(C,1),1)},'group',{repmat({''},size(C,1),1)});
  rgb = col('ROIcolor');
  for ri = 1:numel(rgb)
    v = str2double(strsplit(rgb{ri},' ')); if numel(v) == 3 && all(isfinite(v)), T.rgb(ri,:) = v / 255; end
  end
  if startsWith(name,'lotter2025')
    for ri = 1:numel(T.id)
      [T.abbr{ri},T.tissue(ri,:),T.lobe{ri}] = dkAbbr(T.key{ri}(2:end));
      T.key{ri} = matlab.lang.makeValidName([T.key{ri}(1) T.abbr{ri}]);
    end
  elseif strcmp(name,'hcp1065')
    T.abbr = cellfun(@(a) a(2:end),T.abbr,'UniformOutput',false); T.tissue(:,3) = true;
    T.group(ismember(T.abbr,{'AF','IFOF','ILF','UF','CST'})) = T.abbr(ismember(T.abbr,{'AF','IFOF','ILF','UF','CST'}));
    T.group(ismember(T.abbr,{'SLF1','SLF2','SLF3'}))         = {'SLF'};
    T.group(ismember(T.abbr,{'CCB','CCFMa','CCFMi','CCT'}))  = {'CC'};
  else
    T.key  = cellfun(@regionKey,T.name,'UniformOutput',false); T.abbr = T.key;
    T.tissue = str2double([col('Vcsf') col('Vgm') col('Vwm')]) > 0;
  end
  cache(name) = T;
end
% =========================================================================
function [abbr,tissue,lobe] = dkAbbr(name)
%dkAbbr. Common abbreviation of a region of the lotter2025 atlases (FreeSurfer
%  name without hemisphere, e.g. superiorfrontal or Thalamus), its
%  tissues [CSF GM WM], and its lobe (see lobeVolumes): the Desikan-Killiany
%  regions (cortex, GM, lobes of FreeSurfer with cingulate and insula), the
%  aseg structures (subcortical GM, WM, ventricles, and CSF, no lobe for
%  the brainstem and ventral diencephalon), otherwise the name (e.g.
%  regions of the DKT or Destrieux parcellation, GM, no lobe).
  D = {
    'bankssts','BSTS'; 'caudalanteriorcingulate','cACC'; 'caudalmiddlefrontal','cMFG'; 'cuneus','CUN';
    'entorhinal','ENT'; 'fusiform','FUS'; 'inferiorparietal','IPL'; 'inferiortemporal','ITG';
    'isthmuscingulate','iCC'; 'lateraloccipital','LOC'; 'lateralorbitofrontal','lOFC'; 'lingual','LING';
    'medialorbitofrontal','mOFC'; 'middletemporal','MTG'; 'parahippocampal','PHG'; 'paracentral','PCL';
    'parsopercularis','pOPER'; 'parsorbitalis','pORB'; 'parstriangularis','pTRI'; 'pericalcarine','PCAL';
    'postcentral','PoCG'; 'posteriorcingulate','PCC'; 'precentral','PrCG'; 'precuneus','PCUN';
    'rostralanteriorcingulate','rACC'; 'rostralmiddlefrontal','rMFG'; 'superiorfrontal','SFG';
    'superiorparietal','SPL'; 'superiortemporal','STG'; 'supramarginal','SMG'; 'frontalpole','FP';
    'temporalpole','TP'; 'transversetemporal','TTG'; 'insula','INS';
    'Thalamus','THA'; 'Caudate','CAU'; 'Putamen','PUT'; 'Pallidum','PAL'; 'Hippocampus','HIP';
    'Amygdala','AMY'; 'Accumbensarea','NAcc'; 'VentralDC','VDC'; 'CerebellumCortex','CB'; 'BrainStem','BS';
    'CerebralWhiteMatter','WM'; 'CerebellumWhiteMatter','CBWM'; 'WMhypointensities','WMH';
    'CC_Posterior','CCp'; 'CC_Mid_Posterior','CCmp'; 'CC_Central','CCc'; 'CC_Mid_Anterior','CCma'; 'CC_Anterior','CCa';
    'LateralVentricle','LV'; 'InfLatVent','ILV'; '3rdVentricle','V3'; '4thVentricle','V4'; 'CSF','CSF'};
  k = find(strcmp(D(:,1),name),1);
  if isempty(k), abbr = name; else, abbr = D{k,2}; end
  if any(strcmp(abbr,{'WM','CBWM','WMH','CCp','CCmp','CCc','CCma','CCa'}))
    tissue = [false false true];
  elseif any(strcmp(abbr,{'LV','ILV','V3','V4','CSF'}))
    tissue = [true false false];
  elseif any(strcmp(abbr,{'BS','VDC'}))
    tissue = [false true true];
  else
    tissue = [false true false];
  end
  L = {
    'frontal',     {'SFG','rMFG','cMFG','pOPER','pTRI','pORB','lOFC','mOFC','PrCG','PCL','FP'};
    'temporal',    {'STG','MTG','ITG','BSTS','FUS','TTG','ENT','PHG','TP'};
    'parietal',    {'SPL','IPL','SMG','PoCG','PCUN'};
    'occipital',   {'LOC','LING','CUN','PCAL'};
    'cingulate',   {'cACC','rACC','PCC','iCC'};
    'insula',      {'INS'};
    'subcortical', {'THA','CAU','PUT','PAL','NAcc','AMY'};
    'hippocampus', {'HIP'};
    'cerebellum',  {'CB'}};
  k = find(cellfun(@(r) any(strcmp(r,abbr)),L(:,2)),1);
  if isempty(k), lobe = ''; else, lobe = L{k,1}; end
end
% =========================================================================
function L = lobeVolumes(R,TIV)
%lobeVolumes. GM volumes of the lobes (frontal, temporal, parietal,
%  occipital, cingulate, insula) and of the subcortical structures (basal
%  ganglia, thalamus, and amygdala), hippocampus, and cerebellum (cortex)
%  in % of the TIV, i.e. the sum of their regions of both hemispheres of
%  the regional volumes R of the lotter2025 atlas (see regionalVolumes and
%  atlasTable, without the brainstem and ventral diencephalon of GM and
%  WM), and the asymmetry of these regions (left - right in % of their
%  mean volume).
  T = atlasTable('lotter2025_aparc');
  L = struct('frontal',0,'temporal',0,'parietal',0,'occipital',0,'cingulate',0,'insula',0, ...
    'subcortical',0,'hippocampus',0,'cerebellum',0,'asymmetry',nan);
  vh = [0 0];
  for ri = 1:numel(T.id)
    if isempty(T.lobe{ri}) || ~isfield(R,T.key{ri}), continue; end
    r = R.(T.key{ri}); v = 0;
    for f = {'Vcsf','Vgm','Vwm'}, if isfield(r,f{1}) && isfinite(r.(f{1})), v = v + r.(f{1}); end; end
    L.(T.lobe{ri}) = L.(T.lobe{ri}) + 100 * v / TIV;
    h = find('lr' == T.key{ri}(1)); if ~isempty(h), vh(h) = vh(h) + v; end
  end
  if sum(vh) > 0, L.asymmetry = 200 * (vh(1) - vh(2)) / sum(vh); end
end
% =========================================================================
function G = majorTracts
%majorTracts. Major tracts of the hcp1065 atlas (groups of its tracts, see
%  atlasTable) of each hemisphere (or both, e.g. bCC) with their key (e.g.
%  lSLF), abbreviation (e.g. SLF), color (of the first tract of the group),
%  and the ROIid of the tracts (cell).
  T = atlasTable('hcp1065');
  G = struct('key',{{}},'abbr',{{}},'rgb',zeros(0,3),'ids',{{}});
  for gr = {'AF','SLF','IFOF','ILF','UF','CST','CC'}
    for h = 'lrb'
      ri = find(strcmp(T.group,gr{1}) & cellfun(@(k) k(1) == h,T.key));
      if isempty(ri), continue; end
      G.key{end+1} = [h gr{1}]; G.abbr{end+1} = gr{1}; G.rgb(end+1,:) = T.rgb(ri(1),:); G.ids{end+1} = T.id(ri)';
    end
  end
end
% =========================================================================
function iy = inverseDeformation(Py,Vn)
%inverseDeformation. MNI coordinates (mm) of the voxels of the native grid
%  Vn (dim and mat, e.g. of the label map) as dim x 3 array by the inverse
%  of the deformation Py of the SPM segmentation, as the deformation field
%  y_ is given in the template space with the native coordinates of each
%  template voxel (see spm_preproc_write8 and the inverse of
%  spm_deformations).
  N  = nifti(Py);
  y  = single(reshape(N.dat(:,:,:,1,:),[N.dat.dim(1:3) 3]));
  M0 = N.mat; M0(4,:) = [0 0 0 1];
  iy = spm_diffeo('invdef',y,Vn.dim(1:3),inv(Vn.mat),M0);
end
% =========================================================================
function key = regionKey(name)
%regionKey. Short name of a region of the neuromorphometrics atlas, i.e.
%  the hemisphere (l/r) and the abbreviation of cortical regions (e.g.
%  rAIns of "Right AIns anterior insula") or the name without spaces (e.g.
%  lCerebralWhiteMatter or x3rdVentricle).
  t = strsplit(strtrim(name)); h = '';
  if any(strcmp(t{1},{'Left','Right'})), h = lower(t{1}(1)); t = t(2:end); end
  if numel(t) > 1 && isstrprop(t{2}(1),'lower')
    k = t{1};
  else
    k = strjoin(cellfun(@(w) [upper(w(1)) w(2:end)],t,'UniformOutput',false),'');
  end
  key = matlab.lang.makeValidName([h k]);
end
% =========================================================================
function ornlm = CATsegment(Pfile,opts,samp)
%CATsegment. CAT-SPM-PVM segmentation of an anatomical scan (RD20261129):
%  ORNLM denoising (cat_vol_ornlm, temporary file ornlm_*) and the SPM
%  unified segmentation of CAT (cat_spm_preproc_run) with the settings of
%  the areadenoising evaluation (method CAT-SPM-PVM: ngaus [1 2 2 4 5 7],
%  minimum Rician noise 0.03, coarse-to-fine sampling samp, original SPM
%  estimation (refined 0), image quality measures) and the partial volume
%  model of all classes in the write step (job.warp.pvm, noise-adaptive
%  MRF), which also writes the label map c0 (CSF 1, GM 2, WM 3, PV
%  fractions).  The registration keeps the parameters of the former SPM
%  segmentation (affreg 'subj', as the scans are already in MNI space, and
%  the lower warping regularization).  The outputs of the temporary file
%  are renamed to the input (c0-c3, m, y_, wc1, mwc1, _seg8.mat, pvm_).
%  ornlm .. info of the ORNLM filter (noise = NSR, Tth, h, time)

  Pfile = char(cat_io_dcm2bids_helper('prepNii',Pfile,opts,0));
  [pth,nam,ext] = spm_fileparts(Pfile);

  % ORNLM denoising of a temporary copy (the segmentation outputs get its name)
  [Po,ornlm] = cat_vol_ornlm(Pfile,struct('prefix','ornlm_','verb',0));
  Po = char(Po);

  % segmentation (6 TPM classes: GM, WM, CSF native; GM warped (un)modulated)
  Ptpm = fullfile(spm('dir'),'tpm','TPM.nii'); ngaus = [1 2 2 4 5 7];
  job.channel = struct('vols',{{Po}},'biasreg',0.001,'biasfwhm',60,'write',[0 1]);
  for ci = 1:numel(ngaus)
    job.tissue(ci) = struct('tpm',{{sprintf('%s,%d',Ptpm,ci)}},'ngaus',ngaus(ci),'native',[ci<=3 0],'warped',[ci==1 ci==1]);
  end
  job.warp = struct('mrf',Inf,'cleanup',1,'reg',[0 0.0001 0.05 0.005 0.02],'affreg','subj','fwhm',0, ...
    'samp',samp,'write',[0 1],'vox',1.5,'bb',NaN(2,3),'nproc',0,'refined',0,'denoise',0,'intnorm',0, ...
    'noise',0.03,'noisetype','rician','iqm',1,'wpcorr',0,'pvm',struct('do',1,'c0',1));
  try
    cat_spm_preproc_run(job);
  catch e
    if exist(Po,'file'), delete(Po); end
    rethrow(e);
  end
  delete(Po);

  % outputs of the temporary file -> names of the input
  for pre = {'c0','c1','c2','c3','m','y_','wc1','mwc1'}
    Ps = fullfile(pth,[pre{1} 'ornlm_' nam ext]);
    if exist(Ps,'file'), movefile(Ps,fullfile(pth,[pre{1} nam ext])); end
  end
  for pf = {{'ornlm_',nam,'_seg8.mat'},{'pvm_ornlm_',nam,'.mat'}}
    Ps = fullfile(pth,[pf{1}{1} pf{1}{2} pf{1}{3}]);
    if exist(Ps,'file'), movefile(Ps,fullfile(pth,[regexprep(pf{1}{1},'ornlm_$','') pf{1}{2} pf{1}{3}])); end
  end
end
% =========================================================================
function S = writeSessionAffines(Pdbdirpath,Pdbnii,datatype,suffix,BIDSpathd,sub,ses,opts,BIDSfile,Pprot,R)
%writeSessionAffines. Affine registration to MNI space for each session
%  with the orientation rating of the session and the coverage rating of
%  its scans.
%  The scans of a session share the same scanner space and therefore the
%  same registration. The Affine of the segmentation (seg8.mat) with the
%  best log-likelihood is used, otherwise spm_maff8 estimates it for the
%  (best) anatomical scan. The Affine and its rigid part are saved as
%    derivatives/catDCM2BIDS/sub-*/ses-*/catDCM2BIDSaffine_sub-*_ses-*.json
%  that maps world (scanner) coordinates to MNI coordinates (with the BIDS
%  file of the source scan).
%  The orientation of the session is measured by the RMSE of the translation
%  (OTM, offset of the image origin from the MNI origin in mm) and of the
%  rotation (ORM, in degree) of the registration with their ratings (OTR,
%  ORR, marks 1-6 by opts.orientation) and their power mean as session orientation
%  rating (SOR), which are saved in this JSON (qualitymeasures/qualityrating).
%  The RMSE fits better than the largest translation/rotation, as a
%  rotation around one axis is registered faster than the same rotation
%  around all axes (whereas the registration itself was robust up to 100 mm
%  and 60 degree in tests). The coverage of each scan (BBM/BBR, see
%  cat_io_dcm2bids_overlap) with the mask of its protocol Pprot
%  (<protocol>_msk.nii if available) is added to its QC JSON in the
%  derivatives (catDCM2BIDSqc_<BIDSfile>.json). The scans of a session
%  share the scanner space unless the subject (or table) was repositioned
%  between the scans (e.g. a z offset of 35-60 mm of the EPI in two NKI-TRT
%  sessions), i.e. the other scans of a session with an anatomical scan are
%  tested by their alignment with it (see scannerAlignment) and use their
%  coregistration if necessary (alignment in the QC JSON, also for the
%  renderings). The ratings are printed in one line per session.
%  A given registration R (Affine, method, src, ll, e.g. of a session
%  without anatomical scan by the coregistration of its DTI or rs-fMRI to
%  the T1w of another session, see coregSessionAffine) replaces the
%  registration of the anatomical scan.
%  The other scans of the session are tested for a left-right mirror
%  relative to the anatomical scan (see flipScans, flipTest, and
%  flipVerdict; the test of each scan and the verdict in the QC JSONs of
%  the scans and of the anatomical scan, leftright, with a warning, and the
%  quarantine of mirrored sessions, see cat_io_dcm2bids_process).
%  S is a structure array with the database session directory (dbses), the
%  Affine (empty without registration), the SOR, and the left-right
%  verdict (leftright, empty without test) of each session.

  S = struct('dbses',{},'Affine',{},'SOR',{},'leftright',{});
  if ~exist('BIDSfile','var'), BIDSfile = cell(size(Pdbnii)); end
  if ~exist('Pprot','var'),    Pprot    = cell(size(Pdbnii)); end
  if ~exist('R','var'),        R        = []; end
  valid = find(~cellfun('isempty',BIDSpathd) & ~cellfun('isempty',Pdbdirpath));
  if isempty(valid), return; end
  MarkColor = cat_io_colormaps('marks+',40);
  col2mark  = @(val) MarkColor(min(size(MarkColor,1)-3,max(1,floor( val/9.5 * size(MarkColor,1)))),:);
  mark      = @(x,s) max(0.5,min(10.5,(x - s(1)) / (s(2) - s(1)) * 5 + 1)); % as qualityRating in cat_io_dcm2bids_qc

  % group by database session directory (sub-*/ses-*/snr-*)
  dbses     = cellfun(@fileparts, Pdbdirpath(valid), 'UniformOutput', false);
  [udb,~,u] = unique(dbses);
  for si = 1:numel(udb)
    ids = valid(u==si);
    S(si).dbses = udb{si}; S(si).Affine = []; S(si).SOR = nan; S(si).leftright = [];
    sesline = sprintf('session %s',spm_str_manip(spm_file(udb{si},'basename'),'l50'));
    if ~isempty(R)
      Affine = R.Affine; method = R.method; src = R.src; ll = R.ll;
    else
      [Affine,method,src,ll] = getSessionAffine(udb{si}, Pdbnii(ids), datatype(ids), suffix(ids), opts);
    end
    if isempty(Affine)
      cat_io_cprintf([.5 .5 .5],'%60s : no registration (no anatomical scan)\n',sesline);
      continue
    end
    imat  = spm_imatrix(Affine);
    Rigid = spm_matrix(imat(1:6));

    % source scan by its BIDS file (the database names have personal data)
    bn  = regexprep(spm_file(Pdbnii(ids),'filename'),'\.nii(\.gz)?$','');
    k   = find(~cellfun('isempty',bn) & cellfun(@(b) contains(src,b),bn),1);
    if isempty(k) || isempty(BIDSfile{ids(k)}), src = ''; else, src = spm_file(BIDSfile{ids(k)},'ext','.nii.gz'); end

    % orientation measures (RMSE of the translation and rotation) and ratings
    QM = struct('OTM',sqrt(mean(imat(1:3).^2)),'ORM',sqrt(mean((imat(4:6)*180/pi).^2)));
    QR = struct('OTR',mark(QM.OTM,opts.orientation.OTM),'ORR',mark(QM.ORM,opts.orientation.ORM));
    QR.SOR = cat_io_dcm2bids_helper('ratingMean',[QR.OTR QR.ORR]);
    S(si).Affine = Affine; S(si).SOR = QR.SOR;

    % save in the derivatives session directory of each BIDS (sub)directory
    Psesd = cellfun(@fileparts, BIDSpathd(ids), 'UniformOutput', false);
    [uses,ui] = unique(Psesd);
    for di = 1:numel(uses)
      id = ids(ui(di));
      if isempty(ses{id}), sesname = sub{id}; else, sesname = [sub{id} '_' ses{id}]; end
      if ~exist(uses{di},'dir'), mkdir(uses{di}); end
      cat_io_json(fullfile(uses{di},['catDCM2BIDSaffine_' sesname '.json']), ...
        struct('Affine',Affine,'Rigid',Rigid,'method',method,'source',src,'ll',ll, ...
        'qualitymeasures',QM,'qualityrating',QR, ...
        'info','Affine and rigid transformation from world (scanner) to MNI coordinates.'));
    end

    % coverage of each scan (added to its QC JSON in the derivatives) with
    % the alignment of the non-anatomical scans with the anatomical scan of
    % the session (not for a given registration, i.e. by the coregistration
    % of the session without anatomical scan), cached in the database
    % session directory (see alignmentKey), as the alignment test loads the
    % T1w and coregisters the scans that are not aligned with it
    BBM = nan(size(ids)); BBR = BBM; rep = false(size(ids)); LR = cell(size(ids));
    Aanat = struct([]); T1 = [];
    if isempty(R) && strcmp(method,'seg8'), Aanat = sessionAnat(Pdbnii(ids),datatype(ids),suffix(ids)); end
    lrtest = flipScans(Pdbnii(ids),BIDSfile(ids),datatype(ids),Aanat); % (scans of the left-right test)
    Pcache = fullfile(udb{si},'catDCM2BIDSalign.mat'); C = struct('scan',{},'key',{},'Qa',{},'BBM',{},'BBR',{},'LR',{});
    if exist(Pcache,'file') && ~opts.rerun
      try %#ok<TRYNC> (only caches with the same fields)
        L = load(Pcache,'C');
        if ~isfield(L.C,'LR') && ~isempty(L.C), [L.C.LR] = deal([]); end % (caches before the left-right test)
        if isequal(fieldnames(L.C),fieldnames(C)), C = L.C; end
      end
    end
    newC = false;
    for ii = 1:numel(ids)
      id = ids(ii);
      if isempty(Pdbnii{id}) || ~exist(Pdbnii{id},'file') || isempty(BIDSfile{id}), continue; end
      if isempty(Pprot{id}), Pmsk = ''; else, Pmsk = spm_file(Pprot{id},'suffix','_msk','ext','.nii'); end
      Mc = eye(4); Qa = [];
      align = ~isempty(Aanat) && ~strcmp(datatype{id},'anat') && ...
          isempty(regexp(spm_file(BIDSfile{id},'basename'),'(_part-phase_|_phase(diff|1|2)?|_fieldmap)(\.nii)?$|_part-phase_','once'));
      scan = Pdbnii{id}(numel(udb{si})+2:end);
      key  = alignmentKey(Pdbnii{id},datatype{id},Aanat,align,Pmsk,Affine,opts,lrtest(ii));
      ci   = find(strcmp({C.scan},scan),1);
      if ~isempty(ci) && isequaln(keyNames(C(ci).key),keyNames(key))
        Qa = C(ci).Qa; BBM(ii) = C(ci).BBM; BBR(ii) = C(ci).BBR; rep(ii) = isfield(Qa,'coreg'); LR{ii} = C(ci).LR;
      else
        ok = true;
        if align
          try
            [Mc,Qa,T1] = scannerAlignment(Pdbnii{id},datatype{id},Aanat,T1,opts); rep(ii) = isfield(Qa,'coreg');
          catch e
            cat_io_cprintf('warn','  alignment test failed for "%s": %s\n',spm_file(BIDSfile{id},'basename'),e.message);
            Mc = eye(4); Qa = []; ok = false;
          end
        end
        if lrtest(ii)
          try
            T1 = anatImages(Aanat,T1,opts); [Y,V] = scanImage(Pdbnii{id},datatype{id},opts);
            LR{ii} = flipTest(Y,V,T1); clear Y
          catch e
            cat_io_cprintf('warn','  left-right test failed for "%s": %s\n',spm_file(BIDSfile{id},'basename'),e.message);
            ok = false;
          end
        end
        try
          [~,~,Pcov] = cat_io_dcm2bids_helper('conversionInfo',Pdbnii{id}); % (merged echoes)
          if isempty(Pcov), Pcov = Pdbnii{id}; end
          [BBM(ii),BBR(ii)] = cat_io_dcm2bids_overlap('coverage',Pcov,Affine * Mc,Pmsk,opts,datatype{id});
        catch e
          cat_io_cprintf('err','  coverage failed for "%s": %s\n',Pdbnii{id},e.message);
          continue
        end
        if ok % (failed alignment and left-right tests are not cached)
          if isempty(ci), ci = numel(C) + 1; end
          C(ci) = struct('scan',scan,'key',key,'Qa',Qa,'BBM',BBM(ii),'BBR',BBR(ii),'LR',LR{ii}); newC = true;
        end
      end
      Pqcj = fullfile(BIDSpathd{id},['catDCM2BIDSqc_' spm_file(BIDSfile{id},'basename') '.json']);
      if exist(Pqcj,'file'), J = cat_io_json(Pqcj); else, J = struct(); end
      J.qualitymeasures.BBM = BBM(ii); J.qualityrating.BBR = BBR(ii);
      if ~isempty(Qa), J.alignment = Qa; elseif isfield(J,'alignment'), J = rmfield(J,'alignment'); end
      if ~isempty(LR{ii}), J.leftright = LR{ii}; elseif isfield(J,'leftright'), J = rmfield(J,'leftright'); end
      if ~exist(BIDSpathd{id},'dir'), mkdir(BIDSpathd{id}); end
      cat_io_json(Pqcj,J);
    end
    if newC
      try save(Pcache,'C'); end %#ok<TRYNC>
    end

    % left-right verdict of the anatomical scan (in its QC JSON)
    if ~isempty(Aanat) && any(lrtest) && ~isempty(BIDSfile{ids(Aanat.i)})
      ia = ids(Aanat.i);
      F  = flipVerdict(LR,regexprep(spm_file(BIDSfile(ids),'basename'),'^sub-[^_]+_(ses-[^_]+_)?',''));
      S(si).leftright = F;
      Pqcj = fullfile(BIDSpathd{ia},['catDCM2BIDSqc_' spm_file(BIDSfile{ia},'basename') '.json']);
      if exist(Pqcj,'file'), J = cat_io_json(Pqcj); else, J = struct(); end
      if ~isempty(F), J.leftright = F; elseif isfield(J,'leftright'), J = rmfield(J,'leftright'); end
      cat_io_json(Pqcj,J);
    end

    % session line: orientation measures and ratings, worst coverage
    fprintf('%60s : ',sesline);
    cat_io_cprintf([0 0 0.5],'%-61s',sprintf('MNI %s: origin %0.1f mm, rotation %0.1f%s (RMSE)', ...
      method,QM.OTM,QM.ORM,char(176)));
    for fn = {'OTR','ORR','SOR'}
      fprintf(' %s',fn{1}); cat_io_cprintf(col2mark(QR.(fn{1})),'%4.1f',QR.(fn{1}));
    end
    if any(~isnan(BBR))
      [~,wi] = max(BBR);
      fprintf('  coverage BBR'); cat_io_cprintf(col2mark(BBR(wi)),'%4.1f',BBR(wi));
      fprintf(' (%0.1f%% missing: %s)',BBM(wi),regexprep(spm_file(BIDSfile{ids(wi)},'basename'),'^sub-[^_]+_(ses-[^_]+_)?',''));
    end
    fprintf('\n');
    if any(rep)
      cat_io_cprintf('warn','%60s : %d scan(s) not aligned with the anatomical scan (repositioning?): coverage and renderings by coregistration\n', ...
        '',nnz(rep));
    end
    F = S(si).leftright;
    if ~isempty(F)
      dtxt = strjoin(cellfun(@(n,d) sprintf('%s %+0.1f',regexp(n,'[^_]+$','match','once'),d),F.scans(:)',num2cell(F.d(:)'), ...
        'UniformOutput',false),', ');
      if strcmp(F.verdict,'mirrored')
        cat_io_cprintf('err','%60s : left-right mirrored scans: %d of %d scans fit the mirror of the anatomical scan better (NMI %s%%)\n', ...
          '',nnz(F.d < -F.limit),numel(F.d),dtxt);
      elseif any(F.d < -F.limit)
        cat_io_cprintf('warn','%60s : left-right test unclear, %d of %d scans fit the mirror of the anatomical scan better (NMI %s%%)\n', ...
          '',nnz(F.d < -F.limit),numel(F.d),dtxt);
      end
    end
  end
end
% =========================================================================
function key = alignmentKey(Pnii,datatype,A,align,Pmsk,Affine,opts,lr)
%alignmentKey. Inputs of the alignment test, left-right test (lr, see
%  flipTest), and coverage of the scan Pnii (see writeSessionAffines and
%  scannerAlignment): the files (name, date, and size) of the scan, its
%  sidecar (e.g. the dcm2niix warnings), its b-values, its merged echoes,
%  its denoised average of the QC, the bias-corrected image and label map
%  of the anatomical scan A (if align or lr), and the protocol mask Pmsk,
%  the registration Affine, the alignment settings of the preprocessing
%  level (see levelParameters), and the coverage options, i.e. the cached
%  result is only used if none of them changed.
%  The version is increased if the alignment or coverage is changed.
  b = regexprep(Pnii,'\.nii(\.gz)?$','');
  [~,~,Pmerged] = cat_io_dcm2bids_helper('conversionInfo',Pnii);
  P = {Pnii, [b '.json'], [b '.bval'], [b '_denoisedavg.nii.gz'], [b '_denoisedavg.nii'], ...
    [spm_file(b,'prefix','anon_') '_denoisedavg.nii.gz'], Pmsk, Pmerged};
  if align || lr, P = [P {A.Pm, A.Pc0}]; end
  F = cell(size(P));
  for fi = 1:numel(P)
    if ~isempty(P{fi}) && exist(P{fi},'file')
      d = dir(P{fi}); F{fi} = {P{fi}, d(1).datenum, d(1).bytes};
    end
  end
  a   = []; if align, p = levelParameters(opts.pplevel); a = p.align; end % (settings of the preprocessing level)
  key = struct('version',1,'datatype',datatype,'align',align,'settings',a,'files',{F},'Affine',Affine, ...
    'coverage',opts.coverage);
  if lr, key.leftright = 1; end % (version of the left-right test)
end
% =========================================================================
function key = keyNames(key)
%keyNames. Key of the alignment cache (see alignmentKey) with the file names
%  instead of the full paths, i.e. the cache stays valid if the database is
%  moved or renamed (the files are still identified by name, date, and size).
  if ~isstruct(key) || ~isfield(key,'files'), return; end
  for fi = 1:numel(key.files)
    if iscell(key.files{fi}) && ~isempty(key.files{fi}), key.files{fi}{1} = spm_file(key.files{fi}{1},'filename'); end
  end
end
% =========================================================================
function R = coregSessionAffine(Pdbnii,Pdbses,Pt1w,datatype,suffix,label,opts)
%coregSessionAffine. Registration of a session without anatomical scan by
%  the coregistration of its DTI or rs-fMRI to the T1w of another session
%  (see method.T1w_other_session of cat_io_dcm2bids_pp_dwi/_rsfmri), i.e.,
%  the registration of the session of the T1w (database session directory
%  Pdbses and the T1w Pt1w with its datatype and suffix, see
%  getSessionAffine) times the coregistration (world space of the scan to
%  the world space of the T1w) of the first processed scan of the session
%  (Pdbnii), as the scans of a session share the scanner space.
%  R (Affine, method, src, ll, see writeSessionAffines) is empty without
%  coregistration. The method names the session of the T1w (label).
  R = [];
  A = getSessionAffine(Pdbses,{Pt1w},{datatype},{suffix},opts);
  if isempty(A), return; end
  for k = 1:numel(Pdbnii)
    if isempty(Pdbnii{k}), continue; end
    [pth,nam] = fileparts(regexprep(Pdbnii{k},'\.gz$',''));
    for pp = {'dwi','rsfmri'}
      Pj = fullfile(pth,['catDCM2BIDS' pp{1} '_' nam '.json']);
      if ~exist(Pj,'file') || ~hasT1w(Pj), continue; end
      try
        J = cat_io_json(Pj);
        if isnumeric(J.coreg) && isequal(size(J.coreg),[4 4])
          R = struct('Affine',A * double(J.coreg),'method',strtrim(['coreg ' label]),'src',Pdbnii{k},'ll',nan);
          return
        end
      end
    end
  end
end
% =========================================================================
function R = checkPEreversal(Pdbnii,Vjson,datatype,BIDSpathd,BIDSfile,opts)
%checkPEreversal. Phase-encoding reversal measure (PRM) of the scans of a
%  session with an opposite phase-encoding direction (e.g. AP/PA spin-echo
%  field maps, the PA refscan of the DWI, or PA runs of the rs-fMRI): the
%  correlation of the first volume of a scan with the first volume of its
%  partner, i.e., the closest scan (series number) of the same datatype,
%  image size, and echo time with the opposite phase-encoding direction
%  (in the sidecar or by the name, e.g. AP and PA, as a scan that was not
%  reversed has the same direction in the sidecar).
%  The reversed distortions result in low correlations (0.4-0.7 in the DZPG
%  pilots), whereas scans that were not reversed by the protocol (e.g. by
%  the combination of a 180 degree in-plane rotation and the inverted
%  phase-encoding polarity) are almost identical (r > 0.9). The PRM and its
%  rating PRR (marks 1-6 by opts.reversal.PRM) are added to the QC JSON of
%  the scan in the derivatives (catDCM2BIDSqc_<BIDSfile>.json), and pairs
%  with a PRR above 3 are printed. Single-band references (SBRef) are only
%  compared with each other.
%  R is a structure array with the scan and partner index, PRM, and PRR.

  R    = struct('id',{},'partner',{},'PRM',{},'PRR',{});
  mark = @(x,s) max(0.5,min(10.5,(x - s(1)) / (s(2) - s(1)) * 5 + 1)); % as qualityRating in cat_io_dcm2bids_qc
  n    = numel(Pdbnii);
  pe   = repmat({''},1,n); te = nan(1,n); snr = nan(1,n); dims = cell(1,n); ok = false(1,n); sb = ok;
  nd   = repmat({''},1,n); % direction by name (AP, PA, LR, RL)
  for i = 1:n
    V = Vjson{i};
    if ~isstruct(V) || ~isfield(V,'PhaseEncodingDirection') || ~isfield(V,'Dimensions') || ...
       isempty(Pdbnii{i}) || ~exist(Pdbnii{i},'file') || isempty(BIDSfile{i}), continue; end
    if isfield(V,'ImageType') && any(ismember(upper(cellstr(V.ImageType)),{'P','PHASE'})), continue; end % magnitude only
    pe{i}   = V.PhaseEncodingDirection;
    dims{i} = V.Dimensions(1:min(3,end));
    if isfield(V,'EchoTime'),     te(i)  = V.EchoTime; end
    if isfield(V,'SeriesNumber'), snr(i) = V.SeriesNumber; end
    if isfield(V,'SeriesDescription'), sb(i) = ~isempty(regexpi(V.SeriesDescription,'sbref','once')); end
    if isfield(V,'ProtocolName')
      t = regexpi(V.ProtocolName,'(?:^|[_ -])(AP|PA|LR|RL)(?:$|[_ -])','tokens','once');
      if ~isempty(t), nd{i} = upper(t{1}); end
    end
    ok(i)   = ~isempty(regexp(pe{i},'^[ijk]-?$','once'));
  end
  Y  = cell(1,n); % first volumes (read once)
  ax = cellfun(@(x) x(1:min(1,end)),pe,'UniformOutput',false); % phase-encoding axis
  opp = @(a,b) ~isempty(a) && ~isempty(b) && any(strcmp([a b],{'APPA','PAAP','LRRL','RLLR'}));
  for i = find(ok)
    % partner: same datatype, image size, echo time, single-band reference
    % (or not), and phase-encoding axis with opposite direction (sidecar or name)
    p = find(ok & sb == sb(i) & strcmp(datatype,datatype{i}) & cellfun(@(d) isequal(d,dims{i}),dims) & ...
      abs(te - te(i)) <= 0.01*te(i) & strcmp(ax,ax{i}) & ...
      (cellfun(@numel,pe) ~= numel(pe{i}) | cellfun(@(x) opp(x,nd{i}),nd)));
    if isempty(p), continue; end
    [~,pk] = min(abs(snr(p) - snr(i))); p = p(pk);
    try
      for j = [i p]
        if isempty(Y{j}), Y{j} = cat_io_dcm2bids_helper('niiVolume',Pdbnii{j},1); end
      end
      % correlation within the brain and other high intensity voxels (upper 30%)
      yi = sort(Y{i}(:)); yp = sort(Y{p}(:));
      m  = Y{i} > yi(round(0.7*numel(yi))) | Y{p} > yp(round(0.7*numel(yp)));
      c  = corrcoef(Y{i}(m),Y{p}(m));
    catch e
      cat_io_cprintf('err','  phase-encoding reversal test failed for "%s": %s\n',Pdbnii{i},e.message);
      continue
    end
    R(end+1) = struct('id',i,'partner',p,'PRM',c(1,2),'PRR',mark(c(1,2),opts.reversal.PRM)); %#ok<AGROW>
    Pqcj = fullfile(BIDSpathd{i},['catDCM2BIDSqc_' spm_file(BIDSfile{i},'basename') '.json']);
    if exist(Pqcj,'file'), J = cat_io_json(Pqcj); else, J = struct(); end
    J.qualitymeasures.PRM = R(end).PRM; J.qualityrating.PRR = R(end).PRR;
    if ~exist(BIDSpathd{i},'dir'), mkdir(BIDSpathd{i}); end
    cat_io_json(Pqcj,J);
    if R(end).PRR > 3 && ~any([R(1:end-1).id] == p & [R(1:end-1).partner] == i) % each pair once
      nam = @(k) regexprep(spm_file(BIDSfile{k},'basename'),'^sub-[^_]+_(ses-[^_]+_)?','');
      cat_io_cprintf('err','%60s : %s (%s) and %s (%s) are similar (r=%0.2f, PRR %0.1f)\n', ...
        'phase-encoding not reversed?',nam(i),pe{i},nam(p),pe{p},R(end).PRM,R(end).PRR);
    end
  end
end
% =========================================================================
function [Affine,method,src,ll] = getSessionAffine(Pdbses,Pnii,datatype,suffix,opts)
%getSessionAffine. Affine of the session: (1) seg8.mat of the segmentation
%  of the session (see anatScan), (2) cached or new spm_maff8 registration
%  of this anatomical scan (otherwise of the first one), (3) the affine
%  registration of the mean EPI of the session without anatomical scan to
%  the EPI template of SPM (see epiAffine), or (4) empty.
  Affine = []; method = ''; src = ''; ll = nan;

  % (1) segmentation
  A = sessionAnat(Pnii,datatype,suffix);
  if ~isempty(A)
    try
      seg8 = load(A.Pseg8,'Affine','ll');
      Affine = seg8.Affine; ll = seg8.ll; method = 'seg8'; src = A.Pseg8(numel(Pdbses)+2:end);
      return
    end
  end

  % (2) spm_maff8 (cached in the database session directory)
  Pcache = fullfile(Pdbses,'catDCM2BIDSmaff8.mat');
  if exist(Pcache,'file') && ~opts.rerun
    load(Pcache,'Affine','method','src','ll');
    return
  end
  i = anatScan(Pnii,datatype,suffix);
  if isempty(i), i = find(strcmp(datatype(:),'anat') & ~cellfun('isempty',Pnii(:)),1); end
  if isempty(i), [Affine,method,src,ll] = epiAffine(Pdbses,Pnii,datatype,opts); return; end
  P = Pnii{i};
  try
    Pu = cat_io_dcm2bids_helper('prepNii',P,opts,0);
    V  = spm_vol(char(Pu)); V = V(1);
    [Affine,ll] = runMaff8(V);
    method = 'maff8'; src = P(numel(Pdbses)+2:end);
    save(Pcache,'Affine','method','src','ll');
    cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
  catch e
    cat_io_cprintf('err','  spm_maff8 failed for "%s": %s\n',P,e.message);
    Affine = [];
  end
end
% =========================================================================
function [Affine,method,src,ll] = epiAffine(Pdbses,Pnii,datatype,opts)
%epiAffine. Affine registration of a session without anatomical scan by
%  the mean EPI of a BOLD scan (denoised average of the QC, see
%  cat_io_dcm2bids_qc), otherwise by the first volume (b0) of a DWI scan,
%  to the EPI template of SPM (see runAffEPI; cached in the database
%  session directory), e.g. for the renderings and the coverage ratings.
%  Empty without EPI.
  Affine = []; method = ''; src = ''; ll = nan;
  Pcache = fullfile(Pdbses,'catDCM2BIDSaffepi.mat');
  if exist(Pcache,'file') && ~opts.rerun, load(Pcache,'Affine','method','src','ll'); return; end
  Pt = fullfile(spm('dir'),'toolbox','OldNorm','EPI.nii');
  if ~exist(Pt,'file'), return; end
  for dt = {'func','dwi'}
    for i = find(strcmp(datatype(:),dt{1}) & ~cellfun('isempty',Pnii(:)))'
      P = '';
      if strcmp(dt{1},'func')
        b = regexprep(Pnii{i},'\.nii(\.gz)?$','');
        for c = {[b '_denoisedavg.nii.gz'],[b '_denoisedavg.nii'],[spm_file(b,'prefix','anon_') '_denoisedavg.nii.gz']}
          if exist(c{1},'file'), P = c{1}; break; end
        end
      elseif exist(Pnii{i},'file')
        P = Pnii{i};
      end
      if isempty(P), continue; end
      try
        Pu = cat_io_dcm2bids_helper('prepNii',P,opts,0); V = spm_vol(char(Pu));
        Affine = runAffEPI(spm_vol(Pt),V(1)); method = 'EPI'; src = P(numel(Pdbses)+2:end);
        save(Pcache,'Affine','method','src','ll');
        cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
        return
      catch e
        cat_io_cprintf('err','  EPI registration failed for "%s": %s\n',spm_file(P,'filename'),e.message);
        Affine = [];
      end
    end
  end
end
% =========================================================================
function Affine = runAffEPI(VG,VF)
%runAffEPI. Affine registration (12 parameters with the zoom and shear
%  prior of MNI templates, spm_affreg as the former spatial normalization
%  of SPM) of the EPI image VF (smoothed by 8 mm) to the EPI template VG,
%  initialized by the centers of the heads (intensity above 20% of the
%  99th percentile, e.g. for an origin at the scanner isocenter), as
%  transformation from world (scanner) to MNI coordinates.
  cen = @(V) centerOf(V);
  M0  = eye(4); M0(1:3,4) = cen(VG) - cen(VF);
  VF1 = spm_smoothto8bit(VF,8); VG1 = spm_smoothto8bit(VG,0);
  fl  = struct('sep',8,'regtype','mni','WG',[],'WF',[],'globnorm',1,'debug',0);
  evalc('Affine = spm_affreg(VG1,VF1,fl,M0);');
end
% =========================================================================
function c = centerOf(V)
%centerOf. World coordinates of the center of the head of the image V
%  (voxels above 20% of the 99th percentile).
  Y = spm_read_vols(V); y = sort(Y(isfinite(Y(:)) & Y(:) > 0));
  if isempty(y), c = V.mat(1:3,:) * [V.dim(:)/2; 1]; return; end
  [i,j,k] = ind2sub(size(Y),find(Y > 0.2 * y(max(1,round(0.99*numel(y))))));
  c = V.mat(1:3,:) * [mean(i); mean(j); mean(k); 1];
end
% =========================================================================
function [Affine,ll] = runMaff8(V)
%runMaff8. Affine registration to the TPM similar to SPM's segmentation
%  (spm_preproc_run/run_affine): a coarse registration from the image
%  origin and from the image center, and a refinement of the better one.
  persistent tpm
  if isempty(tpm)
    if exist(fullfile(spm('dir'),'tpm','mni0R1p5_TPM7blr.nii'),'file')
      Ptpm = fullfile(spm('dir'),'tpm','mni0R1p5_TPM7blr.nii');
    else
      Ptpm = fullfile(spm('dir'),'tpm','TPM.nii');
    end
    tpm = spm_load_priors8(Ptpm);
  end
  samp = 6; fwhm = 0; affreg = 'mni';

  % coarse registration with the origin at the center of the field of view
  V1 = V; M = V1.mat; c = (V1.dim+1)/2; V1.mat(1:3,4) = -M(1:3,1:3)*c(:);
  [Affine1,ll1] = spm_maff8(V1,8,(fwhm+1)*16,tpm,[],affreg);
  Affine1       = Affine1*(V1.mat/M);
  % coarse registration with the origin from the header
  [Affine2,ll2] = spm_maff8(V,8,(fwhm+1)*16,tpm,[],affreg);
  if ll1 > ll2, Affine = Affine1; else, Affine = Affine2; end

  % refinement
  Affine      = spm_maff8(V,samp,(fwhm+1)*16,tpm,Affine,affreg);
  [Affine,ll] = spm_maff8(V,samp, fwhm,      tpm,Affine,affreg);
end
% =========================================================================
function i = anatScan(Pdbnii,datatype,suffix)
%anatScan. Index of the anatomical scan of a session that is segmented
%  (one segmentation per session, e.g. also for the registration of the
%  session and the DWI and rs-fMRI preprocessing): the first available
%  type of T1w, UNIT1 (T1w-like image of MP2RAGE), T2w, FLAIR, PDw, and the
%  inversion images of MP2RAGE (not ideal for the segmentation, but better
%  than none), and of several scans of this type the scan with the best
%  quality rating (lowest SQR of its QC, otherwise the first scan, e.g. a
%  rescan after motion, or the second inversion of MP2RAGE). Only magnitude
%  images are used, not phase, real, or imaginary images (ImageType of the
%  sidecar), whose QC has no noise and inhomogeneity rating, i.e. a good SQR
%  (e.g. a field-map phase image of data without protocol name). Empty
%  without such scans.
  i = [];
  for t = anatTypes
    c = anatCandidates(Pdbnii,datatype,suffix,t{1});
    if isempty(c), continue; end
    q = inf(numel(c),1);
    for k = 1:numel(c) % QC of the (anonymized) image (see cat_io_dcm2bids_qc)
      [pth,nam] = fileparts(regexprep(Pdbnii{c(k)},'\.gz$',''));
      for pre = {'catDCM2BIDSqc_anon_','catDCM2BIDSqc_'}
        Pq = fullfile(pth,[pre{1} nam '.json']);
        if ~exist(Pq,'file'), continue; end
        try
          s = cat_io_json(Pq); s = s.qualityrating.SQR;
          if isnumeric(s) && isscalar(s) && isfinite(s), q(k) = s; end
        end
        break
      end
    end
    [~,j] = min(q); i = c(j); return
  end
end
% =========================================================================
function i = anatScans(Pdbnii,datatype,suffix)
%anatScans. Indices of all anatomical scans of a session that can be
%  segmented (the magnitude images of the types of anatScan, e.g. rescans
%  and test-retest scans for opts.preprocessing = 2), the scan of anatScan
%  first (the reference of the session).
  i = anatScan(Pdbnii,datatype,suffix); 
  for t = anatTypes
    c = anatCandidates(Pdbnii,datatype,suffix,t{1});
    i = [i reshape(setdiff(c,i,'stable'),1,[])]; %#ok<AGROW>
  end
end
% =========================================================================
function t = anatTypes
%anatTypes. Suffixes of the anatomical scans that are segmented (in the
%  order of their priority, see anatScan).
  t = {'T1w','UNIT1','T2w','FLAIR','PDw','MP2RAGE'};
end
% =========================================================================
function c = anatCandidates(Pdbnii,datatype,suffix,t)
%anatCandidates. Indices (row) of the anatomical magnitude images of the
%  suffix t (see anatScan and isMagnitude).
  c = find(strcmp(datatype(:),'anat') & strcmpi(suffix(:),t) & ~cellfun('isempty',Pdbnii(:)))';
  c = c(cellfun(@(P) isMagnitude(P),Pdbnii(c)));
end
% =========================================================================
function mag = isMagnitude(Pnii)
%isMagnitude. False for phase, real, and imaginary images (ImageType of the
%  sidecar of the image Pnii, true without sidecar).
  mag = true; 
  Pjson = [regexprep(Pnii,'\.nii(\.gz)?$','') '.json']; 
  if ~exist(Pjson,'file'), return; end
  try %#ok<TRYNC>
    V = cat_io_json(Pjson); 
    if isfield(V,'ImageType')
      mag = ~any(ismember(upper(cellstr(V.ImageType)),{'P','PHASE','REAL','IMAGINARY'})); 
    end
  end
end
% =========================================================================
function A = sessionAnat(Pdbnii,datatype,suffix,i)
%sessionAnat. Segmentation of the anatomical scan of a session (see
%  anatScan and segmentanat): bias-corrected image Pm (for the
%  coregistration), label map Pc0 (CSF 1, GM 2, WM 3), deformation
%  field Py to MNI space, the segmentation parameters Pseg8 (e.g. the
%  affine registration), and the index i of the scan (optional input, 
%  e.g. a further scan of anatScans, otherwise the scan of anatScan). A is
%  empty without segmentation.
  A = struct([]);
  if ~exist('i','var') || isempty(i), i = anatScan(Pdbnii,datatype,suffix); end
  if isempty(i), return; end
  [pth,nam] = fileparts(regexprep(Pdbnii{i},'\.gz$',''));
  Pseg8 = cat_vol_findfiles(pth,'*_seg8.mat');
  for si = 1:numel(Pseg8) % (with the prefixes of the anonymization and denoising)
    [~,s] = fileparts(Pseg8{si}); s = regexprep(s,'_seg8$','');
    if ~strcmp(regexprep(s,'^(sanlm_)?(anon_)?',''),nam), continue; end
    F = struct('Pm',niiFile(pth,['m' s]),'Pc0',niiFile(pth,['c0' s]),'Py',niiFile(pth,['y_' s]),'Pseg8',Pseg8{si},'i',i);
    if ~any(cellfun('isempty',struct2cell(F))), A = F; return; end
  end
end
% =========================================================================
function P = niiFile(pth,nam)
%niiFile. NIfTI nam (.nii.gz or .nii) in the directory pth ('' if missing).
  P = '';
  for ext = {'.nii.gz','.nii'}
    if exist(fullfile(pth,[nam ext{1}]),'file'), P = fullfile(pth,[nam ext{1}]); return; end
  end
end
% =========================================================================
function L = sampleAnat(V,M,A,Patlas,opts,D)
%sampleAnat. Anatomical labels in the grid V (dim and mat, e.g. of the
%  undistorted mean of an EPI) by the transformation M from the world space
%  of V to the world space of the anatomical scan A (see sessionAnat and
%  coregImages), or by the non-linear coregistration D (if given, see
%  nonlinCoreg): the tissue label c0 (CSF 1, GM 2, WM 3, linear
%  interpolation) and the labels of the atlases Patlas (cell of atlases in
%  MNI space, e.g. of CAT, nearest neighbor) by the inverse deformation of
%  the segmentation (see inverseDeformation), i.e., without normalization
%  of the images. The atlas labels are only given in the brain (c0 > 0.5).
  if exist('D','var') && ~isempty(D)
    W = [double(reshape(D.Yi,[],3))'; ones(1,prod(V.dim))];
  else
    [x,y,z] = ndgrid(1:V.dim(1),1:V.dim(2),1:V.dim(3));
    W = M * V.mat * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))]; clear x y z
  end
  P   = cat_io_dcm2bids_helper('prepNii',{A.Pc0; A.Py},opts,0);
  mni = ones(4,size(W,2));
  try
    Vc   = spm_vol(P{1}); X = Vc.mat \ W;
    L.c0 = reshape(spm_sample_vol(Vc,X(1,:),X(2,:),X(3,:),1),V.dim);
    iy   = inverseDeformation(P{2},Vc);
    for d = 1:3, mni(d,:) = spm_sample_vol(double(iy(:,:,:,d)),X(1,:),X(2,:),X(3,:),1); end
  catch e
    cat_io_dcm2bids_helper('prepNiigz',P,opts); rethrow(e);
  end
  cat_io_dcm2bids_helper('prepNiigz',P,opts);
  L.atlas = cell(size(Patlas));
  for ai = 1:numel(Patlas)
    Va = spm_vol(Patlas{ai}); X = Va.mat \ mni;
    L.atlas{ai} = reshape(round(spm_sample_vol(Va,X(1,:),X(2,:),X(3,:),0)),V.dim);
    L.atlas{ai}(L.c0 < 0.5) = 0;
  end
end
% =========================================================================
function M = coregImages(Ysrc,Vsrc,Yref,Vref,a)
%coregImages. Rigid coregistration (spm_coreg, normalized mutual
%  information) of the image Ysrc (array with the mat of Vsrc) to the
%  reference image Yref (array with the mat of Vref) with the
%  transformation M from the world space of the source to the world space
%  of the reference. The optional settings a (see align in levelParameters)
%  give the sampling distances sep and tolerances tol of spm_coreg and the
%  voxel size vx of the reference (block average, 0 = native), otherwise
%  the SPM defaults are used.
  flags = struct('cost_fun','nmi','graphics',0);
  if exist('a','var') && ~isempty(a)
    flags.sep = a.sep; flags.tol = a.tol; %#ok<STRNU> (evalc)
    if a.vx > 0, [Yref,Vref] = blockAverage(Yref,Vref,a.vx); end
  end
  T = tempname; mkdir(T);
  spm_write_vol(struct('fname',fullfile(T,'src.nii'),'dim',size(Ysrc),'mat',Vsrc.mat,'dt',[16 0],'pinfo',[1 0 0]'),Ysrc);
  spm_write_vol(struct('fname',fullfile(T,'ref.nii'),'dim',size(Yref),'mat',Vref.mat,'dt',[16 0],'pinfo',[1 0 0]'),Yref);
  try
    evalc('x = spm_coreg(spm_vol(fullfile(T,''ref.nii'')),spm_vol(fullfile(T,''src.nii'')),flags);');
  catch e
    rmdir(T,'s'); rethrow(e);
  end
  rmdir(T,'s');
  M = inv(spm_matrix(x));
end
% =========================================================================
function [Y,V] = blockAverage(Y,V,vx)
%blockAverage. Average of blocks of about vx mm of the image Y (grid V) with
%  the grid V (dim and mat) of the blocks (e.g. a 3 mm reference image for
%  the coregistration, see coregImages).
  k = max(1,round(vx ./ sqrt(sum(V.mat(1:3,1:3).^2))));
  d = floor(size(Y) ./ k) .* k; Y = Y(1:d(1),1:d(2),1:d(3));
  Y = reshape(Y,k(1),d(1)/k(1),k(2),d(2)/k(2),k(3),d(3)/k(3));
  Y = reshape(mean(mean(mean(Y,1),3),5),d ./ k);
  % (block voxel i is centered at k*i - (k-1)/2 of the original grid)
  V = struct('dim',d ./ k,'mat',V.mat * [diag(k) -(k' - 1)/2; 0 0 0 1]);
end
% =========================================================================
function [M,Q,D] = coregAnat(Ysrc,Vsrc,A,opts)
%coregAnat. Rigid and non-linear coregistration of the mean image Ysrc (grid Vsrc, e.g.
%  the undistorted b0 of DWI or mean EPI of fMRI) to the bias-corrected T1w
%  of the session A (see sessionAnat), that is masked by its segmentation
%  (without skull, i.e. also for the different contrast and the intensity
%  bias of EPI), initialized by the centers of the brain masks (EPI
%  threshold and T1w segmentation, i.e. also for large offsets, e.g. a
%  repositioning of the subject or table between the scans). The result is
%  tested by the Dice coefficient of the brain masks, where the scanner
%  alignment (identity) is only used if it fits clearly better (Dice higher
%  by more than 0.02, i.e. about 1 mm, e.g. a failed registration, as the
%  choice of nearly equal alignments would change the results of the
%  levels, see levelParameters), with a warning for a Dice below 0.8 (also for strong
%  distortions without correction, e.g. 0.78 for a DWI of the public
%  dfspspirit data without reversed phase encoding). M maps the world
%  space of the source to the world space of the T1w, Q is the description
%  (Dice of M and of the scanner alignment, translation in mm, rotation in
%  degree, method, and the Dice and displacement of the non-linear
%  coregistration). The non-linear coregistration D (see nonlinCoreg, e.g.
%  for remaining distortions of the EPI) is only used if it improves the
%  Dice by more than 0.01 with a plausible displacement (95th percentile up
%  to 10 mm, otherwise empty), as it can also explain the intensity bias of EPI by
%  displacements (e.g. of the 64-channel head coil of the DZPG pilots with
%  distortion correction, whereas it improved the alignment of a DWI
%  without distortion correction of the public dfspspirit data).
  P = cat_io_dcm2bids_helper('prepNii',{A.Pm; A.Pc0},opts,0);
  try
    Vm = spm_vol(P{1}); Ym = spm_read_vols(Vm); Vc = spm_vol(P{2}); Yc = spm_read_vols(Vc);
  catch e
    cat_io_dcm2bids_helper('prepNiigz',P,opts); rethrow(e);
  end
  cat_io_dcm2bids_helper('prepNiigz',P,opts);
  Ysrc(~isfinite(Ysrc)) = 0;
  ms  = Ysrc > 0.25 * cat_stat_prctile(Ysrc(:),99); mt = Yc > 0.5;   % brain masks of the EPI and T1w
  M0  = eye(4); M0(1:3,4) = maskCenter(mt,Vm) - maskCenter(ms,Vsrc); % centers of the brain masks
  Vs0 = Vsrc; Vs0.mat = M0 * Vsrc.mat;
  M1  = coregImages(Ysrc,Vs0,Ym .* mt,Vm) * M0;
  % Dice of the brain masks (every second voxel)
  [x,y,z] = ndgrid(1:2:Vsrc.dim(1),1:2:Vsrc.dim(2),1:2:Vsrc.dim(3));
  XYZ = [x(:)'; y(:)'; z(:)'; ones(1,numel(x))]; mss = ms(1:2:end,1:2:end,1:2:end); mss = mss(:);
  dice = @(T) diceSampled(mss,double(Yc),Vc.mat,(T * Vsrc.mat) * XYZ);
  d1 = dice(M1); d0 = dice(eye(4)); q = spm_imatrix(M1);
  Q  = struct('Dice',round(d1,3),'Dice_scanner',round(d0,3),'translation',round(q(1:3),1), ...
    'rotation',round(q(4:6) * 180/pi,1),'method','spm_coreg (nmi) to the brain-masked T1w, initialized by the brain centers');
  M  = M1;
  if d0 > d1 + 0.02
    M = eye(4); Q.method = 'scanner space (Dice higher by more than 0.02 than the coregistration)';
  end
  % non-linear coregistration (with the Dice of every second voxel and the
  % displacement relative to the rigid coregistration in the brain)
  D = []; dn = nan;
  try
    D  = nonlinCoreg(Ysrc,Vsrc,M,Yc,Vc);
    Yi = D.Yi(1:2:end,1:2:end,1:2:end,:); dn = diceSampled(mss,double(Yc),Vc.mat,[double(reshape(Yi,[],3))'; ones(1,numel(mss))]);
    [x,y,z] = ndgrid(1:Vsrc.dim(1),1:Vsrc.dim(2),1:Vsrc.dim(3)); W = M * Vsrc.mat * [x(ms)'; y(ms)'; z(ms)'; ones(1,nnz(ms))];
    Yi = reshape(D.Yi,[],3); ds = sqrt(sum((double(Yi(ms(:),:))' - W(1:3,:)).^2,1)); clear x y z W Yi
    Q.Dice_nonlinear = round(dn,3); Q.displacement = round([median(ds) cat_stat_prctile(ds,95) max(ds)],1); % (mm: median, 95%, maximum)
    if dn <= max(d0,d1) + 0.01 || Q.displacement(2) > 10
      D = []; Q.method = [Q.method '; non-linear coregistration not used (Dice not higher by more than 0.01 or displacement above 10 mm)'];
    else
      Q.method = [Q.method '; non-linear coregistration (unified segmentation with a subject TPM of the T1w, see nonlinCoreg)'];
    end
  catch e
    D = []; cat_io_cprintf('warn','  Non-linear coregistration to the T1w failed: %s\n',e.message);
  end
  if max([d0 d1 dn]) < 0.8 % (e.g. also for strong distortions without correction)
    cat_io_cprintf('warn',['  Coregistration to the T1w with low overlap of the brain masks (Dice %0.2f, scanner space %0.2f), ' ...
      'e.g. by uncorrected distortions, signal dropouts, or a failed registration (see the rendering).\n'],max(d1,dn),d0);
  end
end
% =========================================================================
function [M,Q,T1] = scannerAlignment(Pnii,datatype,A,T1,opts)
%scannerAlignment. Alignment of a scan (e.g. EPI) with the anatomical scan
%  A of its session (see sessionAnat) in the scanner space, as the scans
%  of a session share the scanner space unless the subject (or table) was
%  repositioned between the scans (e.g. a z offset of 35-60 mm of the EPI
%  in two NKI-TRT sessions): the Dice coefficient of the brain masks in
%  the grid of the scan (see scanImage; intensity above 25% of the 99th
%  percentile, and c0 > 0.5 of the anatomical scan in the field of view of
%  the scan, i.e. not reduced by a partial coverage). Scans with a Dice
%  below 0.88 are coregistered (see coregImages, initialized by the brain
%  centers as coregAnat) and the coregistration M (world of the scan to
%  the world of the anatomical scan) is used if it improves the Dice by
%  more than 0.02 (about 1 mm, as coregAnat; otherwise identity, e.g. for
%  strong distortions). Scans with a field of view below align.minfov (see
%  levelParameters) in one direction or with another slice distance than
%  in their sidecar (see sliceDistance) or with dcm2niix warnings of their
%  geometry (without merged echoes, see conversionInfo in
%  cat_io_dcm2bids_helper) keep the scanner space. In NKI-TRT, the EPI of most first sessions had
%  offsets of 10-60 mm to the T1w (Dice 0.42-0.85, all scans of a session
%  with a similar offset) and a Dice of 0.86-0.93 after the coregistration,
%  where offsets of 10-15 mm still gave 2-5% "missing" coverage. Q
%  describes the alignment (Dice in the scanner space and of the
%  coregistration, translation in mm, rotation in degree, method, and the
%  coregistration coreg if used, e.g. for the coverage rating and the
%  renderings). T1 caches the images of the anatomical scan.
  M = eye(4);
  [Y,V] = scanImage(Pnii,datatype,opts);
  T1 = anatImages(A,T1,opts);
  Y(~isfinite(Y)) = 0; ms = Y > 0.25 * cat_stat_prctile(Y(:),99);
  [x,y,z] = ndgrid(1:2:V.dim(1),1:2:V.dim(2),1:2:V.dim(3));
  XYZ  = [x(:)'; y(:)'; z(:)'; ones(1,numel(x))]; mss = ms(1:2:end,1:2:end,1:2:end); mss = mss(:);
  dice = @(T) diceSampled(mss,double(T1.Yc),T1.Vc.mat,(T * V.mat) * XYZ);
  d0   = dice(eye(4)); Q = struct('Dice_scanner',round(d0,3),'method','scanner space');
  [~,geom,Pmerged] = cat_io_dcm2bids_helper('conversionInfo',Pnii);
  if ~isempty(Pmerged), Q.image = spm_file(Pmerged,'filename'); end % (merged echoes, see scanImage)
  if d0 >= 0.88 || ~any(ms(:)), return; end
  % no coregistration of scans with a wrong geometry (dcm2niix warnings of
  % missing slices or varying slice distances, without merged echoes),
  if geom && isempty(Pmerged)
    Q.method = 'scanner space (no coregistration for dcm2niix warnings of missing slices or varying slice distances)';
    return
  end
  % no coregistration of scans with a small field of view (e.g. field maps
  % with 60 mm in z), whose coregistration is unstable (see align in
  % levelParameters), i.e. they keep the scanner space
  % and scans whose slice distance differs from the sidecar (by more than
  % 10%, e.g. incomplete field maps of NKI-RS with 6-10 mm instead of 2-3.3
  % mm, i.e. a wrong geometry of the converted image)
  p   = levelParameters(opts.pplevel);
  vx  = sqrt(sum(V.mat(1:3,1:3).^2)); fov = V.dim .* vx;
  if min(fov) < p.align.minfov
    Q.method = sprintf('scanner space (no coregistration for a field of view below %d mm: %s mm)', ...
      p.align.minfov,mat2str(round(fov)));
    return
  end
  sd = sliceDistance(Pnii);
  if ~isempty(sd) && abs(vx(3) - sd) > 0.1 * sd
    Q.method = sprintf(['scanner space (no coregistration for a slice distance of %0.1f mm in the image ' ...
      'but %0.1f mm in the sidecar, e.g. by missing slices)'],vx(3),sd);
    return
  end
  mt  = T1.Yc > 0.5;
  M0  = eye(4); M0(1:3,4) = maskCenter(mt,T1.Vc) - maskCenter(ms,V); % centers of the brain masks
  Vs0 = V; Vs0.mat = M0 * V.mat;
  M1  = coregImages(Y,Vs0,T1.Ym .* mt,T1.Vm,p.align) * M0;
  d1  = dice(M1); q = spm_imatrix(M1);
  Q.Dice = round(d1,3); Q.translation = round(q(1:3),1); Q.rotation = round(q(4:6) * 180/pi,1);
  if d1 > d0 + 0.02
    M = M1; Q.method = 'spm_coreg (nmi) to the brain-masked T1w, initialized by the brain centers (repositioning between the scans?)';
    Q.coreg = M1;
  else
    Q.method = 'scanner space (the coregistration improves the Dice by less than 0.02)';
  end
end
% =========================================================================
function T1 = anatImages(A,T1,opts)
%anatImages. Bias-corrected image (Vm, Ym) and label map (Vc, Yc) of the
%  anatomical scan A of a session (see sessionAnat), loaded once per
%  session (T1 is the cache, e.g. of scannerAlignment and flipTest).
  if ~isempty(T1), return; end
  P = cat_io_dcm2bids_helper('prepNii',{A.Pm; A.Pc0},opts,0);
  try
    Vm = spm_vol(P{1}); Vc = spm_vol(P{2});
    T1 = struct('Vm',Vm,'Ym',spm_read_vols(Vm),'Vc',Vc,'Yc',spm_read_vols(Vc));
  catch e
    cat_io_dcm2bids_helper('prepNiigz',P,opts); rethrow(e);
  end
  cat_io_dcm2bids_helper('prepNiigz',P,opts);
end
% =========================================================================
function lr = flipScans(Pnii,BIDSfile,datatype,A)
%flipScans. Scans of a session for the left-right test relative to its
%  anatomical scan A (see flipTest): all scans of the datatypes anat, dwi,
%  func, and perf besides A (also further scans of the same type, e.g. a
%  second T1w or a repeated BOLD), without phase images and field maps, and
%  without scans with a field of view below align.minfov in one direction
%  (see levelParameters) or with dcm2niix warnings of their geometry (as
%  scannerAlignment).
  lr = false(size(Pnii));
  if isempty(A), return; end
  p = levelParameters(1);
  for i = 1:numel(Pnii)
    if i == A.i || isempty(Pnii{i}) || isempty(BIDSfile{i}) || ~exist(Pnii{i},'file') || ...
        ~ismember(datatype{i},{'anat','dwi','func','perf'}) || ...
        ~isempty(regexp(spm_file(BIDSfile{i},'basename'),'(_part-phase_|_phase(diff|1|2)?|_fieldmap)(\.nii)?$|_part-phase_','once'))
      continue
    end
    try
      [~,dim,mat] = cat_io_dcm2bids_helper('niiHeaderInfo',Pnii{i});
      [~,geom,Pmerged] = cat_io_dcm2bids_helper('conversionInfo',Pnii{i});
      if min(dim(1:3) .* sqrt(sum(mat(1:3,1:3).^2))) < p.align.minfov || (geom && isempty(Pmerged)), continue; end
    catch
      continue
    end
    lr(i) = true;
  end
end
% =========================================================================
function Q = flipTest(Y,V,T1)
%flipTest. Left-right test of the anatomical scan of a session (T1, see
%  anatImages) by another scan of the session (image Y with the grid V,
%  see scanImage), as the scans of a session share the patient coordinates
%  of the scanner. A left-right mirror in world space (e.g. by a faulty
%  export of the data provider) keeps a high overlap of the almost
%  symmetric brain, i.e. it is not found by the alignment test or the
%  coregistration, but swaps all lateralized measures (hemispheres, atlas
%  labels of the DWI and rs-fMRI). The brain-masked bias-corrected
%  anatomical scan (2 mm block average) and its mirror (world x -> -x
%  around the brain center) are rigidly coregistered to the scan (spm_coreg,
%  normalized mutual information, sampling distance 8 mm, see coregImages,
%  initialized by the brain centers as scannerAlignment) and compared by
%  the normalized mutual information of their fit (see nmiFit), i.e.
%  d = 100 * (NMI - NMI_mirrored) / NMI is negative if the scan fits the
%  mirror better (see flipVerdict).
%  NKI-RS test (2026-11-04, MPRAGE of the NKI DEFACED_DICOM mirrored in most
%  subjects, i.e. the NKI NIfTI release as reference): d of the first BOLD,
%  DWI (b0), and PD of a session of -0.4 to -1.7, -0.6 to -6.5, and -0.6 to
%  -5.6 for mirrored and +0.3 to +1.3, +1.7 to +5.1, and +2.3 to +5.3 for
%  correct T1w (+0.2 and +0.8 for the BOLD and DWI of the original DICOM of
%  the NKI-RS multiband pilot), whereas the unmasked anatomical scan gave
%  about 40% smaller differences and a sampling distance of [8 4] mm 10-20%
%  larger differences in 1.6 times the time (about 3 s per scan with load).
  [Yt,Vt] = blockAverage(T1.Ym .* (T1.Yc > 0.5),T1.Vm,2);
  Y(~isfinite(Y)) = 0; ms = Y > 0.25 * cat_stat_prctile(Y(:),99);
  ct  = maskCenter(T1.Yc > 0.5,T1.Vc);
  M0  = eye(4); M0(1:3,4) = maskCenter(ms,V) - ct;          % centers of the brain masks
  Fm  = eye(4); Fm(1,1) = -1; Fm(1,4) = 2 * ct(1);          % mirror around the brain center
  a   = struct('sep',8,'tol',[0.02 0.02 0.02 0.001 0.001 0.001],'vx',0);
  n   = zeros(1,2); F = {M0, M0 * Fm};
  for fi = 1:2
    Vs = Vt; Vs.mat = F{fi} * Vt.mat;
    n(fi) = nmiFit(Y,V,Yt,Vt,coregImages(Yt,Vs,Y,V,a) * F{fi});
  end
  Q = struct('NMI',round(n(1),4),'NMI_mirrored',round(n(2),4),'d',round(100 * (n(1) - n(2)) / n(1),2), ...
    'method','spm_coreg (nmi) of the anatomical scan and of its mirror (x -> -x) to the scan, d = 100 * (NMI - NMI_mirrored) / NMI');
end
% =========================================================================
function v = nmiFit(Yr,Vr,Ys,Vs,M)
%nmiFit. Normalized mutual information (H(a) + H(b)) / H(a,b) of the
%  reference image Yr (grid Vr, voxels above its median, every second
%  voxel in-plane) and the source image Ys (grid Vs) at the positions of
%  the transformation M from the world space of the source to the world
%  space of the reference (joint histogram of 64 bins up to the 99.5th
%  percentile of each image, see flipTest).
  [x,y,z] = ndgrid(1:2:Vr.dim(1),1:2:Vr.dim(2),1:Vr.dim(3));
  a  = Yr(sub2ind(size(Yr),x(:),y(:),z(:)));
  X  = (M * Vs.mat) \ Vr.mat * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))]; clear x y z
  b  = spm_sample_vol(double(Ys),X(1,:),X(2,:),X(3,:),1)';
  ok = a > median(a) & b > 0 & isfinite(a) & isfinite(b);
  bin = @(x) min(64,max(1,floor(64 * x / cat_stat_prctile(x,99.5)) + 1));
  H  = accumarray([bin(a(ok)) bin(b(ok))],1,[64 64]) / nnz(ok);
  h  = @(p) -sum(p(p > 0) .* log(p(p > 0)));
  v  = (h(sum(H,2)) + h(sum(H,1))) / h(H(:));
end
% =========================================================================
function F = flipVerdict(LR,names)
%flipVerdict. Left-right verdict of a session by the tests LR of its scans
%  relative to its anatomical scan (see flipTest, cell, empty for untested
%  scans, with their names): 'mirrored' if at least two scans fit the
%  mirror of the anatomical scan clearly better (d < -limit) and more scans
%  fit the mirror than the anatomical scan (e.g. a mirrored anatomical
%  scan, also with a second anatomical scan of the same export), or if one
%  scan fits the mirror much better (d < -1, e.g. a mirrored repeated
%  scan), 'consistent' if at least one scan fits the anatomical scan
%  clearly better (d > limit) and no scan the mirror, otherwise 'unclear'
%  (e.g. one BOLD scan with a small difference). The test is relative, i.e.
%  it is unknown which scans are mirrored, as the brain has no reliable
%  left-right marker (its asymmetries are only tendencies of the
%  population), i.e. a mirrored session is quarantined until the DICOM data
%  are corrected or the session is passed by the user (see
%  cat_io_dcm2bids_process). F is empty without tested scans.
%  NKI-RS test (2026-11-04): d of mirrored T1w -5.3 to -0.8 (DWI), -5.7 to
%  -0.4 (PD), and -1.5 to +0.04 (BOLD), of correct T1w +2.2 to +4.7 (DWI),
%  +1.3 to +5.1 (PD), and +0.2 to +1.1 (BOLD).
  F = []; t = find(~cellfun('isempty',LR));
  if isempty(t), return; end
  limit = 0.25; strong = 1;
  d  = cellfun(@(q) q.d,LR(t)); nm = nnz(d < -limit); nc = nnz(d > limit);
  if (nm >= 2 && nm > nc) || any(d < -strong), verdict = 'mirrored';
  elseif nc >= 1 && nm == 0,                   verdict = 'consistent';
  else,                                        verdict = 'unclear';
  end
  F = struct('verdict',verdict,'scans',{names(t)},'d',d,'limit',limit, ...
    'method',['left-right test of the scans of the session relative to the anatomical scan (d < 0: the scan ' ...
    'fits the mirrored anatomical scan better, see flipTest and flipVerdict in cat_io_dcm2bids_pp_anat)']);
end
% =========================================================================
function sd = sliceDistance(Pnii)
%sliceDistance. Slice distance of the scan Pnii in its JSON sidecar
%  (SpacingBetweenSlices, otherwise SliceThickness, empty if unknown).
  sd = [];
  Pj = [regexprep(Pnii,'\.nii(\.gz)?$','') '.json']; if ~exist(Pj,'file'), return; end
  try %#ok<TRYNC>
    J = cat_io_json(Pj);
    if isfield(J,'SpacingBetweenSlices') && isnumeric(J.SpacingBetweenSlices) && ~isempty(J.SpacingBetweenSlices)
      sd = double(J.SpacingBetweenSlices(1));
    elseif isfield(J,'SliceThickness') && isnumeric(J.SliceThickness) && ~isempty(J.SliceThickness)
      sd = double(J.SliceThickness(1));
    end
  end
  if ~isempty(sd) && ~(isfinite(sd) && sd > 0), sd = []; end
end
% =========================================================================
function [Y,V] = scanImage(Pnii,datatype,opts)
%scanImage. Image of a scan (array and header of the first volume) for
%  its alignment: the first volume with the lowest b-value of DWI (the b0
%  with the CSF fits the brain mask of the T1w better than the average,
%  e.g. a Dice of 0.84-0.91 instead of 0.51-0.83 for aligned NKI-TRT DWI),
%  otherwise the denoised average of 4D data of the QC (see
%  cat_io_dcm2bids_qc, also of the anonymized scan), otherwise the first
%  volume (without decompressing the whole file, see niiVolume). Echo
%  images with missing slices use the merged echoes of their series (see
%  conversionInfo in cat_io_dcm2bids_helper).
  [~,~,Pmerged] = cat_io_dcm2bids_helper('conversionInfo',Pnii);
  if ~isempty(Pmerged)
    Pu = cat_io_dcm2bids_helper('prepNii',Pmerged,opts,0);
    try
      V = spm_vol(char(Pu)); V = V(1); Y = spm_read_vols(V);
    catch e
      cat_io_dcm2bids_helper('prepNiigz',Pu,opts); rethrow(e);
    end
    cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
    return
  end
  b = regexprep(Pnii,'\.nii(\.gz)?$','');
  if strcmp(datatype,'dwi')
    vol = 1;
    if exist([b '.bval'],'file')
      try bv = load([b '.bval']); [~,vol] = min(bv(:)); end %#ok<TRYNC>
    end
    [~,dim,mat] = cat_io_dcm2bids_helper('niiHeaderInfo',Pnii);
    V = struct('fname',Pnii,'dim',dim(1:3),'mat',mat);
    Y = cat_io_dcm2bids_helper('niiVolume',Pnii,vol);
    return
  end
  for c = {[b '_denoisedavg.nii.gz'],[b '_denoisedavg.nii'],[spm_file(b,'prefix','anon_') '_denoisedavg.nii.gz']}
    if exist(c{1},'file')
      Pu = cat_io_dcm2bids_helper('prepNii',c{1},opts,0);
      try
        V = spm_vol(char(Pu)); V = V(1); Y = spm_read_vols(V);
      catch e
        cat_io_dcm2bids_helper('prepNiigz',Pu,opts); rethrow(e);
      end
      cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
      return
    end
  end
  [~,dim,mat] = cat_io_dcm2bids_helper('niiHeaderInfo',Pnii);
  V = struct('fname',Pnii,'dim',dim(1:3),'mat',mat);
  Y = cat_io_dcm2bids_helper('niiVolume',Pnii,1);
end
% =========================================================================
function D = nonlinCoreg(Ysrc,Vsrc,M,Yc,Vc)
%nonlinCoreg. Non-linear coregistration of the image Ysrc (grid Vsrc, e.g.
%  the undistorted b0 of DWI or the mean EPI of fMRI) to the T1w with the
%  label map Yc (grid Vc, see sessionAnat) as the non-linear co-registration
%  of CAT (cat_vol_nonlin_coreg): unified segmentation (spm_preproc8) of the
%  source with a subject-specific TPM of the T1w (GM, WM, CSF, and the
%  background of the label map, smoothed by 3 mm, at 2 mm), initialized by
%  the rigid coregistration M (world of the source to the world of the
%  T1w), with the low regularisation of CAT, i.e. a smooth deformation that
%  also corrects remaining distortions of the EPI (about 15 s). D gives the
%  T1w world coordinates of each source voxel (Yi, dim x 3, e.g. to sample
%  the labels of the T1w) and the source voxel of each voxel of the grid Vf
%  of the TPM (Yf, inverse deformation in the orientation of the T1w, e.g.
%  to sample source maps in the T1w or MNI space, see toT1w and warpToMNI).
  vt  = 2; sc = vt ./ sqrt(sum(Vc.mat(1:3,1:3).^2)); dt = ceil(Vc.dim ./ sc);
  Mt  = Vc.mat * [diag(sc) (0.5 - sc(:)/2); 0 0 0 1];
  [x,y,z] = ndgrid(1:dt(1),1:dt(2),1:dt(3)); X = Vc.mat \ Mt * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))]; clear x y z
  L   = reshape(spm_sample_vol(double(Yc),X(1,:),X(2,:),X(3,:),1),dt); clear X
  Pk  = cat(4,max(0,1-abs(L-2)),max(0,L-2),max(0,1-abs(L-1)),max(0,1-L)); clear L % GM, WM, CSF, background
  for k = 1:4, Yk = Pk(:,:,:,k); spm_smooth(Yk,Yk,3/vt*[1 1 1]); Pk(:,:,:,k) = Yk; end
  Pk  = max(Pk,1e-3); Pk = Pk ./ sum(Pk,4);
  T   = tempname; mkdir(T); cl = onCleanup(@() rmdir(T,'s'));
  Ptpm = fullfile(T,'tpm.nii'); Psrc = fullfile(T,'src.nii');
  for k = 1:4, spm_write_vol(struct('fname',Ptpm,'dim',dt,'mat',Mt,'dt',[16 0],'pinfo',[1 0 0]','n',[k 1]),Pk(:,:,:,k)); end
  Ysrc(~isfinite(Ysrc)) = 0;
  spm_write_vol(struct('fname',Psrc,'dim',Vsrc.dim,'mat',Vsrc.mat,'dt',[16 0],'pinfo',[1 0 0]'),Ysrc);
  obj = struct('image',spm_vol(Psrc),'biasfwhm',60,'biasreg',1e-4,'tpm',spm_load_priors8(spm_vol(Ptpm)), ...
    'lkp',[1 2 3 4 4 4],'Affine',M,'reg',[0 1e-5 0.005 0.0005 0.002],'samp',3,'fwhm',3);
  evalc('res = spm_preproc8(obj);');
  % T1w world coordinates of each source voxel, i.e. the source voxels moved
  % by the deformation of spm_preproc8 (B-spline coefficients on its
  % sampling grid, see spm_preproc_write8) and mapped by the coregistration
  d   = Vsrc.dim; prm = [3 3 3 0 0 0]; C = cell(1,3);
  for i = 1:3, C{i} = spm_bsplinc(res.Twarp(:,:,:,i),prm); end
  Mw  = res.Affine * Vsrc.mat; iMT = inv(res.MT); [x1,x2] = ndgrid(1:d(1),1:d(2));
  D   = struct('Yi',zeros([d 3],'single'),'Yf',[],'Vf',struct('dim',dt,'mat',Mt));
  for zi = 1:d(3)
    t1 = min(max(x1*iMT(1,1) + iMT(1,4),1),size(C{1},1));
    t2 = min(max(x2*iMT(2,2) + iMT(2,4),1),size(C{1},2));
    t3 = min(max((zi*iMT(3,3) + iMT(3,4))*ones(size(x1)),1),size(C{1},3));
    W  = Mw * [reshape(x1 + spm_bsplins(C{1},t1,t2,t3,prm),1,[]); reshape(x2 + spm_bsplins(C{2},t1,t2,t3,prm),1,[]); ...
      reshape(zi + spm_bsplins(C{3},t1,t2,t3,prm),1,[]); ones(1,numel(x1))];
    for i = 1:3, D.Yi(:,:,zi,i) = reshape(W(i,:),size(x1)); end
  end
  % source voxel of each TPM voxel (inverse deformation)
  X    = Mt \ [double(reshape(D.Yi,[],3))'; ones(1,prod(d))];
  D.Yf = spm_diffeo('invdef',reshape(single(X(1:3,:)'),[d 3]),dt,eye(4),eye(4));
end
% =========================================================================
function Yt = toT1w(Y,D)
%toT1w. Image Y (array in the grid of the source of the non-linear
%  coregistration D, see nonlinCoreg, volumes in the 4th dimension) in the
%  space of the T1w (grid D.Vf, e.g. the DEC map as overlay of the T1w).
  X  = double(reshape(D.Yf,[],3))'; Yt = zeros([D.Vf.dim size(Y,4)],'single');
  for vi = 1:size(Y,4)
    Yv = double(Y(:,:,:,vi)); Yv(~isfinite(Yv)) = 0;
    Yt(:,:,:,vi) = reshape(spm_sample_vol(Yv,X(1,:),X(2,:),X(3,:),1),D.Vf.dim);
  end
end
% =========================================================================
function c = maskCenter(m,V)
%maskCenter. Center of the mask m (grid V) in world coordinates (mm).
  [i,j,k] = ind2sub(size(m),find(m));
  c = V.mat * [mean(i); mean(j); mean(k); 1]; c = c(1:3);
end
% =========================================================================
function d = diceSampled(m,Yc,Mc,W)
%diceSampled. Dice coefficient of the mask m and of the brain (c0 > 0.5 of
%  the label map Yc with the voxel-to-world matrix Mc) sampled at the world
%  coordinates W (4 x voxels of m).
  X = Mc \ W;
  b = spm_sample_vol(Yc,X(1,:),X(2,:),X(3,:),1)' > 0.5;
  d = 2 * nnz(m & b) / max(1,nnz(m) + nnz(b));
end
% =========================================================================
function [Yw,Vw] = warpToMNI(Y,V,M,Py,D)
%warpToMNI. Image Y (array with the grid V, volumes in the 4th dimension)
%  in MNI space, i.e. sampled (trilinear) at the positions of the
%  deformation Py of the T1w segmentation (y_ field of SPM, unzipped: the
%  native T1w coordinates of each template voxel) via the rigid
%  transformation M from the world space of V to the world space of the
%  T1w (eye(4) for the T1w itself, see coregAnat) or the non-linear
%  coregistration D (if given, see nonlinCoreg). Vw is the template grid.
  N   = nifti(Py); dim = N.dat.dim(1:3);
  y   = reshape(double(N.dat(:,:,:,1,:)),[prod(dim) 3])';
  if exist('D','var') && ~isempty(D) % (source voxels of the inverse deformation)
    Xt = D.Vf.mat \ [y; ones(1,size(y,2))]; X = ones(4,size(y,2)); clear y
    for i = 1:3, X(i,:) = spm_sample_vol(double(D.Yf(:,:,:,i)),Xt(1,:),Xt(2,:),Xt(3,:),1); end
  else
    X = (M * V.mat) \ [y; ones(1,size(y,2))]; clear y
  end
  Yw  = zeros([dim size(Y,4)],'single');
  for vi = 1:size(Y,4)
    Yv = double(Y(:,:,:,vi)); Yv(~isfinite(Yv)) = 0;
    Yw(:,:,:,vi) = reshape(spm_sample_vol(Yv,X(1,:),X(2,:),X(3,:),1),dim);
  end
  M0 = N.mat; M0(4,:) = [0 0 0 1];
  Vw = struct('dim',dim,'mat',M0,'dt',[16 0],'pinfo',[1 0 0]');
end
% =========================================================================
function R = headRotation(A,M)
%headRotation. Rotation from the world space of a scan to the head (MNI)
%  orientation, i.e. of the affine registration of the T1w segmentation A
%  (seg8, see sessionAnat) and the rigid transformation M from the world
%  space of the scan to the world space of the T1w (polar decomposition).
  S = load(A.Pseg8,'Affine');
  [U,~,W] = svd(S.Affine(1:3,1:3) * M(1:3,1:3)); R = U * W';
  if det(R) < 0, U(:,3) = -U(:,3); R = U * W'; end
end
% =========================================================================
function [vdm,info] = scopeVDM(Ppair,vols,Vt,Yt,flip,TRT,opts)
%scopeVDM. Voxel displacement map (VDM, in voxels along the phase-encoding
%  axis j) of a target image (grid Vt with the distorted mean image Yt) by
%  SCOPE (susceptibility correction using opposite phase-encoding, spm_scope
%  of SPM25, a re-implementation of FSL topup) of the mean images of the
%  volumes vols (all if empty) of the database images Ppair (e.g. the AP/PA
%  spin-echo field maps or the b0 volumes of DWI scans with opposite phase-
%  encoding direction, the realigned images of the QC if available).
%  The VDM of the pair is estimated with the settings and the resolution
%  limit of the preprocessing level (see levelParameters, i.e. the SPM
%  default settings at the native resolution for level 1 and faster
%  settings at lower resolutions for higher levels) and cached in the
%  database (catDCM2BIDSscope_*.nii next to the first image, with the
%  resolution and settings in the name). It is mapped to the target by the rigid
%  coregistration of the pair image with the phase-encoding direction of
%  the target (the first image, or the second one for flip) to the target
%  and scaled by the ratio of the total readout times TRT = [target pair]
%  (and inverted for flip), i.e., the undistorted target is sampled at
%  Yt(i,j + vdm(i,j,k),k) (see unwarpMatrix). info describes the correction.
  vdm  = [];
  if ~exist('spm_scope','file'), addpath(fullfile(spm('dir'),'toolbox','Spatial')); end
  if ~exist('spm_noise_estimate','file'), addpath(fullfile(spm('dir'),'toolbox','Longitudinal')); end
  pname = @(P) spm_file(fileparts(P),'basename'); % series directory, e.g. snr-0007-SpinEchoFieldMap_AP

  % mean images of the pair
  m = cell(1,2); Vp = cell(1,2);
  for k = 1:2
    [P,Prp] = qcFiles(Ppair{k},opts,''); % (realignment of the QC, of the defaced copy for level 2)
    keep = exist(regexprep(P,'\.gz$',''),'file') > 0; % unzipped by the caller (e.g. the target itself)
    Pu = cat_io_dcm2bids_helper('prepNii',{P},opts,0);
    try
      V = cat_io_dcm2bids_helper('realignedVolumes',Pu{1},Prp,opts); vi = vols{k}; if isempty(vi), vi = 1:numel(V); end
      m{k} = 0; for i = vi(:)', m{k} = m{k} + cat_io_dcm2bids_helper('realignedVolume',V,i); end
      m{k} = m{k} / numel(vi); Vp{k} = rmfield(V(1),intersect(fieldnames(V),{'rmask','rinterp'}));
    catch e
      if ~keep, cat_io_dcm2bids_helper('prepNiigz',Pu,opts); end
      rethrow(e);
    end
    if ~keep, cat_io_dcm2bids_helper('prepNiigz',Pu,opts); end
  end
  if ~isequal(Vp{1}.dim,Vp{2}.dim), info = 'none (pair of different size)'; return; end

  % VDM of the pair (cached), at the resolution limit (isotropic voxels of
  % the same field of view), in voxels of the first image
  p    = levelParameters(opts.pplevel);
  vx   = sqrt(sum(Vp{1}.mat(1:3,1:3).^2));
  res  = max([vx p.scope.res]);
  stag = sprintf('%s_b%d',sprintf('%g',p.scope.fwhm),p.scope.interp); % settings, e.g. 8421_b1
  snr2 = regexp(pname(Ppair{2}),'^snr-(\d+)','tokens','once'); if isempty(snr2), snr2 = {'x'}; end
  Pvdm = fullfile(fileparts(Ppair{1}),sprintf('catDCM2BIDSscope_vdm_snr-%s_%0.1fmm_%s.nii',snr2{1},res,stag));
  if ~exist(Pvdm,'file') && ~exist([Pvdm '.gz'],'file') || opts.rerun
    T  = tempname; mkdir(T);
    sc = res ./ vx; dimN = ceil(Vp{1}.dim ./ sc);
    MN = Vp{1}.mat * [diag(sc) (0.5 - sc(:)/2); 0 0 0 1];
    [x,y,z] = ndgrid(1:dimN(1),1:dimN(2),1:dimN(3)); X = Vp{1}.mat \ MN * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))];
    for k = 1:2 % (spm_scope realigns its input images, i.e. only temporary copies)
      Y = reshape(spm_sample_vol(m{k},X(1,:),X(2,:),X(3,:),1),dimN);
      spm_write_vol(struct('fname',fullfile(T,sprintf('pe%d.nii',k)),'dim',dimN,'mat',MN,'dt',[16 0],'pinfo',[1 0 0]'),Y);
    end
    try
      runScope(T,p.scope.fwhm,p.scope.interp);
      Vv = spm_vol(fullfile(T,'vdm5_pe1.nii'));
    catch e
      rmdir(T,'s'); rethrow(e);
    end
    [x,y,z] = ndgrid(1:Vp{1}.dim(1),1:Vp{1}.dim(2),1:Vp{1}.dim(3)); X = Vv.mat \ Vp{1}.mat * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))];
    v = reshape(spm_sample_vol(Vv,X(1,:),X(2,:),X(3,:),1),Vp{1}.dim) * sc(2);
    rmdir(T,'s');
    if nnz(isfinite(v)) < 0.5 * numel(v) || ~any(abs(v(isfinite(v))) > 0.01) % failed estimation (no cache)
      info = 'none (SCOPE failed)'; return
    end
    v(~isfinite(v)) = 0;
    Vo = struct('fname',Pvdm,'dim',Vp{1}.dim,'mat',Vp{1}.mat,'dt',[16 0],'pinfo',[1 0 0]', ...
      'descrip',sprintf('SCOPE VDM of %s and %s (%0.1f mm, %s)',pname(Ppair{1}),pname(Ppair{2}),res,stag));
    spm_write_vol(Vo,v);
    cat_io_dcm2bids_helper('prepNiigz',{Pvdm},opts);
  else
    Pu = cat_io_dcm2bids_helper('prepNii',{niiFile(fileparts(Pvdm),spm_file(Pvdm,'basename'))},opts,0);
    v  = spm_read_vols(spm_vol(Pu{1}));
    cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
  end

  % mapping to the target (the phase-encoding axes have to be parallel)
  pe = 1 + flip;
  M  = coregImages(Yt,Vt,m{pe},Vp{pe});
  aj = M(1:3,1:3) * Vt.mat(1:3,2); ap = Vp{1}.mat(1:3,2);
  if abs(aj' * ap) / (norm(aj) * norm(ap)) < cosd(10), info = 'none (other phase-encoding axis)'; return; end
  [x,y,z] = ndgrid(1:Vt.dim(1),1:Vt.dim(2),1:Vt.dim(3)); X = Vp{1}.mat \ M * Vt.mat * [x(:)'; y(:)'; z(:)'; ones(1,numel(x))];
  r   = TRT(1) / TRT(2); if ~isfinite(r), r = 1; end    % ratio of the total readout times
  vdm = reshape(spm_sample_vol(v,X(1,:),X(2,:),X(3,:),1),Vt.dim) * r * (1 - 2*flip);
  if nnz(isfinite(vdm)) < 0.5 * numel(vdm), vdm = []; info = 'none (mapping to the scan failed)'; return; end
  vdm(~isfinite(vdm)) = 0;
  info = sprintf('SCOPE (%s and %s, %0.1f mm, %s)',pname(Ppair{1}),pname(Ppair{2}),res,stag);
end
% =========================================================================
function runScope(T,fwhm,interp) %#ok<INUSD> (evalc)
%runScope. SCOPE (spm_scope) of the images pe1.nii and pe2.nii of the
%  directory T (VDM in vdm5_pe1.nii) with the spatial scales fwhm and the
%  B-spline degree interp
%   (1) with the default boundary condition of spm_diffeo (0) that spm_scope
%       requires, whereas the SPM segmentation sets 1 (spm_preproc8), which
%       results in wrong VDMs (e.g. 2 mm median error and WM FA as without
%       correction), and
%   (2) without visible figures, as spm_scope draws each iteration into the
%       SPM Graphics window (created if missing and raised if visible) and
%       its title into the current figure, i.e. here into a hidden figure
%       (existing Graphics windows get another tag until the end).
  bc = spm_diffeo('boundary'); spm_diffeo('boundary',0);
  Fg = findall(allchild(0),'Flat','Tag','Graphics'); set(Fg,'Tag','Graphics (hidden by cat_io_dcm2bids_pp_anat)');
  F0 = get(0,'CurrentFigure');
  Fh = figure('Visible','off','Tag','Graphics','IntegerHandle','off','HandleVisibility','on');
  c  = onCleanup(@() restoreScope(bc,Fh,Fg,F0)); % (also on errors)
  evalc('spm_scope(fullfile(T,''pe1.nii''),fullfile(T,''pe2.nii''),fwhm,[0 10 100],interp,1,''vdm5_'',T);');
end
% =========================================================================
function restoreScope(bc,Fh,Fg,F0)
%restoreScope. Boundary condition of spm_diffeo, figures, and current
%  figure before runScope.
  spm_diffeo('boundary',bc);
  if isvalid(Fh), delete(Fh); end
  set(Fg(isvalid(Fg)),'Tag','Graphics');
  if ~isempty(F0) && isvalid(F0), set(0,'CurrentFigure',F0); end
end
% =========================================================================
function W = unwarpMatrix(dim,vdm,ind)
%unwarpMatrix. Sparse matrix W that samples a distorted volume Y at the
%  undistorted positions of the voxels ind by the voxel displacement map
%  vdm along the phase-encoding axis j (linear interpolation, see
%  scopeVDM, no correction for an empty vdm), i.e., the undistorted values
%  of the voxels ind are W * Y(:).
  ind = ind(:); n = numel(ind);
  [i,j,k] = ind2sub(dim,ind);
  if isempty(vdm), p = j; else, p = j + double(vdm(ind)); end
  p  = min(dim(2),max(1,p)); j0 = min(dim(2)-1,floor(p)); w = p - j0;
  W  = sparse([1:n 1:n]',[sub2ind(dim,i,j0,k); sub2ind(dim,i,j0+1,k)],[1-w; w],n,prod(dim));
end

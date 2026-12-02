function varargout = cat_io_dcm2bids_pp_rsfmri(action,varargin)
%cat_io_dcm2bids_pp_rsfmri. Basic preprocessing of resting-state fMRI.
%  Quality and functional connectivity measures of each resting-state BOLD
%  scan (task rest, not task fMRI) of a session with at least 100 volumes,
%  and only the quality measures (1-4) of BOLD scans of unknown task 
%  (task-other, e.g. of anonymized data without protocol name), 
%  with the parameters of the 
%  preprocessing level opts.pplevel (see levelParameters in 
%  cat_io_dcm2bids_pp_anat, i.e. the resolution and settings of SCOPE, and only
%  the first scan for higher levels, unless all scans are processed by
%  opts.preprocessing = 2, whereas subsets of the volumes were 
%  tested but not used, as they bias the connectivity):
%    (1) realigned images of the QC with its motion parameters (rp_*.txt)
%    (2) distortion correction by the voxel displacement map of SCOPE of
%        the spin-echo field maps of the session with opposite phase-
%        encoding direction (e.g. AP/PA, see scopeVDM in 
%        cat_io_dcm2bids_pp_anat), i.e., the volumes are sampled at their 
%        undistorted positions without resampling of the 4D data
%    (3) brain, gray matter (GM), white matter (WM), CSF, and the parcels
%        of the Schaefer2018 atlas of CAT (100 parcels, 17 networks) of the
%        T1w segmentation of the session by the rigid and non-linear 
%        coregistration of the mean EPI to the T1w (with the Dice of the 
%        brain masks as test, see coregAnat and nonlinCoreg in 
%        cat_io_dcm2bids_pp_anat) and the
%        deformation of the segmentation (native space), only voxels with
%        signal in all volumes (i.e. not the edge slices of the field of
%        view that are missing in some volumes after the realignment)
%    (4) quality measures: framewise displacement (FD, Power et al. 2012:
%        mean, maximum, and percentage of volumes with FD > 0.5 mm), DVARS
%        (median of the RMS of the signal change between volumes in percent
%        of the mean signal), and temporal SNR (median of the GM voxels of
%        the linearly detrended signal)
%    (5) nuisance regression of the GM signal (24 motion parameters, mean
%        WM and CSF signal, linear trend, and DCT high-pass filter of
%        0.01 Hz) and low-pass filter of 0.1 Hz (FFT), without global
%        signal regression; for the high reliability of level 0 (see
%        rsfmri in levelParameters of cat_io_dcm2bids_pp_anat) without
%        low-pass filter, with the 6 low-pass filtered motion parameters
%        (0.1 Hz, i.e. without the respiration of fast TRs), and with the
%        censoring of the volumes with a FD of the filtered parameters
%        above 0.5 mm (and of the following volume, Power et al. 2014)
%    (6) functional connectivity: global correlation (GCOR, Saad et al.
%        2013, average correlation of all GM voxels), Fisher-z correlation
%        matrix of the parcels, average within-network connectivity of the
%        7 networks (Yeo et al. 2011), average between-network connectivity,
%        and system segregation ((within - between) / within, Chan et al.
%        2014)
%  The results are saved in the database (catDCM2BIDSrsfmri_<scan>.json with
%  the coregistration to the T1w, the connectivity matrix 
%  catDCM2BIDSrsfmri_conn_<scan>.tsv, and the distortion-corrected mean EPI
%  catDCM2BIDSrsfmri_mean_<scan>.nii in the space of the scan, e.g. as 
%  underlay of the network rendering via the coregistration and the 
%  registration of the session, see cat_io_dcm2bids_render) and copied to 
%  the BIDS derivatives (the matrix and map only for opts.output 3 and 5,
%  otherwise only in the derivatives index of the database), where the 
%  mean FD and the temporal noise (1/tSNR) are rated in the QC JSON of the
%  scan in the BIDS derivatives (FDR and TNR, see qualityRatings).
%  The segmentation is the one of the session (T1w, otherwise UNIT1, T2w, 
%  or FLAIR, see anatScan in cat_io_dcm2bids_pp_anat). The
%  measures (4) and (6) without T1w segmentation are restricted to the
%  quality measures with a brain mask of the mean EPI.
%
%  varargout = cat_io_dcm2bids_pp_rsfmri(action,varargin)
%
%  Actions (see the help of the local functions):
%    cat_io_dcm2bids_pp_rsfmri('processSession',Pdbnii,Vjson,datatype,suffix,BIDSpathd,BIDSfile,opts)
%    [names,net,nets] = cat_io_dcm2bids_pp_rsfmri('networks',name)
%    P = cat_io_dcm2bids_pp_rsfmri('atlasFile',name)
%
%  See also cat_io_dcm2bids_pp_anat, cat_io_dcm2bids_pp_dwi.

  switch action
    case {'processSession','networks','atlasFile'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_pp_rsfmri:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function processSession(Pdbnii,Vjson,datatype,suffix,BIDSpathd,BIDSfile,opts)
%processSession. Measures of the resting-state BOLD scans of a session 
%  (task rest, also resting or rs of BIDS inputs, i.e. not task fMRI, see 
%  the help of this file) and the quality measures of the BOLD scans of 
%  unknown task (task-other, after the resting-state scans) with the 
%  database images Pdbnii, sidecars Vjson, BIDS datatype and suffix, 
%  derivatives directory BIDSpathd, and BIDS file of all scans of the 
%  session.
  bold = find(strcmp(datatype,'func') & strcmp(suffix,'bold') & ~cellfun('isempty',Pdbnii) & ...
    ~cellfun('isempty',BIDSfile)); 
  istask = @(re) bold(~cellfun('isempty',regexpi(BIDSfile(bold),re,'once'))); 
  rest = istask('_task-(rest[a-z]*|rs(fmri)?)_');                 % resting state (not task fMRI)
  bold = [rest istask('_task-other_')];                          % and unknown task (only quality measures)
  if isempty(bold), return; end
  A = cat_io_dcm2bids_pp_anat('sessionAnat',Pdbnii,datatype,suffix);
  if ~isempty(A) % BIDS file of the segmented scan (e.g. for the rendering), also of another session
    A.bids = ''; if ~isempty(BIDSfile{A.i}), A.bids = spm_file(BIDSfile{A.i},'basename'); end
    A.other = ~strcmp(fileparts(fileparts(Pdbnii{A.i})),fileparts(fileparts(Pdbnii{bold(1)}))); 
  end
  p = cat_io_dcm2bids_pp_anat('levelParameters',opts.pplevel);
  p.onescan = p.onescan && ~(isfield(opts,'preprocessing') && opts.preprocessing > 1); % (all scans, e.g. rescans and tests)
  first = bold(1);                % first scan with at least 100 volumes (for higher levels)
  for i = bold
    d = fieldValue(Vjson{i},'Dimensions',[]); 
    if numel(d) > 3 && d(4) >= 100, first = i; break; end
  end
  for i = bold
    try
      processScan(i,Pdbnii,Vjson,datatype,suffix,A,BIDSpathd{i},BIDSfile{i},opts,~p.onescan || isequal(i,first),ismember(i,rest));
    catch e
      cat_io_cprintf('err','%60s : rs-fMRI failed: %s (%s, line %d)\n',scanName(BIDSfile{i}), ...
        e.message,e.stack(1).name,e.stack(1).line);
    end
  end
end
% =========================================================================
function processScan(i,Pdbnii,Vjson,datatype,suffix,A,BIDSpathd,BIDSfile,opts,compute,fc)
%processScan. Measures of the BOLD scan i of the session (see
%  processSession, without functional connectivity for fc false, i.e. 
%  scans of unknown task), that are skipped if the results of the same or a lower
%  preprocessing level exist (besides opts.rerun, see levelUpdate in
%  cat_io_dcm2bids_pp_anat). Without compute, only existing results are
%  exported (results of older versions are processed again, as well as
%  results of another denoising, i.e. of level 0 for the levels 1 to 4
%  and vice versa, see denoisingText).
  [pth,nam] = fileparts(regexprep(Pdbnii{i},'\.gz$',''));
  Pjson = fullfile(pth,['catDCM2BIDSrsfmri_' nam '.json']);
  Pconn = fullfile(pth,['catDCM2BIDSrsfmri_conn_' nam '.tsv']);
  % results of older versions, of another denoising, and results without
  % T1w (if a T1w is available now, e.g. of another session) are processed
  % again (also without compute)
  noT1w   = exist(Pjson,'file') && ~isempty(A) && ~cat_io_dcm2bids_pp_anat('hasT1w',Pjson);
  other   = exist(Pjson,'file') && ~strcmp(resultDenoising(Pjson),denoisingText(opts.pplevel));
  compute = compute || (exist(Pjson,'file') && cat_io_dcm2bids_pp_anat('levelOutdated',Pjson)) || noT1w || other;
  if ~compute && ~exist(Pjson,'file'), return; end
  if compute && (noT1w || other || cat_io_dcm2bids_pp_anat('levelUpdate',Pjson,opts))
    stime = tic;
    [P,Prp] = cat_io_dcm2bids_pp_anat('qcFiles',Pdbnii{i},opts,'func'); % input and realignment of the QC (of the defaced copy for level 2)
    if isempty(Prp)
      cat_io_cprintf([.5 .5 .5],'%60s : rs-fMRI skipped (no realignment of the QC)\n',scanName(BIDSfile));
      return
    end
    Pu = cat_io_dcm2bids_helper('prepNii',{P},opts,0);
    try
      [J,C,Ymap] = estimateMeasures(i,Pu{1},Prp,Pdbnii,Vjson,datatype,suffix,A,opts,fc);
    catch e
      cat_io_dcm2bids_helper('prepNiigz',Pu,opts); rethrow(e);
    end
    cat_io_dcm2bids_helper('prepNiigz',Pu,opts);
    if isempty(J)
      cat_io_cprintf([.5 .5 .5],'%60s : rs-fMRI skipped (less than 100 volumes or no motion parameters)\n',scanName(BIDSfile));
      return
    end
    J.method.duration = round(toc(stime)); J.software = cat_io_dcm2bids_helper('software');
    cat_io_json(Pjson,J);
    if ~isempty(C), cat_io_dcm2bids_helper('writeTable',Pconn,C,'tsv'); end
    for mi = 1:numel(Ymap) % mean EPI in the space of the scan and in MNI space
      V = Ymap(mi).V; V.fname = fullfile(pth,['catDCM2BIDSrsfmri_' Ymap(mi).name '_' nam '.nii']);
      V.descrip = sprintf('%s EPI (cat_io_dcm2bids_pp_rsfmri)',Ymap(mi).name); spm_write_vol(V,Ymap(mi).Y);
      cat_io_dcm2bids_helper('prepNiigz',{V.fname},opts);
    end
  else
    J = cat_io_json(Pjson);
  end

  % copy to the BIDS derivatives (the matrix and map for opts.output 3 and
  % 5, otherwise only registered in the derivatives index of the 
  % database, see registerDerivative in cat_io_dcm2bids_helper)
  bnam = spm_file(BIDSfile,'basename');
  if ~exist(BIDSpathd,'dir'), mkdir(BIDSpathd); end
  copyfile(Pjson,fullfile(BIDSpathd,['catDCM2BIDSrsfmri_' bnam '.json']));
  if exist(Pconn,'file')
    cat_io_dcm2bids_helper('registerDerivative',Pconn,fullfile(BIDSpathd,['catDCM2BIDSrsfmri_conn_' bnam]));
    if cat_io_dcm2bids_helper('ppExport',opts)
      copyfile(Pconn,fullfile(BIDSpathd,['catDCM2BIDSrsfmri_conn_' bnam '.tsv']));
    end
  end
  for m = {'mean'}
    Pmap = fullfile(pth,['catDCM2BIDSrsfmri_' m{1} '_' nam '.nii']);
    if ~exist(Pmap,'file'), Pmap = [Pmap '.gz']; end
    if exist(Pmap,'file')
      cat_io_dcm2bids_helper('registerDerivative',Pmap,fullfile(BIDSpathd,['catDCM2BIDSrsfmri_' m{1} '_' bnam]));
      if cat_io_dcm2bids_helper('ppExport',opts)
        cat_io_dcm2bids_helper('exportNii',Pmap,fullfile(BIDSpathd,['catDCM2BIDSrsfmri_' m{1} '_' bnam]),opts);
      end
    end
  end
  Q = J.qc; F = J.connectivity;
  qualityRatings(fullfile(BIDSpathd,['catDCM2BIDSqc_' bnam '.json']),Q,opts);
  cens = ''; if isfield(Q,'censored_pct'), cens = sprintf(', %0.0f%% censored',Q.censored_pct); end % (level 0)
  if isfinite(F.GCOR)
    fcs = sprintf('GCOR %0.3f, segregation %0.2f',F.GCOR,F.segregation); 
  else
    fcs = 'no connectivity (unknown task)'; 
  end
  fprintf('%60s : rs-fMRI FD %0.2f mm (%0.0f%% > 0.5%s), tSNR %0.0f, %s, %s\n', ...
    scanName(BIDSfile),Q.FD_mean,Q.FD_pct05,cens,Q.tSNR,fcs,J.method.distortion_correction);
end
% =========================================================================
function qualityRatings(Pqcj,Q,opts)
%qualityRatings. Quality measures of the rs-fMRI measures Q in the QC JSON
%  Pqcj of the scan (in the BIDS derivatives, as the protocol rating PFR, 
%  see cat_io_dcm2bids_process, not part of the SQR): mean framewise 
%  displacement FDM (mm) and temporal noise TNM (1/tSNR of the GM) with 
%  their ratings FDR and TNR (marks 1 and 6 for the [best worst] measures
%  of opts.qcdefault.func, linear, clipped to 0.5-10.5, as qualityRating in
%  cat_io_dcm2bids_qc).
  if ~exist(Pqcj,'file') || ~isfield(opts,'qcdefault') || ~isfield(opts.qcdefault,'func'), return; end
  D = opts.qcdefault.func; M = struct('FDM',Q.FD_mean,'TNM',1 / Q.tSNR); 
  J = cat_io_json(Pqcj); 
  for fn = {'FDM','TNM'}
    if ~isfield(D,fn{1}) || numel(D.(fn{1})) ~= 2 || ~isfinite(M.(fn{1})), continue; end
    J.qualitymeasures.(fn{1}) = M.(fn{1}); 
    J.qualityrating.([fn{1}(1:2) 'R']) = max(0.5,min(10.5,(M.(fn{1}) - D.(fn{1})(1)) / diff(D.(fn{1})) * 5 + 1));
  end
  cat_io_json(Pqcj,J);
end
% =========================================================================
function [J,C,Ymap] = estimateMeasures(i,P,Prp,Pdbnii,Vjson,datatype,suffix,A,opts,fc)
%estimateMeasures. Measures of the (unzipped) image P of the BOLD scan i 
%  (without the nuisance regression and connectivity (5-6) for fc false)
%  with the realignment (motion parameters) Prp of the QC, i.e. of its
%  realigned volumes resliced in memory (see realignedVolumes in 
%  cat_io_dcm2bids_helper): result structure J (JSON, with the
%  coregistration to the T1w), the connectivity matrix C (table with the 
%  parcel names), and the distortion-corrected mean EPI Ymap (structure 
%  array with the name, image Y, and grid V: mean in the space of the scan,
%  e.g. as underlay of the network in the rendering).
  J  = []; C = {}; Ymap = struct('name',{},'Y',{},'V',{}); parc = 'Schaefer2018_100Parcels_17Networks_order'; % parcellation (CAT)
  Vi = cat_io_dcm2bids_helper('realignedVolumes',P,Prp,opts); T = numel(Vi); dim = Vi(1).dim;
  TR = fieldValue(Vjson{i},'RepetitionTime',nan);
  rp = load(Prp);
  if T < 100 || size(rp,1) ~= T || ~isfinite(TR), return; end
  Ym = 0; vm = 1:max(1,floor(T/50)):T;                      % mean of 50 volumes
  for t = vm, Ym = Ym + cat_io_dcm2bids_helper('realignedVolume',Vi,t); end; Ym = Ym / numel(vm);

  % (2) distortion correction (sampling at the undistorted positions)
  [vdm,dc] = distortion(i,Pdbnii,Vjson,datatype,suffix,Vi(1),Ym,opts);
  Wall = cat_io_dcm2bids_pp_anat('unwarpMatrix',dim,vdm,(1:prod(dim))');
  Ymu  = reshape(Wall * Ym(:),dim);

  % (3) brain, tissues, and parcels (T1w segmentation of the session)
  M = eye(4); Qc = struct();
  Vo = struct('dim',dim,'mat',Vi(1).mat,'dt',[16 0],'pinfo',[1 0 0]');
  Ymap(1) = struct('name','mean','Y',single(Ymu),'V',Vo);
  if ~isempty(A) % (rigid and non-linear coregistration to the T1w)
    [M,Qc,Dn] = cat_io_dcm2bids_pp_anat('coregAnat',Ymu,Vi(1),A,opts);
    L     = cat_io_dcm2bids_pp_anat('sampleAnat',Vi(1),M,A,{atlasFile(parc)},opts,Dn);
    brain = L.c0 > 0.5; mask = 'T1w segmentation (with signal in all volumes)';
    c0    = L.c0(brain); par = L.atlas{1}(brain);
  else
    brain = Ymu > 0.2 * cat_stat_prctile(Ymu(:),99); mask = 'mean EPI threshold (with signal in all volumes)';
    c0    = 2 * ones(nnz(brain),1); par = zeros(nnz(brain),1);
  end
  W  = Wall(brain(:),:); clear Wall
  Y  = zeros(T,nnz(brain),'single'); bad = zeros(nnz(brain),1);
  for t = 1:T
    Yt = reshape(cat_io_dcm2bids_helper('realignedVolume',Vi,t),[],1); Y(t,:) = W * Yt; bad = bad + W * double(~(Yt > 0)); % (also NaN)
  end
  % voxels with signal in all volumes (e.g. not the edge slices of the field
  % of view that are missing in some volumes after the realignment)
  ok = bad == 0 & std(Y,0,1)' > 0;
  gm = ok & c0 >= 1.5 & c0 <= 2.5; wm = ok & c0 >= 2.9; csf = ok & c0 >= 0.5 & c0 <= 1.1;

  % (4) quality measures
  p    = cat_io_dcm2bids_pp_anat('levelParameters',opts.pplevel); d = p.rsfmri; % (denoising of the level)
  fd   = @(r) [0; sum(abs(diff(r(:,1:3))),2) + 50 * sum(abs(diff(r(:,4:6))),2)];
  FD   = fd(rp);
  X1   = single([ones(T,1) (1:T)' / T]);
  mu   = mean(Y,1);
  sd   = std(Y(:,gm) - X1 * (X1 \ Y(:,gm)),0,1);
  Q    = struct('FD_mean',mean(FD),'FD_max',max(FD),'FD_pct05',100 * mean(FD > 0.5), ...
    'DVARS',median(sqrt(mean(diff(Y(:,ok),1,1).^2,2))) / mean(mu(ok)) * 100,'tSNR',median(mu(gm) ./ sd), ...
    'voxels_without_signal',nnz(bad));                     % (brain voxels without signal in some volumes)

  % (5) nuisance regression of the GM signal and low-pass filter, with the
  % low-pass filtered motion parameters and the censoring of level 0 (the
  % regression is fitted to the remaining volumes, whose correlation is
  % used, and the censored volumes are interpolated for the low-pass filter)
  rpm = rp(:,1:6); keep = true(T,1);
  if isfinite(d.rpfilter)
    rpm = lowpass(rpm,TR,d.rpfilter); FDf = fd(rpm);
    Q.FD_filtered_mean = mean(FDf); Q.FD_filtered_max = max(FDf);
    if isfinite(d.censor)
      b = find(FDf > d.censor); keep([b; min(T,b + 1)]) = false;
      if nnz(keep) < T / 2, keep(:) = true; end             % (no censoring of more than half of the volumes)
      Q.censored_pct = 100 * mean(~keep);
    end
  end
  N  = struct('GCOR',nan,'within',nan,'between',nan,'segregation',nan,'parcels',0);
  if fc
    dR = [zeros(1,6); diff(rpm)];
    if d.motion == 24, Xn = [rpm rpm.^2 dR dR.^2]; else, Xn = rpm; end
    if any(wm),  Xn = [Xn mean(Y(:,wm),2)];  end
    if any(csf), Xn = [Xn mean(Y(:,csf),2)]; end
    Xn = (Xn - mean(Xn,1)) ./ max(eps,std(Xn,0,1));
    K  = floor(2 * T * TR * 0.01);                            % DCT components below 0.01 Hz
    Xd = spm_dctmtx(T,K + 1);
    X  = single([Xd (1:T)' / T Xn]);
    Yg = Y(:,gm); clear Y
    Yg = Yg - X * (X(keep,:) \ Yg(keep,:));
    if isfinite(d.lowpass)
      if ~all(keep), t = (1:T)'; Yg(~keep,:) = interp1(t(keep),Yg(keep,:),t(~keep),'linear','extrap'); end
      Yg = lowpass(Yg,TR,d.lowpass);
    end
    Yg = Yg(keep,:);

    % (6) functional connectivity
    Z  = Yg ./ max(eps,sqrt(sum(Yg.^2,1)));                   % unit norm (zero mean after the regression)
    N.GCOR = double(sum(mean(Z,2).^2));
    [names,net,nets] = networks(parc);
    pg = par(gm); np = numel(net); TS = nan(size(Yg,1),np,'single');
    for p = 1:np
      v = pg == p;
      if nnz(v) >= 5, TS(:,p) = mean(Yg(:,v),2); end
    end
    ok = all(isfinite(TS),1);
    if nnz(ok) > 2
      R  = nan(np); R(ok,ok) = atanh(min(0.999999,corrcoef(double(TS(:,ok))))); R(1:np+1:end) = nan;
      up = triu(true(np),1) & isfinite(R); same = net(:) == net(:)';
      N.within  = mean(R(up & same)); N.between = mean(R(up & ~same));
      N.segregation = (N.within - N.between) / N.within;
      N.parcels = nnz(ok);
      for ni = 1:numel(nets)
        N.network.(nets{ni}) = mean(R(up & net(:) == ni & net(:)' == ni));
      end
      C = [{'parcel'} names(:)'; names(:) num2cell(R)];
    end
  end
  p = cat_io_dcm2bids_pp_anat('levelParameters',opts.pplevel); [nuis,lp] = denoisingFields(d);
  J.method = struct('level',opts.pplevel,'version',p.version,'volumes',T,'RepetitionTime',TR,'distortion_correction',dc,'masks',mask, ...
    'nuisance',nuis,'lowpass',lp,'parcellation','Schaefer2018 100 parcels, 17 networks (CAT), 7 networks of Yeo 2011', ...
    'coregistration',Qc);
  if ~fc, J.method.connectivity = 'none (unknown task, only the quality measures)'; end
  if ~isempty(A), J.method.T1w = A.bids; J.method.T1w_other_session = isfield(A,'other') && A.other; end
  J.coreg = M; % world space of the scan to the world space of the T1w
  J.qc = Q;
  J.connectivity = N;
end
% =========================================================================
function Y = lowpass(Y,TR,lp)
%lowpass. Low-pass filter of the columns of Y (time series with the
%  repetition time TR) with the cut-off frequency lp in Hz (FFT, the mean
%  is kept).
  T = size(Y,1); f = (0:T-1)' / (T * TR); f = min(f,1/TR - f);
  F = fft(Y,[],1); F(f > lp,:) = 0; Y = real(ifft(F,[],1));
end
% =========================================================================
function [nuis,lp] = denoisingFields(d)
%denoisingFields. Description of the denoising d (rsfmri of levelParameters
%  in cat_io_dcm2bids_pp_anat) for the method fields nuisance and lowpass
%  of the results.
  if d.motion == 24, mot = '24 motion parameters'; else, mot = sprintf('%d motion parameters',d.motion); end
  if isfinite(d.rpfilter), mot = sprintf('%s (low-pass %g Hz)',mot,d.rpfilter); end
  nuis = [mot ', mean WM and CSF signal, linear trend, DCT high-pass 0.01 Hz'];
  if isfinite(d.censor), nuis = sprintf('%s, censoring of FD > %g mm (and the following volume)',nuis,d.censor); end
  if isfinite(d.lowpass), lp = sprintf('%g Hz (FFT)',d.lowpass); else, lp = 'none'; end
end
% =========================================================================
function s = denoisingText(level)
%denoisingText. Denoising of the preprocessing level (see denoisingFields)
%  to test whether existing results have another denoising.
  p = cat_io_dcm2bids_pp_anat('levelParameters',level); [nuis,lp] = denoisingFields(p.rsfmri); s = [nuis '; ' lp];
end
% =========================================================================
function s = resultDenoising(Pjson)
%resultDenoising. Denoising of the result Pjson (see denoisingText; the
%  denoising of the levels 1 to 4 for results without description).
  s = denoisingText(1);
  try
    J = cat_io_json(Pjson);
    if isfield(J,'method') && all(isfield(J.method,{'nuisance','lowpass'})), s = [J.method.nuisance '; ' J.method.lowpass]; end
  end
end
% =========================================================================
function [vdm,dc] = distortion(i,Pdbnii,Vjson,datatype,suffix,Vt,Yt,opts)
%distortion. Voxel displacement map of the BOLD scan i by SCOPE of the
%  spin-echo field maps of the session (fmap epi magnitude images) with
%  opposite phase-encoding direction along j, the same image size, and the
%  same total readout time, i.e. the pair with the most similar readout
%  time to the scan, then the pair that was acquired together (closest 
%  series numbers of the pair, e.g. AP and PA of the same pair and not of 
%  pairs acquired at different times of the session), and then the pair
%  closest to the scan (see scopeVDM in cat_io_dcm2bids_pp_anat).
  vdm = [];
  pe  = @(k) fieldValue(Vjson{k},'PhaseEncodingDirection','');
  trt = @(k) fieldValue(Vjson{k},'TotalReadoutTime',nan);
  snr = @(k) fieldValue(Vjson{k},'SeriesNumber',nan);
  dm  = @(k) reshape(fieldValue(Vjson{k},'Dimensions',nan(1,3)),1,[]);
  mag = @(k) ~any(ismember(upper(cellstr(fieldValue(Vjson{k},'ImageType',''))),{'P','PHASE'}));
  if ~any(strcmp(pe(i),{'j','j-'})), dc = 'none (phase-encoding axis not j)'; return; end
  fm  = find(strcmp(datatype,'fmap') & strcmp(suffix,'epi') & ~cellfun('isempty',Pdbnii));
  fm  = fm(arrayfun(mag,fm));
  neg = fm(arrayfun(@(k) strcmp(pe(k),'j-'),fm)); pos = fm(arrayfun(@(k) strcmp(pe(k),'j'),fm));
  best = []; cost = inf;
  for a = neg
    for c = pos
      dma = dm(a); dmc = dm(c);
      if ~isequal(dma(1:3),dmc(1:3)) || abs(trt(a) - trt(c)) > 0.01 * trt(a), continue; end
      cst = 1e4 * abs(trt(a) - trt(i)) / trt(i) + 100 * abs(snr(a) - snr(c)) + ...
        min(abs(snr(a) - snr(i)),abs(snr(c) - snr(i)));
      if cst < cost, best = [a c]; cost = cst; end
    end
  end
  if isempty(best), dc = 'none (no spin-echo field maps with opposite phase-encoding direction)'; return; end
  [vdm,dc] = cat_io_dcm2bids_pp_anat('scopeVDM',Pdbnii(best),{[] []},Vt,Yt,strcmp(pe(i),'j'), ...
    [trt(i) trt(best(1))],opts);
end
% =========================================================================
function [names,net,nets] = networks(name)
%networks. Parcel names of the Schaefer2018 atlas of CAT and their network
%  of the 7 networks of Yeo et al. 2011 (17 networks combined, TempPar as
%  part of the default mode network) as index net of the network names nets.
  C = regexp(fileread(spm_file(atlasFile(name),'ext','.csv')),'\r?\n','split');
  C = C(~cellfun('isempty',strtrim(C)));
  D = cellfun(@(l) strsplit(l,';'),C(2:end),'UniformOutput',false); D = vertcat(D{:});
  [~,so] = sort(str2double(D(:,1))); D = D(so,:);
  names = strtrim(D(:,2));
  n17   = regexp(D(:,3),'Networks_[LR]H_([A-Za-z]+)_','tokens','once');
  n17   = cellfun(@(x) x{1},n17,'UniformOutput',false);
  n7    = regexprep(n17,'(Cent|Peri|[ABC])$','');
  n7(strcmp(n7,'TempPar')) = {'Default'};
  nets  = {'Vis','SomMot','DorsAttn','SalVentAttn','Limbic','Cont','Default'};
  [~,net] = ismember(n7,nets);
end
% =========================================================================
function P = atlasFile(name)
%atlasFile. Atlas of CAT in MNI space (templates_MNI152NLin2009cAsym).
  P = fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym',[name '.nii']);
end
% =========================================================================
function v = fieldValue(S,fn,default)
%fieldValue. Field fn of the structure S (default if not available).
  if isstruct(S) && isfield(S,fn) && ~isempty(S.(fn)), v = S.(fn); else, v = default; end
end
% =========================================================================
function s = scanName(BIDSfile)
%scanName. BIDS name of a scan without subject and session.
  s = regexprep(spm_file(BIDSfile,'basename'),'^sub-[^_]+_(ses-[^_]+_)?','');
end

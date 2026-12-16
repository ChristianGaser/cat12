function varargout = cat_io_dcm2bids_report(action,varargin)
%cat_io_dcm2bids_report. Report tables of cat_io_dcm2bids.
%  The report tables are created from the BIDS directory and its
%  derivatives (i.e., they can be created again at any time and fit to the
%  exported data, besides the maps of the sample homogeneity that are used 
%  from the database if they were not exported, see opts.output) 
%  and contain only the BIDS labels of the subjects, i.e.,
%  they are for sharing and the evaluation by other software (e.g. R):
%    scans.<fmt>       one row per scan (BIDS image or sidecar) with the
%                      subject, session, site, age, sex, BIDS type, protocol
%                      test (closest protocol, status, PFM, PFR), quality
%                      measures and ratings (QC, coverage, phase-encoding
%                      reversal), orientation of the session, and main
%                      acquisition parameters
%    scans_<datatype>-<suffix>.<fmt>   the scans of one typical scan type
%                      (opts.scantypes) with type-specific results (e.g. the
%                      tissue volumes of the segmentation of anatomical scans)
%    sessions.<fmt>    one row per session (for the PI) with the combined
%                      ratings (protocol: worst PFR, quality: power mean of the best
%                      SQR of each scan type, orientation: SOR, worst coverage
%                      and reversal rating), the number of scans and ratings
%                      of the typical scan types, the tissue volumes of the
%                      best T1w scan (n/a if not available) with their 
%                      z-scores of the age/sex model of the sample and the 
%                      sample homogeneity of its mwc1 map (quartic mean 
%                      Z-score, see cat_io_dcm2bids_stats), and the DTI and
%                      rs-fMRI measures of the best DWI and BOLD scan (and
%                      of the mixed DTI of several DWI scans, see
%                      processMix of cat_io_dcm2bids_pp_dwi)
%    project.<fmt>     one row per dataset and site and for all sites of a
%                      dataset with the number of subjects, sessions, and
%                      scans, the demographics, median ratings, and the
%                      color of the site (site dictionary, see siteColors
%                      of cat_io_dcm2bids_protocols)
%  in <outdir>/<subdir>/<BIDSdir>-report/tables/<BIDSsubdir>/ with a JSON
%  file of each table with the description of its columns, where <fmt> is
%  opts.tableformat (csv or tsv) and missing values are n/a. The report
%  figure (see cat_io_dcm2bids_reportfig) shows the tables as diagrams.
%  The tables are also given as Excel file with one sheet per table and
%  colored ratings (<outdir>/<subdir>/<BIDSdir>-report/
%  report_<BIDSsubdir>.xlsx, see opts.reportxlsx and writeWorkbook).
%  The regional results of each session (see writeRegionTables) are in
%  <outdir>/<subdir>/<BIDSdir>-report/regions/<BIDSsubdir>/:
%    <sub>_<ses>_anat.<fmt>  tissue volumes of the lotter2025 regions 
%                            (segmentation of each anatomical scan)
%    <sub>_<ses>_dwi.<fmt>   FA and MD of the hcp1065 white-matter tracts
%    <sub>_<ses>_func.<fmt>  within-network connectivity of the 7 networks
%  with one row per scan and region and the JSON files anat.json, 
%  dwi.json, and func.json with the description of the columns.
%
%  varargout = cat_io_dcm2bids_report(action,varargin)
%
%  Actions (see the help of the local functions):
%    cat_io_dcm2bids_report('writeReportTables',Poutdir,job)
%
%  See also cat_io_dcm2bids, cat_io_dcm2bids_tables, cat_io_dcm2bids_stats,
%  cat_io_dcm2bids_reportfig.

  switch action
    case {'writeReportTables'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_report:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function writeReportTables(Poutdir,job)
%writeReportTables. Report tables of the BIDS directory of the job (with
%  its protocol subdirectories, see the help of this file). The tables are
%  created again in each run (the old tables are kept without scans).
  PBIDS   = fullfile(Poutdir,job.BIDSdir,job.BIDSsubdir);
  Preport = fullfile(Poutdir,[job.BIDSdir '-report'],'tables',job.BIDSsubdir);
  S = collectScans(PBIDS,cat_io_dcm2bids_helper('derivativeIndex',fullfile(Poutdir,'catDCM2BIDSdb')));
  if isempty(S), return; end
  Pold    = fullfile(Poutdir,[job.BIDSdir '-report'],sprintf('report_%s.%s',job.BIDSsubdir,job.opts.tableformat));
  if exist(Pold,'file'), delete(Pold); end % report table of older versions
  if exist(Preport,'dir'), rmdir(Preport,'s'); end
  fmt = job.opts.tableformat;

  % scans (all and the typical scan types)
  [cols,desc] = scanColumns('');
  X = writeReport(fullfile(Preport,['scans.' fmt]),S,cols,desc,fmt);
  [types,tnam] = scanTypes(job.opts);
  for ti = 1:numel(types)
    St = S(strcmp({S.type},types{ti}));
    if isempty(St), continue; end
    [cols,desc] = scanColumns(types{ti});
    X(end+1) = writeReport(fullfile(Preport,sprintf('scans_%s.%s',strrep(types{ti},'/','-'),fmt)),St,cols,desc,fmt); %#ok<AGROW>
  end

  % sessions and project
  E = sessionRecords(S,types,tnam);
  E = sessionStats(E);
  [cols,desc] = sessionColumns(types,tnam);
  X(end+1) = writeReport(fullfile(Preport,['sessions.' fmt]),E,cols,desc,fmt);
  Q = projectRecords(S,E,job.subdir,types,tnam);
  St = cat_io_dcm2bids_study('ofJob',job); Pdict = {St.sites}; % (site dictionary of the study directory)
  col = cat_io_dcm2bids_protocols('siteColors',Pdict,fullfile(Poutdir,'catDCM2BIDSdb'),{Q.site}); % (site dictionary)
  [Q.color] = col{:};
  [cols,desc] = projectColumns(types,tnam);
  X(end+1) = writeReport(fullfile(Preport,['project.' fmt]),Q,cols,desc,fmt);
  fprintf('  Report tables: %s\n',Preport);

  % Excel file of the tables (project, sessions, and scans) with the colors
  % of the sites as the report figure: the site dictionary, otherwise the
  % discrete colors of the (first) design in the order of the site labels
  % (see setupFigure of cat_io_dcm2bids_reportfig)
  mode  = 'fixed'; if isfield(job.opts,'reportxlsx'), mode = job.opts.reportxlsx; end
  sites = unique({E.site}); sites(cellfun('isempty',sites)) = [];
  scol  = containers.Map('KeyType','char','ValueType','char');
  try
    Pd  = cat_io_dcm2bids_reportfig('reportDesigns',job); 
    D   = cat_io_dcm2bids_reportfig('loadDesign',Pd{1});
    pal = cat_io_dcm2bids_reportfig('colormapOf',D.Discrete,max(1,numel(sites)));
    for si = 1:numel(sites), scol(sites{si}) = sprintf('%02X%02X%02X',round(255*pal(si,:))); end
  end %#ok<TRYNC> (without design: dictionary colors only)
  for qi = 1:numel(Q)
    if ischar(Q(qi).color) && ~isempty(regexp(Q(qi).color,'^#[0-9A-Fa-f]{6}$','once')), scol(Q(qi).site) = upper(Q(qi).color(2:end)); end
  end
  writeWorkbook(fullfile(Poutdir,[job.BIDSdir '-report'],sprintf('report_%s.xlsx',job.BIDSsubdir)), ...
    X([end end-1 1:end-2]),mode,scol);

  % regional results of each session
  writeRegionTables(fullfile(Poutdir,[job.BIDSdir '-report'],'regions',job.BIDSsubdir),S,fmt);
end
% =========================================================================
function S = collectScans(PBIDS,D)
%collectScans. Records of all raw scans (sidecars of the MRI datatypes) of
%  the BIDS directory PBIDS (with its protocol subdirectories) with the
%  data of the participants and sessions files, the sidecar, and the
%  derivatives (QC, segmentation, and session registration), where the
%  maps of the sample homogeneity that were not exported (see 
%  opts.output) are used from the database (derivatives index D,
%  see derivativeFile).
  S = struct([]);
  if ~exist(PBIDS,'dir'), return; end
  P = cat_vol_findfiles(PBIDS,'sub-*.json');
  fs = regexptranslate('escape',filesep);
  P = P( cellfun('isempty',regexp(P,[fs '(derivatives|matchfiles)' fs],'once')) );
  P = P( ~cellfun('isempty',regexp(P,[fs '(anat|func|dwi|fmap|perf)' fs 'sub-[^' fs ']+\.json$'],'once')) );
  P = P( cellfun('isempty',regexp(spm_file(P,'basename'),'_(events|physio|stim|beh|scans|sessions)$','once')) );
  cache = containers.Map('KeyType','char','ValueType','any');
  for fi = 1:numel(P)
    [pp,name] = fileparts(P{fi});
    si    = strfind(P{fi},[filesep 'sub-']);
    root  = P{fi}(1:si(1)-1);
    parts = strsplit(name,'_');
    sub   = parts{1};
    ses   = regexp(name,'_(ses-[^_]+)','tokens','once'); if isempty(ses), ses = ''; else, ses = ses{1}; end
    ent   = regexp(name,'_((?:dir|echo|inv|part|flip|mt|rec|ce)-[^_]+)','tokens');
    ent   = strjoin(cellfun(@(x) ['_' x{1}],ent,'UniformOutput',false),'');
    sx    = parts{end};
    dt    = spm_file(pp,'basename');
    tok   = regexp(name,'_(part-(?:phase|real|imag)|inv-\d+)(?=_)','tokens');
    type  = [dt '/' sx strjoin(cellfun(@(x) ['_' x{1}],tok,'UniformOutput',false),'')];
    acq   = regexp(name,'_acq-(\d+)','tokens','once'); if isempty(acq), acq = ''; else, acq = acq{1}; end
    droot = fullfile(cat_io_dcm2bids_helper('derivativesDir',root),sub,ses,dt);

    % participants and sessions (cached)
    P0 = readTSVcached(cache,fullfile(root,'participants.tsv'));
    Ps = readTSVcached(cache,fullfile(root,sub,[sub '_sessions.tsv']));
    J  = readJSON(P{fi});
    Q  = readJSON(fullfile(droot,['catDCM2BIDSqc_' name '.json']));
    G  = readJSON(fullfile(droot,['catDCM2BIDSsegus_' name '.json']));
    if isempty(ses), sesname = sub; else, sesname = [sub '_' ses]; end
    A  = readJSONcached(cache,fullfile(fileparts(droot),['catDCM2BIDSaffine_' sesname '.json']));

    r = struct();
    r.dataset = spm_file(root,'basename');
    r.participant_id = sub; r.session_id = ses;
    r.site  = tsvValue(Ps,'session_id',ses,'site');
    r.age   = tsvNumber(Ps,'session_id',ses,'age');
    if isnan(r.age), r.age = tsvNumber(P0,'participant_id',sub,'age'); end
    r.sex   = sexCode(tsvValue(P0,'participant_id',sub,'sex'));
    r.datatype = dt; r.suffix = sx; r.entities = regexprep(ent,'^_',''); r.type = type;
    r.filename = strrep(fullfile(sub,ses,dt,name),filesep,'/'); 
    r.series   = jsonNumber(Q,{'protocol','SeriesNumber'}); % series of the scan (acq: first series of the acquisition)
    if isnan(r.series), r.series = str2double(acq); end
    r.protocol_dicom  = jsonPath(Q,{'protocol','ProtocolName'},'');
    r.protocol        = jsonPath(Q,{'protocol','protocol'},'');
    r.protocol_status = jsonPath(Q,{'protocol','status'},'');
    dev = jsonPath(Q,{'protocol','deviations'},{}); 
    if ischar(dev) || iscellstr(dev), dev = cellstr(dev); else, dev = {}; end %#ok<ISCLSTR>
    r.protocol_deviations = strjoin(dev,'; '); 
    if isempty(dev) && ~isempty(r.protocol), r.protocol_deviations = 'none'; end
    r.PFM = jsonNumber(Q,{'qualitymeasures','PFM'}); r.PFR = jsonNumber(Q,{'qualityrating','PFR'});
    r.SQR = jsonNumber(Q,{'qualityrating','SQR'});
    for fn = {'BSM','WSM','ISR','NSR','RES'}
      r.(fn{1}) = jsonNumber(Q,{'qualityrating',fn{1}});
      r.([fn{1} '_value']) = jsonNumber(Q,{'qualitymeasures',fn{1}});
    end
    r.BBM = jsonNumber(Q,{'qualitymeasures','BBM'}); r.BBR = jsonNumber(Q,{'qualityrating','BBR'});
    r.Dice_scanner = jsonNumber(Q,{'alignment','Dice_scanner'}); % alignment with the anatomical scan (see scannerAlignment)
    r.repositioned = nan; if isfinite(r.Dice_scanner), r.repositioned = double(isfield(Q.alignment,'coreg')); end
    r.PRM = jsonNumber(Q,{'qualitymeasures','PRM'}); r.PRR = jsonNumber(Q,{'qualityrating','PRR'});
    for fn = {'OTM','ORM'}, r.(fn{1}) = jsonNumber(A,{'qualitymeasures',fn{1}}); end
    for fn = {'OTR','ORR','SOR'}, r.(fn{1}) = jsonNumber(A,{'qualityrating',fn{1}}); end
    r.manufacturer   = jsonPath(J,{'Manufacturer'},'');
    r.model          = jsonPath(J,{'ManufacturersModelName'},'');
    r.field_strength = jsonNumber(J,{'MagneticFieldStrength'});
    r.software       = jsonPath(J,{'SoftwareVersions'},'');
    r.TR = jsonNumber(J,{'RepetitionTime'}); r.TE = jsonNumber(J,{'EchoTime'});
    r.TI = jsonNumber(J,{'InversionTime'});  r.FA = jsonNumber(J,{'FlipAngle'});
    r.MB = jsonNumber(J,{'MultibandAccelerationFactor'});
    dim = [reshape(jsonPath(J,{'Dimensions'},[]),1,[]) nan(1,4)];
    vx  = [reshape(jsonPath(J,{'VoxelSize'},[]),1,[]) nan(1,3)];
    r.dim_x = dim(1); r.dim_y = dim(2); r.dim_z = dim(3); r.volumes = dim(4);
    if ~isnan(dim(1)) && isnan(dim(4)), r.volumes = 1; end
    r.vox_x = vx(1); r.vox_y = vx(2); r.vox_z = vx(3);
    % segmentation (anatomical scans)
    r.TIV  = jsonNumber(G,{'TIV'});   r.GMV  = jsonNumber(G,{'aGMV'});
    r.WMV  = jsonNumber(G,{'aWMV'});  r.CSFV = jsonNumber(G,{'aCSFV'});
    r.rGMV = jsonNumber(G,{'rGMV'});  r.rWMV = jsonNumber(G,{'rWMV'}); r.rCSFV = jsonNumber(G,{'rCSFV'});
    r.NCR  = jsonNumber(G,{'qc','NCR'}); r.TPMll = jsonNumber(G,{'qc','TPMll'});
    % DTI and rs-fMRI measures (see cat_io_dcm2bids_pp_dwi and cat_io_dcm2bids_pp_rsfmri)
    Jd = readJSON(fullfile(droot,['catDCM2BIDSdwi_' name '.json']));
    for fn = {'FA_WM','MD_WM','AD_WM','RD_WM','MD_WM_peakwidth','MD_brain'}, r.(fn{1}) = jsonNumber(Jd,{'global',fn{1}}); end
    r.DWI_outliers = jsonNumber(Jd,{'qc','outlier_volumes'});
    % mixed DTI of the DWI scans of the session (result of the scan with the
    % most DTI volumes, see processMix of cat_io_dcm2bids_pp_dwi, not columns)
    Jm = readJSON(fullfile(droot,['catDCM2BIDSdwimix_' name '.json']));
    r.mix = struct('n',0,'FA_WM',nan,'MD_WM',nan,'MD_WM_peakwidth',nan,'PwFA','');
    if isfield(Jm,'global')
      r.mix.n = 1 + numel(jsonPath(Jm,{'method','mix','further'},[]));
      for fn = {'FA_WM','MD_WM','MD_WM_peakwidth'}, r.mix.(fn{1}) = jsonNumber(Jm,{'global',fn{1}}); end
      for ext = {'.nii.gz','.nii'}
        if isempty(r.mix.PwFA), r.mix.PwFA = derivativeFile(D,fullfile(droot,['catDCM2BIDSdwimix_wFA_' name ext{1}])); end
      end
    end
    Jr = readJSON(fullfile(droot,['catDCM2BIDSrsfmri_' name '.json']));
    for fn = {'FD_mean','FD_max','FD_pct05','DVARS','tSNR'}, r.(fn{1}) = jsonNumber(Jr,{'qc',fn{1}}); end
    for fn = {'FDR','TNR'}, r.(fn{1}) = jsonNumber(Q,{'qualityrating',fn{1}}); end % (ratings of FD_mean and 1/tSNR in the QC JSON)
    r.GCOR = jsonNumber(Jr,{'connectivity','GCOR'}); r.segregation = jsonNumber(Jr,{'connectivity','segregation'});
    r.FC_within = jsonNumber(Jr,{'connectivity','within'}); r.FC_between = jsonNumber(Jr,{'connectivity','between'});
    r.pplevel = max([jsonNumber(Jd,{'method','level'}) jsonNumber(Jr,{'method','level'})]); % (NaN without)
    r.T1w_other = max([jsonNumber(Jd,{'method','T1w_other_session'}) jsonNumber(Jr,{'method','T1w_other_session'})]); % (T1w of another session)
    r.Dice_T1w  = max(cellfun(@(c) max([jsonNumber(Jd,c) jsonNumber(Jr,c)]), ...
      {{'method','coregistration','Dice'},{'method','coregistration','Dice_scanner'},{'method','coregistration','Dice_nonlinear'}})); % (best alignment)
    % regional results (region tables, not columns)
    r.regional_anat = jsonPath(G,{'regional'},struct());
    r.regional_dwi  = jsonPath(Jd,{'regional'},struct());
    r.regional_func = jsonPath(Jr,{'connectivity','network'},struct());
    % normalized GM map, normalized FA map, and connectivity matrix (sample
    % homogeneity, not columns)
    r.Pmwc1 = ''; r.PwFA = ''; r.Pconn = '';
    for ext = {'.nii.gz','.nii'}
      if isempty(r.Pmwc1), r.Pmwc1 = derivativeFile(D,fullfile(droot,['mwc1' name ext{1}])); end
      if isempty(r.PwFA),  r.PwFA  = derivativeFile(D,fullfile(droot,['catDCM2BIDSdwi_wFA_' name ext{1}])); end
    end
    r.Pconn = derivativeFile(D,fullfile(droot,['catDCM2BIDSrsfmri_conn_' name '.tsv']));
    if isempty(S), S = r; else, S(end+1) = r; end %#ok<AGROW>
  end
end
% =========================================================================
function P = derivativeFile(D,P)
%derivativeFile. Existing BIDS derivative P, otherwise its database file 
%  of the derivatives index D (not exported for opts.output 2 and 4, see
%  registerDerivative in cat_io_dcm2bids_helper), otherwise ''.
  if exist(P,'file'), return; end
  if isKey(D,P), P = D(P); else, P = ''; end
end
% =========================================================================
function writeRegionTables(Preg,S,fmt)
%writeRegionTables. Tables of the regional results of the scans S of each
%  session in the directory Preg (created again in each run, one 
%  subdirectory per dataset for several datasets): tissue volumes of the
%  lotter2025 regions (anat), FA and MD of the hcp1065 white-matter 
%  tracts (dwi), and the within-network connectivity of the 7 networks 
%  (func), with one row per scan and region (see the JSON files of the
%  columns, i.e. anat.json, dwi.json, and func.json). 
  if exist(Preg,'dir'), rmdir(Preg,'s'); end
  types = {
    'anat', 'regional_anat', {'scan','region','name','Vgm','Vwm','Vcsf'}, ...
      {'scan of the session (BIDS name without subject and session)', ...
       ['region of the lotter2025 atlas of CAT (FreeSurfer Desikan-Killiany and aseg labels of the MNI template, ' ...
        'l/r/b for left/right/both hemispheres and the abbreviation of the region)'],'name of the region', ...
       'gray matter volume in ml (native space, CAT-SPM-PVM segmentation, n/a for regions without this tissue)', ...
       'white matter volume in ml','cerebrospinal fluid volume in ml'}
    'dwi',  'regional_dwi',  {'scan','region','name','FA','MD','voxels'}, ...
      {'scan of the session (BIDS name without subject and session)', ...
       'white-matter tract of the hcp1065 atlas of CAT (Yeh 2022, l/r/b for left/right/both hemispheres)','name of the tract', ...
       'median fractional anisotropy in the white matter of the region (T1w segmentation)', ...
       'median mean diffusivity in mm2/s','number of voxels'}
    'func', 'regional_func', {'scan','network','FC_within'}, ...
      {'scan of the session (BIDS name without subject and session)', ...
       'network of Yeo et al. 2011 (7 networks of the Schaefer2018 parcels of CAT)', ...
       'mean within-network connectivity of the parcels (Fisher z)'}
    };
  tract = atlasNames('hcp1065'); region = atlasNames('lotter2025_aparc');
  multi = numel(unique({S.dataset})) > 1; 
  key = strcat({S.dataset},'|',{S.participant_id},'|',{S.session_id}); 
  for k = unique(key)
    Ss = S(strcmp(key,k{1}));
    if isempty(Ss(1).session_id), name = Ss(1).participant_id; else, name = [Ss(1).participant_id '_' Ss(1).session_id]; end
    if multi, Pd = fullfile(Preg,Ss(1).dataset); else, Pd = Preg; end
    for ti = 1:size(types,1)
      T = types{ti,3};
      for si = 1:numel(Ss)
        R = Ss(si).(types{ti,2}); 
        if ~isstruct(R) || isempty(fieldnames(R)), continue; end
        scan = regexprep(spm_file(Ss(si).filename,'basename'),'^sub-[^_]+_(ses-[^_]+_)?','');
        for fn = fieldnames(R)'
          v = R.(fn{1}); 
          switch types{ti,1}
            case 'anat', T(end+1,:) = {scan,fn{1},regionName(region,v,'ROIid'),field(v,'Vgm'),field(v,'Vwm'),field(v,'Vcsf')}; %#ok<AGROW>
            case 'dwi',  T(end+1,:) = {scan,fn{1},regionName(tract,fn{1},'ROIabbr'),field(v,'FA'),field(v,'MD'),field(v,'voxels')}; %#ok<AGROW>
            case 'func', T(end+1,:) = {scan,fn{1},v}; %#ok<AGROW>
          end
        end
      end
      if size(T,1) > 1
        cat_io_dcm2bids_helper('writeTable',fullfile(Pd,sprintf('%s_%s.%s',name,types{ti,1},fmt)),T,fmt);
        if ~exist(fullfile(Pd,[types{ti,1} '.json']),'file')
          cat_io_dcm2bids_helper('writeJSON',fullfile(Pd,[types{ti,1} '.json']), ...
            cell2struct(cellfun(@(d) struct('Description',d),types{ti,4},'UniformOutput',false),types{ti,3},2)); 
        end
      end
    end
  end
  if exist(Preg,'dir'), fprintf('  Region tables: %s\n',Preg); end
end
% =========================================================================
function A = atlasNames(name)
%atlasNames. ROIid, ROIabbr (if available), and ROIname of a CAT atlas.
  P = fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym',[name '.csv']);
  C = regexp(fileread(P),'\r?\n','split'); C = C(~cellfun('isempty',strtrim(C)));
  C = cellfun(@(l) strsplit(l,';'),C,'UniformOutput',false); hdr = C{1}; C = vertcat(C{2:end});
  A.ROIid   = str2double(C(:,strcmp(hdr,'ROIid')));
  A.ROIname = strtrim(C(:,strcmp(hdr,'ROIname')));
  if any(strcmp(hdr,'ROIabbr')), A.ROIabbr = strtrim(C(:,strcmp(hdr,'ROIabbr'))); end
end
% =========================================================================
function n = regionName(A,v,by)
%regionName. Name of a region of the atlas names A by its ROIid (the field
%  ROIid of the record v) or its ROIabbr (v).
  n = ''; i = [];
  if strcmp(by,'ROIid') && isstruct(v) && isfield(v,'ROIid')
    i = find(A.ROIid == v.ROIid,1);
  elseif strcmp(by,'ROIabbr') && isfield(A,'ROIabbr')
    i = find(strcmp(A.ROIabbr,v),1);
  end
  if ~isempty(i), n = A.ROIname{i}; end
end
% =========================================================================
function x = field(v,fn)
%field. Numeric field fn of the record v (NaN if not available).
  if isstruct(v) && isfield(v,fn) && isnumeric(v.(fn)) && ~isempty(v.(fn)), x = double(v.(fn)); else, x = nan; end
end
% =========================================================================
function E = sessionRecords(S,types,tnam)
%sessionRecords. Records of the sessions (PI table) of the scan records S
%  with the combined ratings and the typical scan types.
  key = strcat({S.dataset},'|',{S.participant_id},'|',{S.session_id});
  [ukey,~,ki] = unique(key,'stable');
  E = struct([]);
  for ui = 1:numel(ukey)
    Sk = S(ki==ui);
    e  = struct('dataset',Sk(1).dataset,'participant_id',Sk(1).participant_id, ...
      'session_id',Sk(1).session_id,'site',Sk(1).site,'age',Sk(1).age,'sex',Sk(1).sex, ...
      'scans',numel(Sk));
    % combined ratings: worst protocol fit, power mean of the best quality of each
    % scan type, session orientation, worst coverage and reversal
    e.PFR = maxValue([Sk.PFR]);
    [ut,~,ti] = unique({Sk.type}); best = nan(1,numel(ut));
    for uj = 1:numel(ut), best(uj) = minValue([Sk(ti==uj).SQR]); end
    best = best(~isnan(best));
    e.SQR = cat_io_dcm2bids_helper('ratingMean',best); % (NaN without rating)
    e.SOR = minValue([Sk.SOR]);
    e.BBR = maxValue([Sk.BBR]);
    e.PRR = maxValue([Sk.PRR]);
    e.T1w_other = maxValue([Sk.T1w_other]); % (DTI or rs-fMRI with the T1w of another session)
    for tj = 1:numel(types)
      St = Sk(strcmp({Sk.type},types{tj}));
      e.([tnam{tj} '_n'])   = numel(St);
      e.([tnam{tj} '_SQR']) = minValue([St.SQR]);
      e.([tnam{tj} '_PFR']) = maxValue([St.PFR]);
    end
    % tissue volumes of the best T1w scan with segmentation
    St = Sk(strcmp({Sk.type},'anat/T1w') & ~isnan([Sk.TIV]));
    if ~isempty(St)
      sqr = [St.SQR]; sqr(isnan(sqr)) = inf; [~,bi] = min(sqr); St = St(bi);
    end
    for fn = {'TIV','GMV','WMV','CSFV','rGMV','rWMV','rCSFV'}
      if isempty(St), e.(['T1w_' fn{1}]) = nan; else, e.(['T1w_' fn{1}]) = St.(fn{1}); end
    end
    if isempty(St), e.Pmwc1 = ''; else, e.Pmwc1 = St.Pmwc1; end
    % DTI and rs-fMRI measures of the best DWI and BOLD scan (with these 
    % measures) with the normalized FA map and the connectivity matrix
    e.PwFA = ''; e.Pconn = '';
    for tf = {{'dwi/dwi','dwi',{'FA_WM','MD_WM','MD_WM_peakwidth'},'PwFA'},{'func/bold','bold',{'FD_mean','tSNR','GCOR','segregation'},'Pconn'}}
      St = Sk(strcmp({Sk.type},tf{1}{1}) & ~isnan([Sk.(tf{1}{3}{1})]));
      if ~isempty(St)
        sqr = [St.SQR]; sqr(isnan(sqr)) = inf; [~,bi] = min(sqr); St = St(bi); e.(tf{1}{4}) = St.(tf{1}{4});
      end
      for fn = tf{1}{3}
        if isempty(St), e.([tf{1}{2} '_' fn{1}]) = nan; else, e.([tf{1}{2} '_' fn{1}]) = St.(fn{1}); end
      end
    end
    % mixed DTI of the DWI scans of the session (see processMix of 
    % cat_io_dcm2bids_pp_dwi) as further columns, i.e. the measures of the
    % best DWI scan stay comparable for sessions without further DWI scans
    % (the mixed DTI depends on the b-values of the protocols)
    e.dwi_mix_scans = 0; e.dwi_mix_FA_WM = nan; e.dwi_mix_MD_WM = nan;
    Sm = Sk(arrayfun(@(s) isstruct(s.mix) && s.mix.n > 1 && isfinite(s.mix.FA_WM),Sk));
    if ~isempty(Sm), e.dwi_mix_scans = Sm(1).mix.n; e.dwi_mix_FA_WM = Sm(1).mix.FA_WM; e.dwi_mix_MD_WM = Sm(1).mix.MD_WM; end
    if isempty(E), E = e; else, E(end+1) = e; end %#ok<AGROW>
  end
end
% =========================================================================
function E = sessionStats(E)
%sessionStats. Statistics of the sessions (see cat_io_dcm2bids_stats): 
%  z-scores of the robust age/sex model of the sample of the TIV and the 
%  relative tissue volumes of the best T1w scan, of the white matter FA of
%  the best DWI scan, and of the system segregation of the best BOLD scan,
%  and the sample homogeneity (quartic mean Z-score, corrected for age and
%  sex) of the mwc1 map, of the normalized FA map (wFA), and of the 
%  connectivity matrix (Fisher z of the connections).
  fn = {'T1w_TIV','T1w_rGMV','T1w_rWMV','T1w_rCSFV','dwi_FA_WM','bold_segregation'};
  Y  = cell2mat(cellfun(@(f) reshape([E.(f)],[],1),fn,'UniformOutput',false));
  z  = cat_io_dcm2bids_stats('volumeModel',Y,[E.age],{E.sex});
  qmz = cat_io_dcm2bids_stats('homogeneity',{E.Pmwc1},[E.T1w_TIV],[E.age],{E.sex});
  qfa = cat_io_dcm2bids_stats('homogeneity',{E.PwFA},[],[E.age],{E.sex});
  qfc = cat_io_dcm2bids_stats('vectorHomogeneity',connVectors({E.Pconn}),[E.age],{E.sex});
  for ei = 1:numel(E)
    for fi = 1:numel(fn), E(ei).([fn{fi} '_z']) = z(ei,fi); end
    E(ei).T1w_QMZ = qmz(ei); E(ei).dwi_QMZ = qfa(ei); E(ei).bold_QMZ = qfc(ei);
  end
end
% =========================================================================
function X = connVectors(P)
%connVectors. Connections (upper triangle, Fisher z) of the connectivity
%  matrices P (cell of tables of cat_io_dcm2bids_pp_rsfmri, '' if not 
%  available) as rows of X (NaN for missing matrices or other sizes than 
%  the first one).
  X = []; m = 0;
  for i = 1:numel(P)
    x = [];
    if ~isempty(P{i}) && exist(P{i},'file')
      try
        C = readcell(P{i},'FileType','text','Delimiter','\t'); C = C(2:end,2:end);
        C(~cellfun(@(v) isnumeric(v) && isscalar(v),C)) = {nan}; R = cell2mat(C);
        if size(R,1) == size(R,2), x = R(triu(true(size(R)),1))'; end
      end
    end
    if m == 0 && ~isempty(x), m = numel(x); X = nan(numel(P),m); end
    if m > 0 && numel(x) == m, X(i,:) = x; end
  end
  if m == 0, X = nan(numel(P),1); end
end
% =========================================================================
function Q = projectRecords(S,E,project,types,tnam)
%projectRecords. Records of the project table: one row per dataset and
%  site and one for all sites of each dataset.
  Q = struct([]);
  [uds,~,di] = unique({E.dataset},'stable');
  for dj = 1:numel(uds)
    Ed = E(di==dj); Sd = S(strcmp({S.dataset},uds{dj}));
    sites = unique({Ed.site},'stable');
    if numel(sites) > 1, sites = [sites {'all'}]; end %#ok<AGROW>
    for sj = 1:numel(sites)
      if strcmp(sites{sj},'all'), Es = Ed; Ss = Sd;
      else, Es = Ed(strcmp({Ed.site},sites{sj})); Ss = Sd(strcmp({Sd.site},sites{sj}));
      end
      [usub,ui] = unique({Es.participant_id});
      q = struct('project',project,'dataset',uds{dj},'site',sites{sj}, ...
        'subjects',numel(usub),'sessions',numel(Es),'sessions_per_subject',numel(Es)/numel(usub), ...
        'scans',numel(Ss),'scans_per_session',numel(Ss)/numel(Es));
      for tj = 1:numel(types)
        q.([tnam{tj} '_per_subject']) = sum(strcmp({Ss.type},types{tj})) / numel(usub);
      end
      age = [Es(ui).age];
      sex = {Es(ui).sex}; sex = sex(~cellfun('isempty',sex)); % subjects with known sex
      if isempty(sex), q.males = nan; else, q.males = 100 * mean(strcmpi(sex,'M')); end
      q.age_mean = mean(age,'omitnan'); q.age_std = std(age,'omitnan');
      if sum(~isnan(age)) < 2, q.age_std = nan; end
      q.age_min  = minValue(age); q.age_max = maxValue(age);
      q.SQR = median([Es.SQR],'omitnan'); q.PFR = median([Es.PFR],'omitnan'); q.SOR = median([Es.SOR],'omitnan');
      st = {Ss.protocol_status}; st = st(~cellfun('isempty',st));
      if isempty(st), q.PCP = nan; else, q.PCP = 100 * mean(strcmp(st,'conform')); end
      if isempty(Q), Q = q; else, Q(end+1) = q; end %#ok<AGROW>
    end
  end
end
% =========================================================================
function [cols,desc] = scanColumns(type)
%scanColumns. Columns of the scan tables with their description (with the
%  tissue volumes of the segmentation for anat, DTI measures for dwi, and
%  rs-fMRI measures for func types, '' for the table of all scans).
  C = {
    'participant_id'      'BIDS label of the subject'
    'session_id'          'BIDS label of the session'
    'dataset'             'BIDS (protocol) directory of the scan'
    'site'                'site (abbreviation of the site dictionary)'
    'age'                 'age at the session in years'
    'sex'                 'sex of the participant (M, F, O)'
    'datatype'            'BIDS datatype (anat, func, dwi, fmap, perf)'
    'suffix'              'BIDS suffix'
    'entities'            'further BIDS entities besides sub, ses, task, and acq (e.g. dir-AP_part-phase)'
    'type'                'scan type (datatype/suffix with image part and inversion, as the render groups)'
    'filename'            'BIDS file of the scan (relative to the dataset, without extension)'
    'series'              'DICOM series number (otherwise of the acq entity, i.e. of the first series of the acquisition)'
    'protocol_dicom'      'DICOM protocol name'
    'protocol'            'closest protocol of the protocol test'
    'protocol_status'     'protocol status: conform, semiconform, or nonconform'
    'PFM'                 'protocol fit measure: weighted number of deviations from the closest protocol'
    'PFR'                 'protocol fit rating (marks 0.5-10.5, conform < 1.5, nonconform > 4.5)'
    'protocol_deviations' 'deviations from the closest protocol: field: scan value (protocol value)'
    'SQR'                 'overall quality rating of the scan (marks 0.5-10.5, power mean of the QC ratings)'
    'BSM'                 'rating of the between scan motion (marks)'
    'WSM'                 'rating of the within scan (slice) motion (marks)'
    'ISR'                 'rating of the inhomogeneity to signal ratio (marks)'
    'NSR'                 'rating of the noise to signal ratio (marks)'
    'RES'                 'rating of the resolution (marks)'
    'BSM_value'           'between scan motion (average correction of the realignment)'
    'WSM_value'           'within scan (slice) motion'
    'ISR_value'           'inhomogeneity to signal ratio'
    'NSR_value'           'noise to signal ratio'
    'RES_value'           'RMS of the voxel size in mm'
    'BBM'                 'missing brain coverage in percent of the expected coverage'
    'BBR'                 'rating of the brain coverage (marks)'
    'Dice_scanner'        'Dice of the brain masks of the scan and of the anatomical scan of the session in the scanner space (alignment test, non-anatomical scans)'
    'repositioned'        'scan not aligned with the anatomical scan of the session (e.g. repositioning of the subject), i.e. coverage and renderings by coregistration (1)'
    'PRM'                 'correlation with the scan of opposite phase-encoding direction (high values: not reversed)'
    'PRR'                 'rating of the phase-encoding reversal (marks)'
    'OTM'                 'session orientation: RMSE of the origin offset to MNI in mm'
    'ORM'                 'session orientation: RMSE of the rotation to MNI in degree'
    'OTR'                 'rating of the origin offset of the session (marks)'
    'ORR'                 'rating of the rotation of the session (marks)'
    'SOR'                 'session orientation rating (marks)'
    'manufacturer'        'scanner manufacturer'
    'model'               'scanner model'
    'field_strength'      'magnetic field strength in Tesla'
    'software'            'scanner software version'
    'TR'                  'repetition time in seconds'
    'TE'                  'echo time in seconds'
    'TI'                  'inversion time in seconds'
    'FA'                  'flip angle in degree'
    'MB'                  'multiband acceleration factor'
    'dim_x'               'image matrix (x)'
    'dim_y'               'image matrix (y)'
    'dim_z'               'image matrix (z)'
    'volumes'             'number of volumes'
    'vox_x'               'voxel size (x) in mm'
    'vox_y'               'voxel size (y) in mm'
    'vox_z'               'voxel size (z) in mm'
    };
  if strncmp(type,'anat/',5)
    C = [C; {
      'TIV'    'total intracranial volume in ml (CAT-SPM-PVM segmentation)'
      'GMV'    'gray matter volume in ml'
      'WMV'    'white matter volume in ml'
      'CSFV'   'cerebrospinal fluid volume in ml'
      'rGMV'   'relative gray matter volume (GMV/TIV)'
      'rWMV'   'relative white matter volume (WMV/TIV)'
      'rCSFV'  'relative cerebrospinal fluid volume (CSFV/TIV)'
      'NCR'    'noise to contrast ratio of the segmentation'
      'TPMll'  'log-likelihood of the segmentation'
      }];
  end
  if strncmp(type,'dwi/',4)
    C = [C; {
      'FA_WM'           'median fractional anisotropy in the white matter (DTI, see cat_io_dcm2bids_pp_dwi)'
      'MD_WM'           'median mean diffusivity in the white matter in mm2/s'
      'AD_WM'           'median axial diffusivity in the white matter in mm2/s'
      'RD_WM'           'median radial diffusivity in the white matter in mm2/s'
      'MD_WM_peakwidth' 'peak width of the MD in the white matter (95th - 5th percentile, similar to PSMD) in mm2/s'
      'MD_brain'        'median mean diffusivity of the brain in mm2/s'
      'DWI_outliers'    'number of outlier volumes of the tensor fit (residual above 3 SD)'
      'pplevel'         'preprocessing level (see levelParameters in cat_io_dcm2bids_pp_anat)'
      'T1w_other'       '1 if the coregistration, masks, and atlases used the T1w of another session (session without anatomical scan)'
      'Dice_T1w'        'overlap (Dice) of the brain masks of the scan and the T1w after the coregistration (best alignment, warning below 0.8)'
      }];
  end
  if strncmp(type,'func/',5)
    C = [C; {
      'FD_mean'     'mean framewise displacement in mm (Power et al. 2012, see cat_io_dcm2bids_pp_rsfmri)'
      'FD_max'      'maximum framewise displacement in mm'
      'FD_pct05'    'percentage of volumes with a framewise displacement above 0.5 mm'
      'DVARS'       'median signal change between volumes (RMS) in percent of the mean signal'
      'tSNR'        'temporal signal-to-noise ratio (median of the gray matter)'
      'FDR'         'rating of the mean framewise displacement (marks, not part of the SQR)'
      'TNR'         'rating of the temporal noise 1/tSNR (marks, not part of the SQR)'
      'GCOR'        'global correlation of the gray matter (Saad et al. 2013)'
      'FC_within'   'mean within-network connectivity (Fisher z, 7 networks of the Schaefer2018 100 parcels)'
      'FC_between'  'mean between-network connectivity (Fisher z)'
      'segregation' 'system segregation: (within - between) / within (Chan et al. 2014)'
      'pplevel'     'preprocessing level (see levelParameters in cat_io_dcm2bids_pp_anat)'
      'T1w_other'   '1 if the coregistration, masks, and atlases used the T1w of another session (session without anatomical scan)'
      'Dice_T1w'    'overlap (Dice) of the brain masks of the scan and the T1w after the coregistration (best alignment, warning below 0.8)'
      }];
  end
  cols = C(:,1)'; desc = C(:,2)';
end
% =========================================================================
function [cols,desc] = sessionColumns(types,tnam)
%sessionColumns. Columns of the session table with their description.
  C = {
    'participant_id' 'BIDS label of the subject'
    'session_id'     'BIDS label of the session'
    'dataset'        'BIDS (protocol) directory'
    'site'           'site (abbreviation of the site dictionary)'
    'age'            'age at the session in years'
    'sex'            'sex of the participant (M, F, O)'
    'scans'          'number of scans of the session'
    'PFR'            'combined protocol fit rating: worst PFR of the scans (marks 0.5-10.5)'
    'SQR'            'combined quality rating: power mean of the best SQR of each scan type (marks)'
    'SOR'            'session orientation rating (marks)'
    'BBR'            'worst brain coverage rating of the scans (marks)'
    'PRR'            'worst phase-encoding reversal rating of the scans (marks)'
    'T1w_other'      '1 if the DTI or rs-fMRI of the session used the T1w of another session (session without anatomical scan)'
    };
  for ti = 1:numel(types)
    C = [C; {
      [tnam{ti} '_n']   sprintf('number of %s scans',types{ti})
      [tnam{ti} '_SQR'] sprintf('best quality rating SQR of the %s scans (marks)',types{ti})
      [tnam{ti} '_PFR'] sprintf('worst protocol fit rating PFR of the %s scans (marks)',types{ti})
      }]; %#ok<AGROW>
  end
  C = [C; {
    'T1w_TIV'   'total intracranial volume in ml (segmentation of the best T1w scan)'
    'T1w_GMV'   'gray matter volume in ml (best T1w scan)'
    'T1w_WMV'   'white matter volume in ml (best T1w scan)'
    'T1w_CSFV'  'cerebrospinal fluid volume in ml (best T1w scan)'
    'T1w_rGMV'  'relative gray matter volume (best T1w scan)'
    'T1w_rWMV'  'relative white matter volume (best T1w scan)'
    'T1w_rCSFV' 'relative cerebrospinal fluid volume (best T1w scan)'
    'T1w_TIV_z'   'z-score of the TIV of the robust age/sex model of the sample (see cat_io_dcm2bids_stats)'
    'T1w_rGMV_z'  'z-score of the relative gray matter volume of the robust age/sex model of the sample'
    'T1w_rWMV_z'  'z-score of the relative white matter volume of the robust age/sex model of the sample'
    'T1w_rCSFV_z' 'z-score of the relative cerebrospinal fluid volume of the robust age/sex model of the sample'
    'T1w_QMZ'     'sample homogeneity of the mwc1 map: quartic mean Z-score (high values: atypical map)'
    'dwi_FA_WM'           'median white matter FA of the best DWI scan (see cat_io_dcm2bids_pp_dwi)'
    'dwi_MD_WM'           'median white matter MD of the best DWI scan in mm2/s'
    'dwi_MD_WM_peakwidth' 'peak width of the white matter MD of the best DWI scan in mm2/s'
    'dwi_mix_scans'       'number of DWI scans of the mixed DTI of the session (0: none, see processMix of cat_io_dcm2bids_pp_dwi)'
    'dwi_mix_FA_WM'       'median white matter FA of the mixed DTI (depends on the b-values of the protocols)'
    'dwi_mix_MD_WM'       'median white matter MD of the mixed DTI in mm2/s'
    'dwi_FA_WM_z'         'z-score of the white matter FA of the robust age/sex model of the sample'
    'dwi_QMZ'             'sample homogeneity of the normalized FA map (wFA): quartic mean Z-score (high values: atypical map)'
    'bold_FD_mean'        'mean framewise displacement of the best BOLD scan in mm (see cat_io_dcm2bids_pp_rsfmri)'
    'bold_tSNR'           'temporal signal-to-noise ratio of the best BOLD scan'
    'bold_GCOR'           'global correlation of the best BOLD scan'
    'bold_segregation'    'system segregation of the best BOLD scan'
    'bold_segregation_z'  'z-score of the system segregation of the robust age/sex model of the sample'
    'bold_QMZ'            'sample homogeneity of the connectivity matrix: quartic mean Z-score of the connections (high values: atypical connectivity)'
    }];
  cols = C(:,1)'; desc = C(:,2)';
end
% =========================================================================
function [cols,desc] = projectColumns(types,tnam)
%projectColumns. Columns of the project table with their description.
  C = {
    'project'              'project (output subdirectory)'
    'dataset'              'BIDS (protocol) directory'
    'site'                 'site (abbreviation of the site dictionary, all - all sites of the dataset)'
    'subjects'             'number of subjects'
    'sessions'             'number of sessions'
    'sessions_per_subject' 'average number of sessions per subject'
    'scans'                'number of scans'
    'scans_per_session'    'average number of scans per session'
    };
  for ti = 1:numel(types)
    C = [C; {[tnam{ti} '_per_subject'] sprintf('average number of %s scans per subject',types{ti})}]; %#ok<AGROW>
  end
  C = [C; {
    'males'    'percentage of male subjects (of the subjects with known sex)'
    'age_mean' 'mean age in years (first session of each subject)'
    'age_std'  'standard deviation of the age in years'
    'age_min'  'minimum age in years'
    'age_max'  'maximum age in years'
    'SQR'      'median combined quality rating of the sessions (marks)'
    'PFR'      'median combined protocol fit rating of the sessions (marks)'
    'SOR'      'median session orientation rating (marks)'
    'PCP'      'protocol conformity percentage (PCP): percentage of protocol conform scans'
    'color'    ['color of the site (RGB hex) of the site dictionary (Color of the scanner or of its city, scanners ' ...
                'with the same color differ in brightness, n/a if not defined), see siteColors of cat_io_dcm2bids_protocols']
    }];
  cols = C(:,1)'; desc = C(:,2)';
end
% =========================================================================
function X = writeReport(Ptable,R,cols,desc,fmt)
%writeReport. Write the records R with the columns cols as table and the
%  description of the columns as JSON file (BIDS style, with the rating
%  scale of the marks). The table X (name, data, and the columns of the
%  ratings) is the sheet of the Excel file (see writeWorkbook).
  T = cols;
  for ri = 1:numel(R)
    T(end+1,:) = cellfun(@(c) R(ri).(c),cols,'UniformOutput',false); %#ok<AGROW>
  end
  cat_io_dcm2bids_helper('writeTable',Ptable,T,fmt);
  D = struct();
  for ci = 1:numel(cols)
    D.(cols{ci}) = struct('Description',desc{ci});
  end
  D.RatingScale = ['Ratings are school marks from 0.5 (best) to 10.5 (worst), i.e. 1 very good, ' ...
    '2 good, 3 satisfactory, 4 sufficient, 5 critical, 6 unacceptable. Missing values are n/a.'];
  cat_io_dcm2bids_helper('writeJSON',spm_file(Ptable,'ext','.json'),D);
  X = struct('name',spm_file(Ptable,'basename'),'data',{T},'marks',{cols(contains(desc,'(marks'))});
end
% =========================================================================
function writeWorkbook(P,X,mode,scol)
%writeWorkbook. Excel file P of the report tables X (one sheet per table,
%  see writeReport and cat_io_xls) with the colors of the ratings as in the
%  report figure (mode 'fixed', see opts.reportxlsx) or as color scale
%  (mode 'scale', conditional formatting, e.g. of Google Sheets), the
%  colors of the protocol status and of the sites (color column of the
%  project table), empty cells for missing values, and a last sheet with
%  the abbreviations of the tables and renderings (see abbreviations;
%  mode 'none' - no file). The columns alternate white and 5% gray, the
%  header and the first columns (project 3, sessions and scans 2: subject
%  and session) are bold, 10% gray, and frozen, the rows alternate white
%  and 5% gray, numbers have 3 significant digits (ages one decimal), and
%  further columns have light colors (see sheetColors): the sites (light
%  colors of the sites scol, map of the site label to RGB hex, see 
%  writeReportTables; color column of the project table: full color), the
%  sex, and the protocol status with its deviations (text colors).
  if exist(P,'file'), delete(P); end
  if ~ismember(mode,{'fixed','scale'}), return; end
  if nargin < 4, scol = containers.Map('KeyType','char','ValueType','char'); end
  stat = {'conform','semiconform','nonconform'; 1,3,5.5};      % ratings of the status colors (as the report figure)
  mc   = min(1,max(0,cat_io_colormaps('marks+',40)));          % (colors of the marks, see markColor of cat_io_xls)
  stat(3,:) = cellfun(@(m) sprintf('%02X%02X%02X',round(255 * 0.8 * mc(min(size(mc,1)-3,max(1,floor(m/9.5*size(mc,1)))),:))), ...
    stat(2,:),'UniformOutput',false);                          % (20% darker text colors)
  sexc = {'M','F'; 'BDD7EE','F6C6C2'};                         % light blue and red of the sex
  C    = {X.data};
  for xi = 1:numel(C)
    for k = find(strcmp(C{xi}(1,:),'site'))
      for r = 2:size(C{xi},1)
        s = C{xi}{r,k};
        if ischar(s) && isKey(scol,s)
          c = sscanf(scol(s),'%2x')' / 255; c = 0.35 * c + 0.65; % (light color)
          C{xi}{r,k} = sprintf('\\cellcolor[HTML]{%02X%02X%02X}%s',round(255*c),s);
        end
      end
    end
    for k = find(strcmp(C{xi}(1,:),'sex'))
      for r = 2:size(C{xi},1)
        i = find(strcmp(C{xi}{r,k},sexc(1,:)),1);
        if ~isempty(i), C{xi}{r,k} = sprintf('\\cellcolor[HTML]{%s}%s',sexc{2,i},C{xi}{r,k}); end
      end
    end
    ks = find(strcmp(C{xi}(1,:),'protocol_status'),1); kd = find(strcmp(C{xi}(1,:),'protocol_deviations'),1);
    for r = 2:size(C{xi},1)
      if isempty(ks), break; end
      i = find(strcmp(C{xi}{r,ks},stat(1,:)),1);
      if isempty(i), continue; end
      C{xi}{r,ks} = sprintf('\\bf\\color[HTML]{%s}%s',stat{3,i},C{xi}{r,ks});
      if ~isempty(kd) && ischar(C{xi}{r,kd}) && ~isempty(C{xi}{r,kd})
        C{xi}{r,kd} = sprintf('\\color[HTML]{%s}%s',stat{3,i},C{xi}{r,kd});
      end
    end
    for k = find(strcmp(C{xi}(1,:),'color'))
      kc = find(strcmp(C{xi}(1,:),'site'),1);
      for r = 2:size(C{xi},1)
        h = C{xi}{r,k}; 
        if ~(ischar(h) && ~isempty(regexp(h,'^#[0-9A-Fa-f]{6}$','once'))) && ~isempty(kc) && ischar(X(xi).data{r,kc}) && isKey(scol,X(xi).data{r,kc})
          h = ['#' scol(X(xi).data{r,kc})]; % (color of the design)
        end
        if ischar(h) && ~isempty(regexp(h,'^#[0-9A-Fa-f]{6}$','once')), C{xi}{r,k} = ['\cellcolor[HTML]{' h(2:end) '}' h]; end
      end
    end
  end
  % abbreviations of the tables and renderings (last sheet)
  C{end+1} = abbreviations; 
  R = cell(1,numel(C)); fix = ones(1,numel(C)); 
  for xi = 1:numel(X)
    R{xi} = sheetColors(X(xi).data,X(xi).marks);
    if strcmp(X(xi).name,'project'), fix(xi) = 3; else, fix(xi) = 2; end
  end
  age = struct('cols',{{'age','age_mean','age_std','age_min','age_max'}},'format','0.0'); % (ages with one decimal)
  opt = struct('sheet',[{X.name} {'abbreviations'}],'fixcols',num2cell(fix),'colorscale',R, ...
    'colformat',age,'colormode',mode);
  try
    cat_io_xls(P,C,opt);
    fprintf('  Report Excel file: %s\n',P);
  catch e
    cat_io_cprintf('err','  Report Excel file not written (%s).\n',e.message);
  end
end
% =========================================================================
function R = sheetColors(T,marks)
%sheetColors. Color rules of the columns of a sheet with the table T (header
%  and rows, see colorscale of cat_io_xls): ratings (marks) green-yellow-red
%  as the HTML tables (empty: white), age blue (0) - white (50) - red (100
%  years), z-scores blue (-3) - white - red (+3), percentage of males red
%  (0) - white (50) - blue (100), and numbers of subjects,
%  sessions, and scans (more is better) white (0) - yellow (maximum of the
%  column, of the project table without the rows of all sites), i.e. light
%  colors (the sex and protocol status are colored as text cells, see
%  writeWorkbook).
  hdr = T(1,:);
  bwr = [158 195 240; 255 255 255; 242 166 160] / 255; % light blue-white-red
  R = struct('cols',{marks, ...
                     hdr(~cellfun('isempty',regexp(hdr,'^age(_mean|_min|_max)?$','once'))), ...
                     hdr(~cellfun('isempty',regexp(hdr,'_z$','once'))), ...
                     {'males'}}, ...
             'map',  {'ratings',bwr,bwr,flipud(bwr)}, ...
             'lim',  {[],[0 100],[-3 3],[0 100]}, ...
             'empty',{'FFFFFF','','',''});
  % numbers (one rule per column with the maximum of the rows of the sites)
  cnt  = find(~cellfun('isempty',regexp(hdr, ...
    '^(subjects|sessions|scans|sessions_per_subject|scans_per_session|.+_per_subject|.+_n|dwi_mix_scans)$','once')));
  rows = 2:size(T,1); 
  sc   = find(strcmp(hdr,'site'),1);
  if any(strcmp(hdr,'project')) && ~isempty(sc), rows = rows(~strcmp(T(rows,sc),'all')); end
  for k = cnt
    x = T(rows,k); x = [x{cellfun(@(v) isnumeric(v) && isscalar(v),x)}];
    R(end+1) = struct('cols',{hdr(k)},'map',[1 1 1; 1 230/255 128/255],'lim',[0 max([x(isfinite(x)) 0])],'empty',''); %#ok<AGROW>
  end
end
% =========================================================================
function A = abbreviations
%abbreviations. Table of the abbreviations of the report tables and the
%  renderings (sheet of the Excel file, see writeWorkbook): abbreviation,
%  description, and context.
  A = {
    'marks'  'ratings as school marks from 0.5 (best) to 10.5 (worst): 1 very good, 2 good, 3 satisfactory, 4 sufficient, 5 critical, 6 unacceptable' 'ratings'
    'SQR'    'scan quality rating: power mean of the image quality ratings (BSM, WSM, ISR, NSR, RES)' 'ratings, renderings (IQ)'
    'BSM'    'between scan motion (rating; _value: average correction of the realignment)' 'ratings, renderings (IQ)'
    'WSM'    'within scan (slice) motion (rating; _value: measure)' 'ratings, renderings (IQ)'
    'ISR'    'inhomogeneity to signal ratio (rating; _value: measure)' 'ratings, renderings (IQ)'
    'NSR'    'noise to signal ratio (rating; _value: measure)' 'ratings, renderings (IQ)'
    'RES'    'resolution rating (_value: RMS of the voxel size in mm)' 'ratings, renderings (IQ)'
    'IQ'     'image quality: the single image quality ratings [in brackets] and their SQR' 'renderings'
    'OQ'     'other quality ratings: session orientation (SOR), coverage (BBR), phase-encoding reversal (PRR); MNI: image in template space' 'renderings'
    'PFM'    'protocol fit measure: weighted number of deviations from the closest protocol' 'protocols'
    'PFR'    'protocol fit rating (conform < 1.5, nonconform > 4.5)' 'protocols, renderings (header)'
    'PCP'    'protocol conformity percentage: percentage of protocol conform scans' 'project'
    'BBM'    'brain coverage: missing coverage in percent of the expected coverage' 'ratings'
    'BBR'    'brain coverage rating' 'ratings, renderings (OQ)'
    'PRM'    'phase-encoding reversal measure: correlation with the scan of opposite phase-encoding direction' 'ratings'
    'PRR'    'phase-encoding reversal rating' 'ratings, renderings (OQ)'
    'OTM'    'origin offset of the session to MNI (RMSE in mm)' 'session orientation'
    'ORM'    'rotation of the session to MNI (RMSE in degree)' 'session orientation'
    'OTR'    'origin offset rating of the session' 'session orientation'
    'ORR'    'rotation rating of the session' 'session orientation'
    'SOR'    'session orientation rating (OTR and ORR)' 'session orientation, renderings (OQ)'
    'FDR'    'rating of the mean framewise displacement (rs-fMRI, not part of the SQR)' 'func'
    'TNR'    'rating of the temporal noise 1/tSNR (rs-fMRI, not part of the SQR)' 'func'
    'QMZ'    'sample homogeneity: quartic mean Z-score (high values: atypical map or connectivity)' 'sessions'
    'z'      'z-score of the robust age/sex model of the sample (suffix _z); Fisher z of correlations (connectivity)' 'sessions, func'
    'n'      'number of scans (suffix _n)' 'sessions'
    'TR'     'repetition time' 'acquisition'
    'TE'     'echo time' 'acquisition'
    'TI'     'inversion time' 'acquisition'
    'FA'     'flip angle (acquisition columns); fractional anisotropy (DTI, e.g. FA_WM)' 'acquisition, dwi'
    'MB'     'multiband acceleration factor' 'acquisition'
    'dim'    'image matrix (x, y, z; renderings: x*y*z[*volumes[*further dimensions]])' 'image'
    'vox'    'voxel size in mm' 'image'
    'SBRef'  'single-band reference image of a multiband BOLD or DWI scan' 'func, dwi'
    'AP/PA'  'phase-encoding direction anterior-posterior / posterior-anterior' 'fmap, func, dwi'
    'TIV'    'total intracranial volume in ml' 'anat'
    'GMV'    'gray matter volume in ml (rGMV: relative to the TIV, aGMV: absolute volume of the normalized GM)' 'anat'
    'WMV'    'white matter volume in ml (rWMV: relative to the TIV)' 'anat'
    'CSFV'   'cerebrospinal fluid volume in ml (rCSFV: relative to the TIV)' 'anat'
    'GM/WM/CSF' 'gray matter / white matter / cerebrospinal fluid' 'anat'
    'NCR'    'noise to contrast ratio of the segmentation' 'anat'
    'TPMll'  'log-likelihood of the segmentation (renderings: ll)' 'anat'
    'PBT'    'projection-based thickness: resolution of the quick surfaces' 'surfaces'
    'DTI'    'diffusion tensor imaging' 'dwi'
    'DWI'    'diffusion-weighted imaging' 'dwi'
    'MD'     'mean diffusivity in mm2/s' 'dwi'
    'AD'     'axial diffusivity in mm2/s' 'dwi'
    'RD'     'radial diffusivity in mm2/s' 'dwi'
    'DEC'    'direction-encoded color map (x left-right red, y posterior-anterior green, z inferior-superior blue, brightness by the FA)' 'dwi, renderings'
    'BOLD'   'blood oxygenation level dependent (f)MRI' 'func'
    'FD'     'framewise displacement in mm (Power et al. 2012)' 'func'
    'DVARS'  'median signal change between volumes (RMS) in percent of the mean signal' 'func'
    'tSNR'   'temporal signal-to-noise ratio' 'func'
    'GCOR'   'global correlation of the gray matter' 'func'
    'FC'     'functional connectivity (within / between the networks, Fisher z)' 'func'
    'Vis/SMN/DAN/VAN/Lim/FPN/DMN' 'networks of Yeo et al. 2011: visual, somatomotor, dorsal attention, ventral attention, limbic, frontoparietal control, default mode' 'func, renderings'
    'MNI'    'Montreal Neurological Institute template space' 'renderings'
    'BIDS'   'Brain Imaging Data Structure' 'general'
    };
  [~,si] = sort(lower(A(:,1))); A = A(si,:); % (alphabetically)
  A = [{'abbreviation','description','context'}; A];
end
% =========================================================================
function [types,names] = scanTypes(opts)
%scanTypes. Typical scan types (datatype/suffix, e.g. anat/T1w, see
%  opts.scantypes) and their column names (the suffix, or the datatype and
%  suffix if the suffix is not unique, as in cat_io_dcm2bids_tables).
  types = cellstr(opts.scantypes);
  names = regexprep(types,'^[^/]*/','');
  dup   = cellfun(@(n) sum(strcmp(names,n)) > 1, names);
  names(dup) = strrep(types(dup),'/','_');
  names = regexprep(names,'[^a-zA-Z0-9_]','_');
end
% =========================================================================
function s = sexCode(s)
%sexCode. Sex as M, F, or O (e.g. of 'male' or 'f' of imported BIDS 
%  datasets), otherwise empty.
  switch lower(strtrim(s))
    case {'m','male'},   s = 'M';
    case {'f','female'}, s = 'F';
    case {'o','other'},  s = 'O';
    otherwise,           s = '';
  end
end
% =========================================================================
function T = readTSVcached(cache,P)
%readTSVcached. BIDS TSV file (header and rows as text) with cache.
  if isKey(cache,P), T = cache(P); return; end
  T = {};
  if exist(P,'file')
    txt = strtrim(cat_io_dcm2bids_helper('readText',P));
    L   = regexp(txt,'\r?\n','split');
    T   = cellfun(@(l) strsplit(l,sprintf('\t'),'CollapseDelimiters',false),L,'UniformOutput',false);
    n   = numel(T{1});
    T   = T(cellfun(@numel,T) == n);
    T   = vertcat(T{:});
  end
  cache(P) = T; %#ok<NASGU> handle object
end
% =========================================================================
function v = tsvValue(T,keycol,key,col)
%tsvValue. Value of the column col in the row with key in keycol ('' if not
%  available or n/a).
  v = '';
  if isempty(T), return; end
  kc = find(strcmp(T(1,:),keycol),1); vc = find(strcmp(T(1,:),col),1);
  if isempty(kc) || isempty(vc), return; end
  ri = find(strcmp(T(2:end,kc),key),1);
  if ~isempty(ri) && ~strcmpi(T{ri+1,vc},'n/a'), v = T{ri+1,vc}; end
end
% =========================================================================
function x = tsvNumber(T,keycol,key,col)
%tsvNumber. Numeric value of tsvValue (NaN if not available).
  x = str2double(tsvValue(T,keycol,key,col));
end
% =========================================================================
function J = readJSON(P)
%readJSON. JSON file as structure (empty structure if not available).
  J = struct();
  if exist(P,'file')
    try
      J = cat_io_json(P);
    catch
      J = struct(); % e.g. incomplete files
    end
  end
end
% =========================================================================
function J = readJSONcached(cache,P)
%readJSONcached. readJSON with cache (e.g. for the session registration).
  if isKey(cache,P), J = cache(P); return; end
  J = readJSON(P);
  cache(P) = J; %#ok<NASGU> handle object
end
% =========================================================================
function v = jsonPath(J,path,default)
%jsonPath. Value of the field path (e.g. {'protocol','status'}) of the
%  structure J (default if not available).
  v = J;
  for pi = 1:numel(path)
    if isstruct(v) && isfield(v,path{pi}), v = v.(path{pi}); else, v = default; return; end
  end
  if iscell(v) && ~iscellstr(v), v = default; end %#ok<ISCLSTR>
end
% =========================================================================
function x = jsonNumber(J,path)
%jsonNumber. Numeric scalar of the field path of J (NaN if not available).
  x = jsonPath(J,path,nan);
  if ~(isnumeric(x) || islogical(x)) || isempty(x), x = nan; else, x = double(x(1)); end
end
% =========================================================================
function x = minValue(v)
%minValue. Minimum of the finite values (NaN if none).
  v = v(isfinite(v)); if isempty(v), x = nan; else, x = min(v); end
end
% =========================================================================
function x = maxValue(v)
%maxValue. Maximum of the finite values (NaN if none).
  v = v(isfinite(v)); if isempty(v), x = nan; else, x = max(v); end
end

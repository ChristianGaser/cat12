function out = cat_vol_savg(job)
%cat_vol_savg. Session- and subject-wise averaging of (re)scans.
%  Rescans of a session (e.g., run-1..run-N) are averaged by a rigid
%  method into a session average, and the session averages of a subject
%  are averaged into a subject average (ses-avg). All scans are first
%  rigidly aligned to MNI space by their header (no interpolation) to
%  obtain comparable, harmonized results of all methods in a common
%  space with only one interpolation per step. Basic corrections (e.g.,
%  denoising) are applied in the original voxel space.
%  The results are written into a BIDS derivatives directory with the
%  method as filename prefix to support a direct comparison, e.g.,
%    derivatives/catavg/sub-01/ses-1/anat/SPMlong_sub-01_ses-1_run-avg_T1w.nii
%    derivatives/catavg/sub-01/ses-avg/anat/SPMlong_sub-01_ses-avg_T1w.nii
%  Sessions with only one scan are written once without method prefix
%  (preprocessed and MNI-aligned) and used for the subject average.
%
%  out = cat_vol_savg(job)
%
%  job            .. SPM job structure
%   .subjects     .. cell of input definitions with one of the fields
%    .subjectdirs .. BIDS subject directories (sub-*) with ses-* dirs
%    .sessiondirs .. session directories (each one subject/session)
%    .subject     .. sessions of one subject by files (.session) or
%                     directories (.sessiondirs)
%    .session     .. files of one subject (grouped by the ses-* entity)
%   .limits       .. data selectors (or .limits.limits/.nolimits)
%    .seplist     .. keywords to separate sequences (e.g. '_T1w')
%    .blacklist   .. keywords to exclude files
%    .reqlist     .. keywords required in the path (e.g. '/anat/')
%    .reslim      .. resolution limits [voxel-volume-std inslice thick]
%    .filelim     .. maximum number of scans per session and sessions
%   .opts         .. processing options
%    .avgmethod   .. averaging methods (1-SPMlong, 2-CATlong, 3-CATavg)
%    .sanlm       .. SANLM denoising (0-no, 1-yes) in native space
%    .mnialign    .. rigid MNI header alignment (0-no, 1-yes)
%    .affsamp     .. sampling distance of the MNI alignment (mm)
%    .affbias     .. temporary bias correction of the MNI alignment
%    .bparam      .. bias regularization of the longitudinal methods
%    .res         .. output resolution (0-native; CATlong only)
%    .mnigrid     .. reslice the results of SPMlong/CATlong into the common
%                     MNI grid (0-no: grid of the method, 1-yes); CATavg
%                     always writes into the MNI grid
%    .bb          .. bounding box of the MNI grid (default SPM TPM box)
%    .vox         .. voxel size of the MNI grid (mm), isotropic and the same
%                     for all sessions of a subject:
%                     >0 given voxel size
%                      0 automatic (default): 20% percentile of the input
%                        resolutions of the subject (isotropic equivalents
%                        (vx1*vx2*vx3)^(1/3) of all scans, 0.05 mm steps)
%                     -1 automatic with a resolution gain by the number of
%                        scans n: percentile * max(0.5, n^(-1/8)) (test)
%    .lres        .. resolution of the first average of CATavg (mm)
%    .refine      .. number of refinements of CATavg (coregistration to
%                     the average at full resolution)
%    .biasfwhm    .. smoothness of the bias field of CATavg (mm)
%    .avgweighting .. weighting of the normalized scans in CATavg, one value
%                     for both levels or [session subject]:
%                     0-equal (simple average)
%                     1-noise (global scan weights by the inverse noise
%                       variance in the WM)
%                     2-diff (noise weights and local weights of regions
%                       with untypical differences to the leave-one-out
%                       average, e.g. motion artefacts; >2 scans)
%                     3-old (local weights by the absolute difference to
%                       the leave-one-out average of the old version; >2 scans)
%                     4-residual (global weights by the residual variance
%                       to the leave-one-out average and local outlier
%                       weights; noise weights for 2 scans)
%    .sharpen     .. sharpening of CATlong (0-no, 1-light, 2-strong)
%    .reduce      .. reduce bounding box of CATlong (0-no, 1-yes)
%    .nproc       .. number of parallel processes (0-none)
%    .sesparallel .. parallelize also the sessions (0-no, 1-yes), i.e. the
%                     sessions of all subjects are processed first and then
%                     the subject averages, each with nproc processes
%    .lazy        .. skip existing results (0-no, 1-yes)
%    .dryrun      .. only list the selected files and planned results
%   .output       .. output options
%    .BIDSdir     .. output directory (e.g., derivatives/catavg)
%    .prefix      .. filename prefix (after the method prefix)
%    .suffix      .. filename suffix
%    .cleanup     .. remove temporary files
%    .verb        .. be verbose (0-no, 1-subjects, 2-details)
%    .def         .. CATavg: deformations of each scan to the final average
%                     (subject average, or the session average of subjects
%                     with one session) in the SPM format (0-no,
%                     1-y_CATavg_<scan>.nii: average grid > raw scan mm,
%                     2-y and iy_CATavg_<scan>.nii: raw scan grid > average
%                     mm) and the table CATavg_<avg>_scans.tsv with the
%                     raw headers and the transformations of each scan
%    .rimg        .. CATavg: each scan resampled into the average space
%                     (rCATavg_<scan>.nii, raw intensities; 0-no, 1-yes)
%
%  out            .. output filenames for batch dependencies
%   .sesavg       .. session averages (and single-scan sessions)
%   .subavg       .. subject averages over all sessions (ses-avg)
%   .scantsv      .. tables of the scans of the CATavg averages (def>0)
%
%  The transformations of CATavg are rigid, i.e. the deformations are
%  defined by the affine raw-to-average matrices in the table and the JSON
%  sidecars (the fields are only written for tools that need them).
%
%  See also cat_vol_series_align, spm_series_align.
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

% TODO:
%  * CATavg: SD map, report (QC, registration, weights)
%  * CATavg: very smooth deformations (distortion/scaling) with the same
%    export (y/iy and Jacobian)
%  * CATavg: native bias correction / intensity normalization of
%    single-scan sessions
%  * CATavg: evaluation of the weighting strategies (avgweighting)

  job = get_defaults(job);

  % find the scans of each subject (in the main process)
  if ~isfield(job,'process_index')
    job.S = getSubjects(job);
    if ~isempty(job.S) && job.opts.dryrun, out = dryrun(job); return; end
    if isempty(job.S), out = struct('sesavg',{{}},'subavg',{{}},'scantsv',{{}}); return; end
  end

  % parallel processing with nproc processes: (1) optionally all sessions
  % of all subjects (each session is one item), and (2) the subjects (with
  % the existing session results of step 1)
  if job.opts.nproc > 0 && ~isfield(job,'process_index')
    job.nproc = job.opts.nproc;
    if job.opts.sesparallel
      sjob   = job;
      sjob.S = sessionItems(job.S);
      if numel(sjob.S) > 1
        cat_io_cprintf([0.2 0.2 .5],'Parallel processing of %d sessions\n',numel(sjob.S));
        cat_parallelize2(sjob,mfilename,'S');
        job.opts.lazyses = 1; % use the session results
      end
    end
    if numel(job.S) > 1
      out = cat_parallelize2(job,mfilename,'S');
      return
    end
  end
  if isfield(job,'process_index'), spm('FnBanner',mfilename); end

  out = struct('sesavg',{{}},'subavg',{{}},'scantsv',{{}});
  for si = 1:numel(job.S)
    stime = clock; %#ok<*CLOCK>
    if isempty(job.S(si).only)
      cat_io_cprintf([0.2 0.2 .5],'Subject %d/%d: %s\n',si,numel(job.S),job.S(si).name);
    else
      cat_io_cprintf([0.2 0.2 .5],'Subject %s: session %s\n',job.S(si).name, ...
        job.S(si).seq(job.S(si).only(1)).ses(job.S(si).only(2)).name);
    end
    try
      [sesavg,subavg,scantsv] = processSubject(job.S(si),job);
      out.sesavg  = [out.sesavg; sesavg];
      out.subavg  = [out.subavg; subavg];
      out.scantsv = [out.scantsv; scantsv];
    catch e
      cat_io_cprintf('err',sprintf('  Error in subject %s: %s\n',job.S(si).name,e.message));
      for ei = 1:numel(e.stack)
        cat_io_cprintf('err',sprintf('    %s:%d\n',e.stack(ei).name,e.stack(ei).line));
      end
    end
    if job.opts.verb, fprintf('  Subject done in %0.0fs\n',etime(clock,stime)); end %#ok<*DETIM>
  end
end
%==========================================================================
% Defaults
%==========================================================================
function job = get_defaults(job)
%get_defaults. Default settings.

  % the batch defines the data selectors as choice
  if isfield(job,'limits')
    if isfield(job.limits,'nolimits')
      job.limits = struct('seplist','','blacklist','','reqlist','','reslim',[inf inf inf],'filelim',inf);
    elseif isfield(job.limits,'limits')
      job.limits = job.limits.limits;
    end
  end

  def.subjects          = {};

  % data selection
  def.limits.seplist    = {'_T1w'};               % sequence keywords
  def.limits.blacklist  = {};                     % exclusion keywords
  def.limits.reqlist    = {[filesep 'anat' filesep]}; % path requirements
  def.limits.reslim     = [2 3 8];                % [vx-vol-std inslice thickness]
  def.limits.filelim    = inf;                    % max scans/sessions (tests)

  % processing
  def.opts.avgmethod    = [1 2];  % 1-SPMlong, 2-CATlong, 3-CATavg
  def.opts.sanlm        = 0;      % denoising in native space
  def.opts.mnialign     = 1;      % rigid MNI header alignment
  def.opts.affsamp      = 4;      % sampling distance of the MNI alignment (mm)
  def.opts.affbias      = 1;      % temporary bias correction of the MNI alignment
  def.opts.bparam       = 1e6;    % bias regularization (SPMlong/CATlong)
  def.opts.res          = 0;      % output resolution (CATlong)
  def.opts.mnigrid      = 0;      % reslice SPMlong/CATlong results into the MNI grid
  def.opts.bb           = [-90 -126 -72; 90 90 108]; % MNI grid bounding box (TPM)
  def.opts.vox          = 0;      % MNI grid voxel size (mm; 0-auto, -1-auto with gain)
  def.opts.lres         = 3;      % CATavg: resolution of the first average (mm)
  def.opts.refine       = 1;      % CATavg: number of refinements
  def.opts.biasfwhm     = 30;     % CATavg: smoothness of the bias field (mm)
  def.opts.avgweighting = 2;      % CATavg: weighting (0-equal, 1-noise, 2-diff, 3-old, 4-residual)
  def.opts.sharpen      = 0;      % CATlong sharpening
  def.opts.reduce       = 1;      % CATlong bounding box reduction
  def.opts.nproc        = 0;      % parallel processes
  def.opts.sesparallel  = 0;      % parallel processing of the sessions
  def.opts.lazyses      = 0;      % internal: use existing session results
  def.opts.lazy         = 0;      % skip existing results
  def.opts.dryrun       = 0;      % only list the selected files and results

  % output
  def.output.BIDSdir    = ['derivatives' filesep 'catavg'];
  def.output.prefix     = '';
  def.output.suffix     = '';
  def.output.cleanup    = 1;
  def.output.verb       = 1;
  def.output.def        = 0;      % CATavg: deformations of the scans (1-y, 2-y+iy) and table
  def.output.rimg       = 0;      % CATavg: scans resampled into the average space

  job = cat_io_checkinopt(job,def);

  % char keyword lists to cellstr (without empty entries)
  for fn = {'seplist','blacklist','reqlist'}
    if ischar(job.limits.(fn{1}))
      job.limits.(fn{1}) = strsplit( strtrim( job.limits.(fn{1}) ) );
    end
    job.limits.(fn{1})( cellfun('isempty',job.limits.(fn{1})) ) = [];
  end
  if isempty(job.limits.seplist), job.limits.seplist = {''}; end % all files together

  % never write into the input directory
  if isempty(job.output.BIDSdir), job.output.BIDSdir = def.output.BIDSdir; end

  % methods
  job.opts.methods   = {'SPMlong','CATlong','CATavg'};
  job.opts.avgmethod = unique(job.opts.avgmethod(:)');
  if any( job.opts.avgmethod < 1 | job.opts.avgmethod > numel(job.opts.methods) )
    error('cat_vol_savg:unknownMethod','Unknown averaging method.');
  end
  % weighting of the session and subject average
  job.opts.avgweighting = job.opts.avgweighting([1 end]);
  if any( ~ismember( job.opts.avgweighting , 0:4 ) )
    error('cat_vol_savg:unknownWeighting','Unknown weighting of CATavg.');
  end
  job.opts.verb = job.output.verb;
end
%==========================================================================
% Data selection (BIDS evaluation)
%==========================================================================
function S = getSubjects(job)
%getSubjects. Find the scans of each subject, sequence, and session.
%  S(si).name, .isBIDS, .seq(qi).key, .seq(qi).subdir,
%  .seq(qi).ses(ei).name, .files, .outdir
%  The inputs are first collected as subjects with lists of session files
%  and then split by the sequence keywords and filtered by the selectors.

  % (1) subjects with sessions of candidate files
  subs = struct('name',{},'sessions',{});
  for ii = 1:numel( job.subjects )
    FN = fieldnames( job.subjects{ii} );
    for fni = 1:numel(FN)
      val = job.subjects{ii}.(FN{fni});
      switch FN{fni}
        case {'subjectdirs','BIDSsubjects'}
          % each directory is a subject with ses-* directories (or one session)
          for di = 1:numel(val)
            if ~exist(val{di},'dir'), continue; end
            sesdirs = cat_vol_findfiles( val{di} , 'ses-*' , struct('dirs',1,'depth',1));
            sesdirs( strcmpi( spm_file(sesdirs,'filename') , 'ses-avg' ) ) = [];
            if isempty(sesdirs), sesdirs = val(di); end
            subs(end+1) = struct('name',spm_file(val{di},'filename'), ...
              'sessions',{cellfun(@(d) findNifti(d,job), sesdirs(:)', 'UniformOutput', false)}); %#ok<AGROW>
          end
        case 'sessiondirs'
          % each directory is one subject with one session
          for di = 1:numel(val)
            if ~exist(val{di},'dir'), continue; end
            subs(end+1) = struct('name',spm_file(val{di},'filename'), ...
              'sessions',{{findNifti(val{di},job)}}); %#ok<AGROW>
          end
        case 'subject'
          % sessions of one subject given by files or directories
          sessions = {};
          for ei = 1:numel(val)
            if isfield( val{ei} , 'session' )
              sessions{end+1} = cellstr(val{ei}.session); %#ok<AGROW>
            else
              for di = 1:numel( val{ei}.sessiondirs )
                sessions{end+1} = findNifti( val{ei}.sessiondirs{di} , job); %#ok<AGROW>
              end
            end
          end
          subs(end+1) = struct('name','','sessions',{sessions}); %#ok<AGROW>
        case 'session'
          % files of one subject that are grouped by their ses-* entity
          subs(end+1) = struct('name','','sessions',{groupBySession(cellstr(val))}); %#ok<AGROW>
      end
    end
  end

  % (2) split by sequence, filter files, and define output directories
  S = struct('name',{},'isBIDS',{},'seq',{},'only',{});
  for ii = 1:numel(subs)
    s = struct('name',subs(ii).name,'isBIDS',false,'seq',struct('key',{},'subdir',{},'ses',{}),'only',[]);
    for qi = 1:numel( job.limits.seplist )
      q = struct('key',job.limits.seplist{qi},'subdir','','ses',struct('name',{},'files',{},'outdir',{}));
      for ei = 1:numel( subs(ii).sessions )
        files = selectFiles( subs(ii).sessions{ei} , job , job.limits.seplist{qi} );
        if isempty(files), continue; end
        [outdir,sub,ses] = bidsOutdir( files{1} , job.output.BIDSdir );
        s.isBIDS = s.isBIDS | ~isempty(sub);
        if ~isempty(sub), s.name = sub; end
        q.ses(end+1) = struct('name',ses,'files',{files},'outdir',outdir);
      end
      if isempty(q.ses), continue; end

      % limit runs and sessions for quick tests
      if isfinite(job.limits.filelim)
        for ei = 1:numel(q.ses)
          q.ses(ei).files = q.ses(ei).files( 1:min(end,job.limits.filelim) );
        end
        q.ses = q.ses( 1:min(end,job.limits.filelim) );
      end
      q.subdir = subavgdir( {q.ses.outdir} , cellfun(@(f) f{1}, {q.ses.files},'UniformOutput',false) , job.output.BIDSdir );
      s.seq(end+1) = q;
    end
    if isempty(s.seq), continue; end
    if isempty(s.name)
      s.name = spm_file( s.seq(1).ses(1).files{1} , 'basename');
    end
    S(end+1) = s; %#ok<AGROW>
  end

  % report
  if isempty(S)
    cat_io_cprintf('warn',['  No input files found! Check the input directories and the data selectors ' ...
      '(e.g., the data separation list, blacklist, and path selector).\n']);
  elseif job.opts.verb
    nses = arrayfun(@(s) sum(arrayfun(@(q) numel(q.ses), s.seq)), S);
    nscn = arrayfun(@(s) sum(arrayfun(@(q) sum(cellfun(@numel,{q.ses.files})), s.seq)), S);
    fprintf('Found %d subjects with %d sessions and %d scans.\n',numel(S),sum(nses),sum(nscn));
  end
end
%--------------------------------------------------------------------------
function files = findNifti(sdir,job)
%findNifti. Find (gzipped) NIFTI files in the directory (and subdirectories)
%  without files of the output directory (e.g., results of a previous run).
  files = [ cat_vol_findfiles( sdir , '*.nii' ) ; cat_vol_findfiles( sdir , '*.nii.gz' ) ];
  files( cat_io_contains( files , [filesep job.output.BIDSdir filesep] ) ) = [];
end
%--------------------------------------------------------------------------
function sessions = groupBySession(files)
%groupBySession. Group files by their ses-* entity (in path or filename).
  files = spm_file( files(:) , 'number' , '' );
  ses   = regexp( files , '(?<=[_\\/])ses-[^_\\/]+' , 'match' , 'once' );
  [useses,~,ui] = unique( ses );
  sessions = cell(1,numel(useses));
  for ei = 1:numel(useses)
    sessions{ei} = files( ui == ei );
  end
end
%--------------------------------------------------------------------------
function files = selectFiles(files,job,keyword)
%selectFiles. Apply the black list, path requirements, and sequence keyword.
  files = cellstr(files);
  files = files( ~cellfun('isempty',files) );
  files = spm_file( files(:) , 'number' , '' ); % remove frame number ",1"
  if ~isempty(job.limits.blacklist)
    files( cat_io_contains( files , job.limits.blacklist ) ) = [];
  end
  if ~isempty(job.limits.reqlist)
    files( ~cat_io_contains( files , job.limits.reqlist ) ) = [];
  end
  files = sort( files( hasKeyword( files , keyword ) ) );
end
%--------------------------------------------------------------------------
function TF = hasKeyword(files,keyword)
%hasKeyword. Test if the filenames include the keyword followed by "_", "."
%  or the end of the name, e.g., "_T1w" or "acq-mprage" (but not "acq-mp").
  if isempty(keyword)
    TF = true(size(files));
  elseif isempty(files)
    TF = false(size(files));
  else
    TF = ~cellfun('isempty', regexp( spm_file(files,'filename') , ...
      [regexptranslate('escape',keyword) '([_\.]|$)'] , 'once') );
  end
end
%--------------------------------------------------------------------------
function [outdir,sub,ses] = bidsOutdir(file,BIDSdir)
%bidsOutdir. Output directory of a file.
%  BIDS: <root>/<BIDSdir>/sub-*/[ses-*/]anat, where a derivatives directory
%  of the input (e.g. derivatives/fmriprep) is removed from the root.
%  Otherwise: <input directory>/<BIDSdir>.
  dirs = strsplit( spm_fileparts(file) , filesep );
  subi = find( strncmpi( dirs , 'sub-' , 4 ) , 1 , 'last');
  sub  = ''; ses = '';
  if isempty(subi)
    outdir = fullfile( spm_fileparts(file) , BIDSdir );
    ses    = spm_file( spm_fileparts(file) , 'filename');
  else
    sub  = dirs{subi};
    sesi = find( strncmpi( dirs(subi+1:end) , 'ses-' , 4 ) , 1);
    if ~isempty(sesi), ses = dirs{subi + sesi}; end
    root = dirs(1:subi-1);
    devi = find( strcmpi( root , 'derivatives' ) , 1 , 'last');
    if ~isempty(devi), root(devi:end) = []; end
    outdir = strjoin( [ root , {BIDSdir} , dirs(subi:end) ] , filesep);
  end
end
%--------------------------------------------------------------------------
function sdir = subavgdir(sesoutdirs,files,BIDSdir)
%subavgdir. Output directory of the subject average.
%  BIDS: the ses-* directory of the session output is replaced by ses-avg.
%  Otherwise: <common parent of the input directories>/<BIDSdir>/avg.
  dirs = strsplit( sesoutdirs{1} , filesep );
  sesi = find( strncmpi( dirs , 'ses-' , 4 ) , 1 , 'last');
  if ~isempty(sesi) && any( strncmpi( dirs , 'sub-' , 4 ) )
    dirs{sesi} = 'ses-avg';
    sdir = strjoin( dirs , filesep );
  else
    pdirs = cellfun( @spm_fileparts , files , 'UniformOutput' , false);
    common = pdirs{1};
    for di = 2:numel(pdirs)
      n = min( numel(common) , numel(pdirs{di}) );
      common = common( 1 : find( [common(1:n) ~= pdirs{di}(1:n) , true] , 1) - 1 );
    end
    if ~exist(common,'dir'), common = fileparts(common); end % incomplete directory name
    sdir = fullfile( common , BIDSdir , 'avg' );
  end
end
%--------------------------------------------------------------------------
function out = dryrun(job)
%dryrun. Print the selected subjects, sessions, and scans with the planned
%  results (without processing) and return the planned filenames.
  out = struct('sesavg',{{}},'subavg',{{}},'S',job.S);
  methods = job.opts.methods( job.opts.avgmethod );
  for si = 1:numel(job.S)
    fprintf('Subject %s (BIDS=%d)\n',job.S(si).name,job.S(si).isBIDS);
    for qi = 1:numel(job.S(si).seq)
      q = job.S(si).seq(qi);
      fprintf('  %-12s MNI grid voxel size %0.2f mm\n',q.key,subjectVox(q,job.opts.vox));
      for ei = 1:numel(q.ses)
        ffile = resultNames(q.ses(ei).files,q.ses(ei).outdir,methods,job);
        fprintf('  %-12s %s: %d scan(s) > %s\n',q.key,q.ses(ei).name,numel(q.ses(ei).files),strjoin(unique(spm_file(ffile,'filename')),', '));
        if job.opts.verb > 1
          fprintf('    %s\n',q.ses(ei).files{:});
          fprintf('    > %s\n',q.ses(ei).outdir);
        end
        out.sesavg = [out.sesavg; unique(ffile)];
      end
      if numel(q.ses) > 1
        allfiles = vertcat(q.ses.files);
        ffile = cellfun( @(m) fullfile( q.subdir , [m '_' job.output.prefix avgname(allfiles,1,job.S(si).name) ...
          job.output.suffix '.nii'] ) , methods(:) , 'UniformOutput' , false);
        fprintf('  %-12s subject: %d sessions > %s\n',q.key,numel(q.ses),strjoin(spm_file(ffile,'filename'),', '));
        if job.opts.verb > 1, fprintf('    > %s\n',q.subdir); end
        out.subavg = [out.subavg; ffile];
      end
    end
  end
end
%==========================================================================
% Processing
%==========================================================================
function [sesavg,subavg,scantsv] = processSubject(s,job)
%processSubject. Average the sessions of each sequence and then the session
%  averages of each method. With s.only = [qi ei], only this session is
%  processed (parallel session step). The rigid transformations of CATavg
%  (raw scan voxel > average world) are kept in the JSON sidecars to
%  compose the transformation of each scan to the subject average (also
%  for existing session results) for the export of the deformations.
  sesavg = {}; subavg = {}; scantsv = {};
  methods = job.opts.methods( job.opts.avgmethod );
  ci      = find( strcmp( methods , 'CATavg' ) ); % CATavg row (transforms)
  aw      = job.opts.avgweighting;                % [session subject]
  vox0    = job.opts.vox;                         % 0/-1 = automatic

  for qi = 1:numel(s.seq)
    if ~isempty(s.only) && s.only(1) ~= qi, continue; end
    q = s.seq(qi);
    seqstr = strrep(q.key,'_','');
    job.opts.vox = subjectVox( q , vox0 ); % same grid for all sessions
    sesres = cell(numel(methods),numel(q.ses)); % results per method and session
    sestr  = cell(1,numel(q.ses));              % CATavg transforms per session
    % with the MNI grid, the subject average uses copies of the session
    % averages in the grid of the method (one interpolation less)
    if numel(q.ses) > 1
      keepdir = fullfile( q.subdir , ['tmp_savg_native' seqstr] );
    else
      keepdir = '';
    end

    % (1) session averages
    for ei = 1:numel(q.ses)
      if ~isempty(s.only) && s.only(2) ~= ei, continue; end
      ses = q.ses(ei);
      if job.opts.verb
        cat_io_cprintf([0.2 0.2 .5],'  Session %d/%d %s: %d %s scan(s)\n', ...
          ei, numel(q.ses), ses.name, numel(ses.files), seqstr);
      end

      % final names (BIDS like)
      ffile = resultNames(ses.files,ses.outdir,methods,job);
      if ( job.opts.lazy || job.opts.lazyses ) && all( cellfun(@(f) exist(f,'file')>0 , ffile) )
        if job.opts.verb, fprintf('    Skip existing results.\n'); end
        for mi = 1:numel(methods)
          kfile = keepfile( keepdir , methodName(ses.files,methods{mi}) , ei );
          if ~isempty(kfile) && exist(kfile,'file'), sesres{mi,ei} = kfile; else, sesres{mi,ei} = ffile{mi}; end
        end
        if ~isempty(ci), sestr{ei} = readTransforms( ffile{ci} ); end
        sesavg = [sesavg; unique(ffile)]; %#ok<AGROW>
        continue;
      end

      % preprocessing in native space (copy, selection, denoising, MNI alignment)
      [files,tmpdir,tr] = prepareSession(ses,job);
      if isempty(files), cleanupDir( tmpdir , job ); continue; end
      if numel(files) < numel(ses.files) % some scans were removed
        ffile = resultNames(files,ses.outdir,methods,job);
      end

      if isscalar(files)
        % no rescans: use the preprocessed scan for all methods
        movefile( files{1} , ffile{1} );
        sesres(:,ei) = { regrid( ffile{1} , 'none' , keepfile(keepdir,'none',ei) , job ) };
        writeJSON( ffile{1} , ses.files , 'none' , job , tr );
        sestr{ei} = tr;
        sesavg = [sesavg; ffile(1)]; %#ok<AGROW>
      else
        for mi = 1:numel(methods)
          [sesres{mi,ei},mats] = runMethod( files , methods{mi} , ffile{mi} , setWeighting(job,aw(1)) );
          if ~isempty(sesres{mi,ei})
            sesres{mi,ei} = regrid( ffile{mi} , methods{mi} , keepfile(keepdir,methods{mi},ei) , job );
            if mi == ci
              for fi = 1:numel(tr), tr(fi).A = mats{fi}; end
              sestr{ei} = tr;
              writeJSON( ffile{mi} , ses.files , methods{mi} , job , tr );
            else
              writeJSON( ffile{mi} , ses.files , methods{mi} , job );
            end
          end
        end
        sesavg = [sesavg; ffile(~cellfun('isempty',sesres(:,ei)))]; %#ok<AGROW>
      end
      cleanupDir( tmpdir , job );

      % export for subjects with one session (CATavg session average)
      if isscalar(q.ses) && numel(files) > 1 && ~isempty(ci) && ~isempty(sesres{ci,ei})
        scantsv = [scantsv; exportScans( sestr{ei} , ffile{ci} , job )]; %#ok<AGROW>
      end
    end

    % (2) subject average of the session averages
    if numel(q.ses) < 2 || ~isempty(s.only), continue; end
    allfiles = vertcat(q.ses.files);
    for mi = 1:numel(methods)
      sesi  = find( ~cellfun('isempty',sesres(mi,:)) );
      files = sesres(mi,sesi);
      if numel(files) < 2, continue; end
      ffile = fullfile( q.subdir , [methods{mi} '_' job.output.prefix avgname(allfiles,1,s.name) job.output.suffix '.nii'] );
      if job.opts.lazy && exist(ffile,'file')
        subavg = [subavg; {ffile}]; %#ok<AGROW>
        if mi == ci && job.output.def
          scantsv = [scantsv; exportScans( readTransforms(ffile) , ffile , job )]; %#ok<AGROW>
        end
        continue;
      end
      if job.opts.verb
        cat_io_cprintf([0 0 1],'  Subject average of %d %s sessions (%s)\n',numel(files),seqstr,methods{mi});
      end
      hdr = cellfun( @(f) spm_get_space(f) , files , 'UniformOutput' , false); % input headers
      [res,mats] = runMethod( files(:) , methods{mi} , ffile , setWeighting(job,aw(2)) );
      if ~isempty(res)
        regrid( ffile , methods{mi} , '' , job );
        if mi == ci
          % compose: raw scan > session average > subject average
          tr = struct('src',{},'ses',{},'M0',{},'dim',{},'A',{});
          for ji = 1:numel(sesi)
            trj = sestr{sesi(ji)};
            for fi = 1:numel(trj)
              trj(fi).A = mats{ji} / hdr{ji} * trj(fi).A;
            end
            tr = [tr, trj]; %#ok<AGROW>
          end
          writeJSON( ffile , files(:) , methods{mi} , job , tr );
          scantsv = [scantsv; exportScans( tr , ffile , job )]; %#ok<AGROW>
        else
          writeJSON( ffile , files(:) , methods{mi} , job );
        end
        subavg = [subavg; {res}]; %#ok<AGROW>
      end
    end
    if ~isempty(keepdir), cleanupDir( keepdir , job ); end
  end
end
%--------------------------------------------------------------------------
function vox = subjectVox(q,vox)
%subjectVox. Voxel size of the MNI grid of a subject (sequence): given
%  (vox > 0) or automatic by the 20% percentile of the input resolutions
%  of all sessions, i.e. of the isotropic equivalents (vx1*vx2*vx3)^(1/3)
%  of the scans (headers only, also for .nii.gz), with vox = -1 reduced by the number
%  of scans n (resolution gain of the average, test): max(0.5, n^(-1/8)).
  if vox > 0, return; end
  files = vertcat( q.ses.files );
  vxi   = inf( numel(files) , 1 );
  for fi = 1:numel(files)
    vx = cat_io_dcm2bids_helper( 'niiHeaderInfo' , files{fi} );
    if all( isfinite(vx) & vx > 0 ), vxi(fi) = prod(vx)^(1/3); end
  end
  vxi = sort( vxi( isfinite(vxi) ) );
  if isempty(vxi)
    v = 1;
  else % 20% percentile (linear interpolation), i.e. one fine scan does not dictate the grid
    pos = 1 + 0.2 * ( numel(vxi) - 1 );
    v   = vxi( floor(pos) ) + ( pos - floor(pos) ) * ( vxi( ceil(pos) ) - vxi( floor(pos) ) );
  end
  if vox < 0, v = v * max( 0.5 , numel(files)^(-1/8) ); end
  vox = max( 0.25 , round( v * 20 ) / 20 );
end
%--------------------------------------------------------------------------
function S = sessionItems(S)
%sessionItems. One item per session (subject with the field only = [qi ei])
%  for the parallel processing of the sessions.
  items = {};
  for si = 1:numel(S)
    for qi = 1:numel(S(si).seq)
      for ei = 1:numel(S(si).seq(qi).ses)
        items{end+1} = S(si); %#ok<AGROW>
        items{end}.only = [qi ei];
      end
    end
  end
  S = [items{:}];
end
%--------------------------------------------------------------------------
function job = setWeighting(job,w)
%setWeighting. Weighting of the current level (session or subject).
  job.opts.wmode = w;
end
%--------------------------------------------------------------------------
function method = methodName(files,method)
%methodName. Method name of the session result copies (none for one scan).
  if isscalar(files), method = 'none'; end
end
%--------------------------------------------------------------------------
function ffile = resultNames(files,outdir,methods,job)
%resultNames. Filenames of the session results of each method. Sessions
%  with one scan keep the name of the scan (without method prefix).
  if isscalar(files)
    name  = regexprep( spm_file(files{1},'filename') , '\.nii(\.gz)?$' , '' );
    ffile = repmat( { fullfile( outdir , [job.output.prefix name job.output.suffix '.nii'] ) } , numel(methods) , 1);
  else
    ffile = cellfun( @(m) fullfile( outdir , [m '_' job.output.prefix ...
      avgname(files,0) job.output.suffix '.nii'] ) , methods(:) , 'UniformOutput' , false);
  end
end
%--------------------------------------------------------------------------
function [files,tmpdir,tr] = prepareSession(ses,job)
%prepareSession. Copy (and unzip) the scans into a temporary directory,
%  remove scans with improper resolution, denoise, and align them rigidly
%  to MNI space (by the header). tr gives for each scan the source file,
%  the session, the raw header (M0), the raw dimension, and the aligned
%  header (A, raw voxel > MNI world).

  tmpdir = fullfile( ses.outdir , regexprep(['tmp_savg_' ses.name],'[\\/]|_$','') );
  if ~exist(tmpdir,'dir'), mkdir(tmpdir); end

  % copy/unzip
  files = cell(numel(ses.files),1);
  for fi = 1:numel(ses.files)
    if strcmp( spm_file(ses.files{fi},'ext') , 'gz' )
      files(fi) = gunzip( ses.files{fi} , tmpdir );
    else
      copyfile( ses.files{fi} , tmpdir );
      files{fi} = fullfile( tmpdir , spm_file(ses.files{fi},'filename') );
    end
  end

  % remove scans with improper resolution
  [files,use] = selectResolution( files , job );
  src = ses.files(use);

  % denoising in native space (reduced strength for many scans as the
  % averaging itself reduces the noise)
  if job.opts.sanlm && ~isempty(files)
    stime = cat_io_cmd('    SANLM denoising','g5','',job.opts.verb>1);
    NCstr = -1 / sqrt( numel(files) );
    for fi = 1:numel(files)
      cat_vol_sanlm( struct('data',{files(fi)},'verb',0,'prefix','','NCstr',NCstr,'spm_type',16) );
    end
    if job.opts.verb>1, fprintf('%5.0fs\n',etime(clock,stime)); end
  end

  % raw headers
  tr = struct('src',{},'ses',{},'M0',{},'dim',{},'A',{});
  for fi = 1:numel(files)
    V = spm_vol(files{fi});
    tr(fi) = struct('src',src{fi},'ses',ses.name,'M0',V.mat,'dim',V.dim,'A',V.mat);
  end

  % rigid alignment to MNI space (header only)
  if job.opts.mnialign && ~isempty(files)
    alignMNI( files , job );
    for fi = 1:numel(files), tr(fi).A = spm_get_space(files{fi}); end
  end
end
%--------------------------------------------------------------------------
function [files,use] = selectResolution(files,job)
%selectResolution. Remove scans with too low resolution or too few slices,
%  and scans with much larger voxel volume than the others (reslim(1)
%  standard deviations above the median).
  use = true(numel(files),1);
  if isempty(files), return; end
  V      = spm_vol( char(files) );
  vx_vol = cell2mat( arrayfun(@(v) sqrt(sum(v.mat(1:3,1:3).^2)), V(:), 'UniformOutput', false) );
  vx_dim = cell2mat( arrayfun(@(v) v.dim(1:3), V(:), 'UniformOutput', false) );
  vvol   = prod(vx_vol,2);
  if isfinite(job.limits.reslim(1)) && numel(files) > 2
    vlim = median(vvol) + std(vvol) * job.limits.reslim(1);
  else
    vlim = inf;
  end
  use = vvol <= vlim * 1.01 & ...                       % voxel volume outlier
        min(vx_vol,[],2) <= job.limits.reslim(2) & ...  % inslice resolution
        max(vx_vol,[],2) <= job.limits.reslim(3) & ...  % slice thickness
        min(vx_dim,[],2) >= 4;                          % 2D images
  if any(~use)
    cat_io_cprintf('warn',sprintf('    Remove %d of %d scans with improper resolution:\n',sum(~use),numel(files)));
    for fi = find(~use)'
      cat_io_cprintf('warn',sprintf('      %s (%0.2fx%0.2fx%0.2f mm)\n',spm_file(files{fi},'filename'),vx_vol(fi,:)));
      delete(files{fi});
    end
    files = files(use);
  end
end
%--------------------------------------------------------------------------
function alignMNI(files,job)
%alignMNI. Rigid alignment to MNI space by the header (no interpolation). 
%  Affine registration of CAT-SPM (cat_spm_preproc_run 'affine' with two 
%  starting estimates, TPM class weights, and temporary bias correction by
%  a quick segmentation) and the rigid part of the affine transformation 
%  (rotation by polar decomposition, translation by the brain center) is 
%  applied to the header. 
  stime = cat_io_cmd('    Rigid MNI alignment','g5','',job.opts.verb>1); 
  
  % CAT-SPM affine registration (SPM defaults with CAT-SPM options)
  ajob = spmJob( files , job.opts.affsamp , job );
  if job.opts.verb > 2
    Affine = cat_spm_preproc_run(ajob,'affine'); 
  else
    evalc('Affine = cat_spm_preproc_run(ajob,''affine'');'); 
  end

  for fi = 1:numel(files)
    % rigid part: closest rotation and the translation that maps the brain 
    % center (in MNI ~[0 -17 18]) to the same position as the affine
    [U,~,W] = svd( Affine{fi}(1:3,1:3) ); 
    R       = U * W'; 
    if det(R) < 0, U(:,3) = -U(:,3); R = U * W'; end
    xc      = Affine{fi} \ [0; -17; 18; 1]; 
    Rigid   = eye(4); 
    Rigid(1:3,1:3) = R; 
    Rigid(1:3,4)   = Affine{fi}(1:3,:) * xc - R * xc(1:3); 
    V = spm_vol(files{fi}); 
    spm_get_space( files{fi} , Rigid * V.mat ); 
  end
  if job.opts.verb>1, fprintf('%5.0fs\n',etime(clock,stime)); end
end
%--------------------------------------------------------------------------
function sjob = spmJob(files,samp,job)
%spmJob. CAT-SPM job (SPM defaults with CAT-SPM options) for the affine
%  registration and the segmentation.
  ngaus = [1 1 2 3 4 2];
  sjob.channel = struct('vols',{files(:)},'biasreg',0.001,'biasfwhm',60,'write',[0 0]);
  for ci = 1:numel(ngaus)
    sjob.tissue(ci) = struct('tpm',{{sprintf('%s,%d',fullfile(spm('dir'),'tpm','TPM.nii'),ci)}}, ...
      'ngaus',ngaus(ci),'native',[0 0],'warped',[0 0]);
  end
  sjob.warp = struct('affreg','mni','fwhm',0,'samp',samp,'reg',[0 0.001 0.5 0.05 0.2], ...
    'CAT',2,'maffweight',1,'maffbias',job.opts.affbias);
end
%--------------------------------------------------------------------------
function [ffile,mats] = runMethod(files,method,ffile,job)
%runMethod. Average the files by the method and move the result to ffile
%  (empty if failed). mats are the final voxel-to-world matrices of the
%  files in the average space (only CATavg).
  mats = {};
  stime = cat_io_cmd(sprintf('    %s average of %d scans',method,numel(files)),'g5','',job.opts.verb>1);
  try
    switch method
      case 'SPMlong', avg = spmlong(files,job);
      case 'CATlong', avg = catlong(files,job);
      case 'CATavg',  [avg,mats] = catavg(files,job);
    end
    if ~exist(fileparts(ffile),'dir'), mkdir(fileparts(ffile)); end
    movefile( avg , ffile );
    if job.opts.verb>1, fprintf('%5.0fs\n',etime(clock,stime)); end
  catch e
    if job.opts.verb>1, fprintf('\n'); end
    cat_io_cprintf('err',sprintf('    %s failed: %s\n',method,e.message));
    ffile = '';
  end
end
%--------------------------------------------------------------------------
function avg = spmlong(files,job)
%spmlong. SPM longitudinal registration (rigid, without deformations).
  sjob.vols      = files;
  sjob.times     = zeros(1,numel(files));
  sjob.noise     = NaN;                 % estimate noise
  sjob.wparam    = [Inf Inf Inf Inf Inf]; % no deformations
  sjob.bparam    = job.opts.bparam;
  sjob.write_avg = 1;
  sjob.write_jac = 0;
  sjob.write_div = 0;
  sjob.write_def = 0;
  if job.opts.verb > 2
    sout = spm_series_align(sjob);
  else
    evalc('sout = spm_series_align(sjob);');
  end
  avg = char(cellstr(sout.avg)); % SPM returns a char, CAT a cell
end
%--------------------------------------------------------------------------
function avg = catlong(files,job)
%catlong. CAT longitudinal registration (rigid).
  cjob.data          = files;
  cjob.noise         = NaN;
  cjob.bparam        = job.opts.bparam;
  cjob.use_brainmask = 1;
  cjob.reduce        = job.opts.reduce && ~job.opts.mnigrid; % full box in the MNI grid
  cjob.setCOM        = 0;  % keep the MNI alignment
  cjob.sharpen       = job.opts.sharpen;
  cjob.isores        = job.opts.res;
  cjob.write_avg     = 1;
  cjob.write_rimg    = 0;
  if job.opts.verb > 2
    cout = cat_vol_series_align(cjob);
  else
    evalc('cout = cat_vol_series_align(cjob);');
  end
  avg = char(cellstr(cout.avg)); % SPM returns a char, CAT a cell
end
%--------------------------------------------------------------------------
function [avg,mats] = catavg(files,job)
%catavg. Own rigid averaging method with constant memory, as the scans are
%  processed one by one in the common MNI grid (rebuild of the anyAVG
%  concept of the old version before 2026-12):
%   (1) first average of the MNI aligned scans at low resolution (lres)
%   (2) rigid coregistration (NMI) of each scan to the current average and
%       a new average at full resolution (refine times)
%   (3) CAT-SPM segmentation (samp 6) of the average
%   (4) bias correction and intensity normalization of each scan by the
%       segmentation and the bias corrected average (temporary files)
%   (5) weighted average (opts.wmode of the level, see opts.avgweighting)
%  The result is intensity normalized (WM = 1), written into the MNI grid
%  in the directory of the first input, and moved by runMethod.

  V    = spm_vol( char(files) );
  n    = numel(V);
  mats = arrayfun( @(v) v.mat , V , 'UniformOutput' , false );
  tdir = fullfile( spm_fileparts(files{1}) , ['tmp_catavg_' spm_file(files{1},'basename')] );
  if ~exist(tdir,'dir'), mkdir(tdir); end
  verb = job.opts.verb > 1;
  if verb, fprintf('\n'); end
  if ~isfield(job.opts,'wmode'), job.opts.wmode = job.opts.avgweighting(1); end

  % (1) first average at low resolution
  stime = cat_io_cmd(sprintf('      %g mm first average',job.opts.lres),'g5','',verb);
  [gmat0,gdim0] = getMNIgrid( job , job.opts.lres );
  Vref = writeGrid( fullfile(tdir,'avg0.nii') , gridMean(V,mats,gmat0,gdim0,job.opts.lres,1) , gmat0 );

  % (2) coregistration and full resolution average
  [gmat,gdim] = getMNIgrid( job );
  seps = {[4 2],[2 1]};
  for ri = 1:1 + job.opts.refine
    stime = cat_io_cmd(sprintf('      Coregistration %d (sep %s)',ri,num2str(seps{min(ri,2)})),'g5','',verb,stime);
    mats  = coregister( V , mats , Vref , seps{min(ri,2)} );
    if ri == 1 || ri < 1 + job.opts.refine
      Vref = writeGrid( fullfile(tdir,'avg1.nii') , gridMean(V,mats,gmat,gdim,0,4) , gmat );
    end
  end

  % (3) segmentation of the average
  stime = cat_io_cmd('      CAT-SPM segmentation of the average','g5','',verb,stime);
  [Ycls,Yref] = segmentAvg( Vref.fname , job );
  cls  = Ycls > 192;
  Yref = Yref / cat_stat_nanmedian( Yref(cls(:,:,:,2)) );
  Tref = tissueT( Yref , cls );
  vx   = sqrt( sum( gmat(1:3,1:3).^2 ) );

  % (4) bias correction and intensity normalization of each scan
  stime  = cat_io_cmd('      Bias correction and intensity normalization','g5','',verb,stime);
  nfiles = cell(n,1);
  for i = 1:n
    Y = sampleGrid( V(i) , mats{i} , gmat , gdim , 0 , 4 );
    Y = normalizeScan( Y , cls , Yref , Tref , vx , job );
    Vn = writeGrid( fullfile(tdir,sprintf('n%03d.nii',i)) , Y , gmat );
    nfiles{i} = Vn.fname;
  end
  clear Ycls Yref Y;

  % (5) weighted average
  stime = cat_io_cmd('      Weighted average','g5','',verb,stime);
  brain = any( cls(:,:,:,1:2) , 4 );
  [Yavg,w] = weightedMean( nfiles , brain , cls(:,:,:,2) , vx , job.opts.wmode );
  if verb, cat_io_cmd(sprintf('      Scan weights: %s',sprintf('%0.2f ',w)),'g5','',verb,stime); fprintf('\n'); end

  avg = fullfile( spm_fileparts(files{1}) , ['catavg_' spm_file(files{1},'basename') '.nii'] );
  writeGrid( avg , Yavg , gmat );
  if job.output.cleanup, rmdir(tdir,'s'); end
  if verb, fprintf('%s',repmat(' ',1,4)); end % indentation of the time of runMethod
end
%--------------------------------------------------------------------------
function Y = gridMean(V,mats,gmat,gdim,fwhm,deg)
%gridMean. Simple average of the scans (scaled by their tissue intensity)
%  in the grid.
  S = zeros(gdim,'single'); C = S;
  for i = 1:numel(V)
    Y = sampleGrid( V(i) , mats{i} , gmat , gdim , fwhm , deg );
    m = isfinite(Y) & Y > 0;
    S(m) = S(m) + Y(m) / robustScale( Y(m) );
    C = C + m;
  end
  Y = S ./ max(1,C);
end
%--------------------------------------------------------------------------
function s = robustScale(Y)
%robustScale. Intensity of the bright tissue (WM in T1w) of positive values.
  s = cat_stat_nanmedian( Y( Y > cat_stat_nanmean(Y) ) );
  if ~isfinite(s) || s <= 0, s = max(eps,cat_stat_nanmean(Y)); end
end
%--------------------------------------------------------------------------
function Y = sampleGrid(V,mat,gmat,gdim,fwhm,deg)
%sampleGrid. Sample an image with the voxel-to-world matrix mat into the
%  grid (gmat,gdim) by a B-spline of degree deg (slice-wise). For lower
%  grid resolutions, the image is first smoothed to fwhm (mm). Voxels
%  outside the image are NaN.
  Yi = spm_read_vols(V);
  Yi(~isfinite(Yi)) = 0;
  if fwhm > 0
    vx = sqrt( sum( mat(1:3,1:3).^2 ) );
    s  = sqrt( max( 0 , fwhm^2 - vx.^2 ) ) ./ vx;
    if any(s > 0), spm_smooth(Yi,Yi,s); end
  end
  C  = spm_bsplinc( Yi , [deg deg deg 0 0 0] ); clear Yi;
  M  = mat \ gmat; % grid voxel > image voxel
  Y  = zeros(gdim,'single');
  [x,y] = ndgrid( 1:gdim(1) , 1:gdim(2) );
  for z = 1:gdim(3)
    xi = M(1,1)*x + M(1,2)*y + M(1,3)*z + M(1,4);
    yi = M(2,1)*x + M(2,2)*y + M(2,3)*z + M(2,4);
    zi = M(3,1)*x + M(3,2)*y + M(3,3)*z + M(3,4);
    Yz = spm_bsplins( C , xi , yi , zi , [deg deg deg 0 0 0] );
    Yz( xi<0.5 | yi<0.5 | zi<0.5 | xi>V.dim(1)+0.5 | yi>V.dim(2)+0.5 | zi>V.dim(3)+0.5 ) = NaN;
    Y(:,:,z) = Yz;
  end
end
%--------------------------------------------------------------------------
function V = writeGrid(fname,Y,gmat)
%writeGrid. Write an image of the grid (float32).
  V = struct('fname',fname,'dim',size(Y),'mat',gmat,'pinfo',[1;0;0], ...
    'dt',[spm_type('float32') spm_platform('bigend')],'descrip','cat_vol_savg');
  V = spm_write_vol( V , Y );
end
%--------------------------------------------------------------------------
function mats = coregister(V,mats,Vref,sep) %#ok<INUSD> % used in evalc
%coregister. Rigid coregistration (NMI) of each scan to the reference.
  for i = 1:numel(V)
    Vf     = V(i);
    Vf.mat = mats{i};
    x      = [];
    evalc('x = spm_coreg( Vref , Vf , struct(''cost_fun'',''nmi'',''sep'',sep,''graphics'',0) );');
    mats{i} = spm_matrix(x) \ mats{i};
  end
end
%--------------------------------------------------------------------------
function [Ycls,Ym] = segmentAvg(file,job)
%segmentAvg. CAT-SPM segmentation (samp 6) of the average in memory:
%  GM, WM, CSF (uint8) and the bias corrected image.
  sjob = spmJob( {file} , 6 , job );
  % stronger bias correction than SPM (e.g. 7T) of the high SNR average
  sjob.channel.biasfwhm = job.opts.biasfwhm;
  sjob.channel.biasreg  = 0.0001;
  for ci = 1:3, sjob.tissue(ci).native = [1 0]; end
  cls = {}; Ym = [];
  if job.opts.verb > 2
    [cls,~,~,~,Ym] = cat_spm_preproc_run(sjob,'inmem');
  else
    evalc('[cls,~,~,~,Ym] = cat_spm_preproc_run(sjob,''inmem'');');
  end
  Ycls = cat(4,cls{1}{1:3}); % first output of cat_spm_preproc_write8 is {cls,M0}
  Ym   = single(Ym);
end
%--------------------------------------------------------------------------
function T = tissueT(Y,cls)
%tissueT. Median intensities of CSF, GM, and WM.
  T = [ cat_stat_nanmedian( Y(cls(:,:,:,3)) ) , ...
        cat_stat_nanmedian( Y(cls(:,:,:,1)) ) , ...
        cat_stat_nanmedian( Y(cls(:,:,:,2)) ) ];
end
%--------------------------------------------------------------------------
function Y = mapT(Y,T,Tref)
%mapT. Piecewise linear mapping of the tissue intensities T to Tref (only
%  for a proper ordering, e.g. T1w: CSF < GM < WM).
  if all( diff([0 T]) > 0 ) && all( diff([0 Tref]) > 0 )
    Y = interp1( [0 T] , [0 Tref] , double(Y) , 'linear' , 'extrap' );
  end
end
%--------------------------------------------------------------------------
function Y = normalizeScan(Y,cls,Yref,Tref,vx,job)
%normalizeScan. Bias correction and intensity normalization of a scan in
%  the grid by the segmentation and the bias corrected average:
%  (i) scaling by the WM intensity, (ii) piecewise linear mapping of the
%  CSF/GM/WM intensities to those of the average, (iii) division by the
%  smooth ratio to the average in GM/WM (bias field), (iv) final mapping.
  msk = isfinite(Y);
  Y(~msk) = 0;
  cls = cls & msk;
  Y   = Y / cat_stat_nanmedian( Y(cls(:,:,:,2)) );
  Y   = mapT( Y , tissueT(Y,cls) , Tref );
  tis = any( cls(:,:,:,1:2) , 4 ) & Yref > 0.2;
  B   = smoothField( Y ./ max(eps,Yref) , tis , vx , job.opts.biasfwhm );
  Y   = Y ./ max(0.1,B);
  Y   = mapT( Y , tissueT(Y,cls) , Tref );
  Y   = single( max(0,Y) );
  Y(~msk) = NaN;
end
%--------------------------------------------------------------------------
function Yf = smoothField(Y,msk,vx,fwhm)
%smoothField. Smooth field of Y estimated within msk at low resolution
%  (4 mm), approximated outside, and normalized to mean 1 within msk.
  Y(~msk) = 0;
  [Yr,resT] = cat_vol_resize( single(Y) , 'reduceV' , vx , 4 , 16 , 'meanm' );
  Yr = double( cat_vol_approx( Yr , 'nn' , resT.vx_volr , 4 ) );
  spm_smooth( Yr , Yr , fwhm ./ resT.vx_volr );
  Yf = cat_vol_resize( single(Yr) , 'dereduceV' , resT );
  Yf = Yf / cat_stat_nanmean( Yf(msk) );
end
%--------------------------------------------------------------------------
function [Yavg,w] = weightedMean(nfiles,brain,wm,vx,wmode)
%weightedMean. Weighted average of the normalized (bias corrected) scans
%  with constant memory: (A) sum of all scans for the leave-one-out (LOO)
%  averages, (B) global scan weights, (C) weighted average with local
%  weights. Weighting (wmode, see opts.avgweighting):
%   0-equal    : simple average
%   1-noise    : global weights by the inverse noise variance in the WM
%   2-diff     : noise weights and local weights by the regional difference
%                to the LOO average (smoothed squared residual) relative to
%                the typical difference of the scan, i.e. untypical local
%                differences (artefacts) are down-weighted whereas global
%                differences (e.g. contrast of other scanners) are not
%   3-old      : local weights max(0.1,1-2|Y-LOO|) of the old version
%   4-residual : global weights by the inverse residual variance to the
%                LOO average and local outlier weights
%  Local weights need more than 2 scans (both residuals are equal for 2
%  scans), where mode 4 uses the noise weights.
  n = numel(nfiles);
  S = zeros(size(brain),'single'); C = S;
  if wmode >= 2 && n > 2
    for i = 1:n
      Y = spm_read_vols(spm_vol(nfiles{i})); m = isfinite(Y);
      S(m) = S(m) + Y(m); C = C + m;
    end
  end
  loc = wmode >= 2 && n > 2; % local weights

  % global weights by the noise or the residual variance of each scan
  sd = ones(1,n); sr = ones(1,n);
  for i = 1:n
    if wmode == 0 || wmode == 3, break; end
    Y = spm_read_vols(spm_vol(nfiles{i}));
    if wmode == 4 && n > 2
      r = looResidual( Y , S , C );
      r = r( brain & isfinite(r) );
      sd(i) = 1.4826 * cat_stat_nanmedian( abs( r - cat_stat_nanmedian(r) ) ) * sqrt( (n-1)/n );
    else
      sd(i) = scanNoise( Y , wm );
    end
    if wmode == 2 && loc % typical regional difference of the scan
      e = localDiff( looResidual( Y , S , C ) , vx );
      sr(i) = cat_stat_nanmedian( e( brain & isfinite(e) ) );
    end
  end
  w = 1 ./ max(eps,sd).^2;
  w = w / mean(w);

  % weighted average
  Yavg = zeros(size(brain),'single'); W = Yavg;
  for i = 1:n
    Y  = single( spm_read_vols(spm_vol(nfiles{i})) );
    wi = w(i) * ones(size(Y),'single');
    if loc
      r = looResidual( Y , S , C );
      switch wmode
        case 2, wi = wi ./ ( 1 + ( localDiff(r,vx) / (2 * max(eps,sr(i))) ).^2 );
        case 3, wi = wi .* max( 0.1 , 1 - 2 * abs(r) );
        case 4, wi = wi ./ ( 1 + ( r / (3 * sd(i)) ).^2 );
      end
    end
    m = isfinite(Y) & isfinite(wi);
    Yavg(m) = Yavg(m) + wi(m) .* Y(m);
    W(m)    = W(m) + wi(m);
  end
  Yavg = Yavg ./ max(eps,W);
  Yavg(W==0) = 0;
end
%--------------------------------------------------------------------------
function e = localDiff(r,vx)
%localDiff. Regional difference as root of the smoothed (4 mm) squared
%  residual (NaN outside the image).
  msk = isfinite(r);
  r(~msk) = 0;
  e = zeros(size(r)); % separate output array (no in-place smoothing of a shared copy)
  spm_smooth( double(r).^2 , e , 4 ./ vx );
  e = single( sqrt( max(0,e) ) );
  e(~msk) = NaN;
end
%--------------------------------------------------------------------------
function sd = scanNoise(Y,wm)
%scanNoise. Robust noise estimate of a normalized scan (WM = 1) by the
%  high-pass residual (difference to a 2 mm smoothed version) in the WM.
  Y(~isfinite(Y)) = 0;
  wme = cat_vol_morph( wm , 'e' , 2 ); % avoid tissue boundaries
  if sum(wme(:)) > 1000, wm = wme; end
  Ys = zeros(size(Y)); % separate output array (no in-place smoothing of a shared copy)
  spm_smooth( double(Y) , Ys , [2 2 2] );
  r  = Y( wm & Y > 0 ) - Ys( wm & Y > 0 );
  sd = 1.4826 * cat_stat_nanmedian( abs( r - cat_stat_nanmedian(r) ) );
end
%--------------------------------------------------------------------------
function r = looResidual(Y,S,C)
%looResidual. Residual of a scan against the leave-one-out average.
  r = nan(size(Y),'single');
  m = isfinite(Y) & C > 1;
  r(m) = Y(m) - ( S(m) - Y(m) ) ./ ( C(m) - 1 );
end
%==========================================================================
% Common MNI grid
%==========================================================================
function file = regrid(ffile,method,native,job)
%regrid. Reslice the result ffile into the common MNI grid (if selected).
%  A copy in the grid of the method (native, if given) is kept and returned
%  as input of the subject average to avoid a further interpolation.
%  CATavg writes directly into the MNI grid.
  file = ffile;
  if ~job.opts.mnigrid || strcmp(method,'CATavg'), return; end
  if ~isempty(native)
    if ~exist(fileparts(native),'dir'), mkdir(fileparts(native)); end
    copyfile( ffile , native );
    file = native;
  end
  resliceMNI( ffile , job );
end
%--------------------------------------------------------------------------
function file = keepfile(keepdir,method,ei)
%keepfile. Name of the copy of a session result in the grid of the method.
  if isempty(keepdir)
    file = '';
  else
    file = fullfile( keepdir , sprintf('%s_ses%03d.nii',method,ei) );
  end
end
%--------------------------------------------------------------------------
function [mat,dim] = getMNIgrid(job,vox)
%getMNIgrid. Orientation and size of the common MNI grid given by the
%  bounding box (opts.bb) and voxel size (opts.vox or vox), with the
%  x-direction of the SPM TPM.
  if ~exist('vox','var'), vox = job.opts.vox; end
  bb  = sort( job.opts.bb , 1 );
  vx  = abs( vox(:)' ) .* [1 1 1];
  dim = round( diff(bb) ./ vx ) + 1;
  mat = [diag(vx) bb(1,:)' - vx'; 0 0 0 1];
  Vt  = spm_vol( fullfile( spm('dir') , 'tpm' , 'TPM.nii' ) );
  if det( Vt(1).mat(1:3,1:3) ) < 0 % first voxel at the right border
    mat(1,:) = [-vx(1) 0 0 bb(1,1) + vx(1) * dim(1)];
  end
end
%--------------------------------------------------------------------------
function resliceMNI(file,job)
%resliceMNI. Reslice an intensity image (4th degree B-spline) into the
%  common MNI grid (float32). Values outside the image and negative values
%  (interpolation overshoots) are set to 0.
  [mat,dim] = getMNIgrid(job);
  V = spm_vol(file);
  Y = sampleGrid( V , V.mat , mat , dim , 0 , 4 );
  Y( ~isfinite(Y) | Y<0 ) = 0;
  writeGrid( spm_file(file,'prefix','tmp_') , Y , mat );
  movefile( spm_file(file,'prefix','tmp_') , file );
end
%==========================================================================
% Output
%==========================================================================
function name = avgname(files,subavg,subname)
%avgname. BIDS like name of the average of the given files.
%  Entities with different values in the files (e.g. acq-*) are removed,
%  whereas the run entity of a session average (subavg=0) or the session
%  entity of a subject average (subavg=1) is set to "avg", e.g.,
%  sub-01_ses-1_run-avg_T1w or sub-01_ses-avg_T1w.
%  If the subject entity differs between the files (e.g. one subject
%  name per scanner), the BIDS subject name subname is used.
%  Without BIDS the common beginning of the filenames is used, e.g.,
%  scan_run-avg.

  if subavg, tag = {'ses','avg'}; else, tag = {'run','avg'}; end
  names = regexprep( spm_file(files,'filename') , '\.nii(\.gz)?$' , '' );

  if all( strncmp( names , 'sub-' , 4 ) )
    % split BIDS names into entities (key-value pairs) and suffix
    ent = cell(numel(names),1); suffix = cell(numel(names),1);
    for ni = 1:numel(names)
      tok = strsplit(names{ni},'_');
      if ~contains( tok{end} , '-' ), suffix{ni} = tok{end}; tok(end) = []; else, suffix{ni} = ''; end
      ent{ni} = regexp(tok','^([^-]*)-?(.*)$','tokens','once');
      ent{ni} = vertcat(ent{ni}{:});
    end

    % keep only entities with the same value in all files
    keys = ent{1}(:,1); vals = ent{1}(:,2); keep = true(size(keys));
    for ki = 1:numel(keys)
      if strcmp(keys{ki},tag{1}) || ( subavg && strcmp(keys{ki},'run') )
        keep(ki) = false;
      else
        for ni = 2:numel(names)
          vi = find( strcmp( ent{ni}(:,1) , keys{ki} ) , 1);
          if isempty(vi) || ~strcmp( ent{ni}{vi,2} , vals{ki} ), keep(ki) = false; end
        end
      end
    end
    keys = keys(keep); vals = vals(keep);
    if ~any( strcmp( keys , 'sub' ) ) && exist('subname','var') && strncmp(subname,'sub-',4)
      keys = [{'sub'}; keys]; vals = [{subname(5:end)}; vals];
    end

    % add run-avg or ses-avg at its BIDS position
    order       = {'sub','ses','task','acq','ce','trc','rec','dir','run','mod','echo', ...
                   'flip','inv','mt','part','chunk','space','res','den','label','desc'};
    [~,rank]    = ismember(keys,order); rank(rank==0) = numel(order) + 1;
    pos         = find( rank > find(strcmp(order,tag{1})) , 1);
    if isempty(pos), pos = numel(keys) + 1; end
    keys        = [keys(1:pos-1); tag(1); keys(pos:end)];
    vals        = [vals(1:pos-1); tag(2); vals(pos:end)];

    % use the most frequent suffix
    [usuffix,~,ui] = unique(suffix);
    [~,mi]         = max( accumarray(ui(:),1) );
    if numel( usuffix ) > 1
      cat_io_cprintf('warn',sprintf('    Averaged files with different suffixes (%s).\n', ...
        strjoin( usuffix , ', ' )));
    end
    name = strjoin( [ strcat(keys,'-',vals)' , usuffix(mi) ] , '_');
    name = regexprep(name,'_$','');
  else
    % common beginning of the filenames
    name = names{1};
    for ni = 2:numel(names)
      n    = min( numel(name) , numel(names{ni}) );
      name = name( 1 : find( [ name(1:n) ~= names{ni}(1:n) , true ] , 1) - 1 );
    end
    name = regexprep(name,'[_\-\.\s]+$','');
    if isempty(name), name = names{1}; end
    name = sprintf('%s_%s-%s',name,tag{:});
  end
end
%--------------------------------------------------------------------------
function writeJSON(ffile,sources,method,job,tr)
%writeJSON. BIDS sidecar with the sources and settings of the result, and
%  (CATavg) the rigid transformation of each raw scan to the result: the
%  raw header (RawVox2World) and the raw voxel to result world matrix
%  (Vox2AvgWorld), i.e. raw mm = RawVox2World / Vox2AvgWorld * avg mm.
  json.Description = 'CAT subject/session average (cat_vol_savg)';
  json.Method      = method;
  json.Sources     = sources(:);
  json.Settings    = rmfield( job.opts , intersect( fieldnames(job.opts) , {'lazyses','wmode','verb'} ) );
  if exist('tr','var') && ~isempty(tr)
    json.Transforms = arrayfun( @(t) struct('Source',t.src,'Session',t.ses, ...
      'RawVox2World',t.M0,'RawDim',t.dim,'Vox2AvgWorld',t.A) , tr(:) );
  end
  json.DateTime    = datestr(now,'yyyy-mm-ddTHH:MM:SS'); %#ok<TNOW1,DATST>
  try
    spm_jsonwrite( spm_file(ffile,'ext','.json') , json , struct('indent','  ') );
  catch e
    cat_io_cprintf('warn',sprintf('    Could not write JSON sidecar: %s\n',e.message));
  end
end
%--------------------------------------------------------------------------
function tr = readTransforms(ffile)
%readTransforms. Transformations of the scans of a result (JSON sidecar).
  tr = struct('src',{},'ses',{},'M0',{},'dim',{},'A',{});
  jfile = spm_file(ffile,'ext','.json');
  if ~exist(jfile,'file'), return; end
  json = jsondecode( fileread(jfile) ); % (spm_jsonread is not compiled on all platforms)
  if ~isfield(json,'Transforms'), return; end
  T = json.Transforms;
  if iscell(T), T = [T{:}]; end
  for ti = 1:numel(T)
    tr(ti) = struct('src',T(ti).Source,'ses',T(ti).Session,'M0',T(ti).RawVox2World, ...
      'dim',T(ti).RawDim(:)','A',T(ti).Vox2AvgWorld);
  end
end
%--------------------------------------------------------------------------
function tsv = exportScans(tr,avgfile,job)
%exportScans. Export of each scan of the CATavg average avgfile: (i) the
%  deformation y_CATavg_<scan>.nii (average grid > raw scan mm, def>0),
%  (ii) the inverse deformation iy_CATavg_<scan>.nii (raw scan grid >
%  average mm, def>1), (iii) the scan resampled into the average grid
%  (rCATavg_<scan>.nii, raw intensities, rimg), and (iv) the table
%  <avg>_scans.tsv with the raw header (raw_vox2world) and the rigid
%  transformation (avg2raw: raw mm = avg2raw * avg mm) of each scan, as
%  16 values (row-wise).
  tsv = {};
  if ~job.output.def && ~job.output.rimg, return; end
  if isempty(tr)
    cat_io_cprintf('warn','    No transformations of the scans for the export.\n');
    return
  end
  stime  = cat_io_cmd(sprintf('    Export of %d scans',numel(tr)),'g5','',job.opts.verb>1);
  Vavg   = spm_vol(avgfile);
  outdir = spm_fileparts(avgfile);
  mstr   = @(M) sprintf('%.10g,',M');
  rows   = cell(numel(tr),1);
  for ti = 1:numel(tr)
    stem = regexprep( spm_file(tr(ti).src,'filename') , '\.nii(\.gz)?$' , '' );
    T    = tr(ti).M0 / tr(ti).A; % avg mm > raw mm
    yfile = 'n/a'; iyfile = 'n/a'; rfile = 'n/a';
    if job.output.def > 0
      yfile = fullfile( outdir , ['y_CATavg_' stem '.nii'] );
      writeDef( yfile , T , Vavg.mat , Vavg.dim );
    end
    if job.output.def > 1
      iyfile = fullfile( outdir , ['iy_CATavg_' stem '.nii'] );
      writeDef( iyfile , tr(ti).A / tr(ti).M0 , tr(ti).M0 , tr(ti).dim );
    end
    if job.output.rimg
      rfile = fullfile( outdir , ['rCATavg_' stem '.nii'] );
      [file,tdir] = rawFile( tr(ti).src , outdir );
      Y = sampleGrid( spm_vol(file) , tr(ti).A , Vavg.mat , Vavg.dim , 0 , 4 );
      Y( ~isfinite(Y) | Y<0 ) = 0;
      writeGrid( rfile , Y , Vavg.mat );
      if ~isempty(tdir), rmdir(tdir,'s'); end
    end
    rows{ti} = sprintf('%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n', spm_file(tr(ti).src,'filename'), ...
      tr(ti).ses, tr(ti).src, spm_file(yfile,'filename'), spm_file(iyfile,'filename'), ...
      spm_file(rfile,'filename'), mstr(tr(ti).M0), mstr(T));
  end
  rows = regexprep( rows , ',(\t|\n)' , '$1' ); % last comma of the matrices

  tsv = { fullfile( outdir , [spm_file(avgfile,'basename') '_scans.tsv'] ) };
  fid = fopen( tsv{1} , 'w' );
  fprintf(fid,'scan\tsession\tsource\ty\tiy\trimg\traw_vox2world\tavg2raw\n');
  fprintf(fid,'%s',rows{:});
  fclose(fid);
  if job.opts.verb>1, fprintf('%5.0fs\n',etime(clock,stime)); end
end
%--------------------------------------------------------------------------
function writeDef(fname,T,mat,dim)
%writeDef. SPM deformation field (float32, dim x 1 x 3) of the grid
%  (mat,dim) with the positions T * mat * voxel (mm), written slice-wise.
  N         = nifti;
  N.dat     = file_array( fname , [dim(1:3) 1 3] , 'float32' , 0 , 1 , 0 );
  N.mat     = mat;
  N.mat0    = mat;
  N.descrip = 'Deformation (cat_vol_savg)';
  create(N);
  M = T * mat;
  [x,y] = ndgrid( 1:dim(1) , 1:dim(2) );
  for z = 1:dim(3)
    for d = 1:3
      N.dat(:,:,z,1,d) = single( M(d,1)*x + M(d,2)*y + M(d,3)*z + M(d,4) );
    end
  end
end
%--------------------------------------------------------------------------
function [file,tdir] = rawFile(src,outdir)
%rawFile. Readable raw file (unzipped into a temporary directory).
  tdir = '';
  if strcmp( spm_file(src,'ext') , 'gz' )
    tdir = fullfile( outdir , ['tmp_savg_raw_' spm_file(src,'basename')] );
    if ~exist(tdir,'dir'), mkdir(tdir); end
    file = char( gunzip( src , tdir ) );
  else
    file = src;
  end
end
%--------------------------------------------------------------------------
function cleanupDir(tmpdir,job)
%cleanupDir. Remove the temporary directory of a session.
  if job.output.cleanup && exist(tmpdir,'dir')
    rmdir(tmpdir,'s');
  end
end

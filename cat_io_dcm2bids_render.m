function cat_io_dcm2bids_render(PBIDS,Preport,ropts)
%cat_io_dcm2bids_render. Render slices of each scan of a BIDS directory in MNI space.
%
%  Aim: The rendering supports the visual identification (or confirmation,
%  e.g. from the report table) of outliers in large sets of similar images.
%  Therefore, the scans are rendered separately for each image type
%  (dataset/datatype/subtype, e.g. anat/t1w or fmap/epi_part-phase with the
%  suffix, the image part and inversion, and the prefix of derivatives) and
%  are comparable, as all images are sampled at the same positions in MNI
%  space using the registration of the session (catDCM2BIDSaffine_sub-*_
%  ses-*.json in the derivatives directory of the session, see
%  writeSessionAffines in cat_io_dcm2bids_pp_anat), i.e., independent of the
%  matrix size, slice
%  orientation, and the position of the origin. Spatially normalized
%  derivatives (prefix w or mw, e.g. mwc1) are already in MNI space and are
%  sampled without the registration. Scans without registration are not
%  comparable and are not rendered (black tile marked by 'no MNI').
%  Besides this focus on one
%  image type, a subject-specific report shows all scans of a subject.
%  The default user should not have to change anything (the rendering is
%  relatively fast and prepares all outputs at once), whereas the (rare)
%  expert user can adapt the general organization.
%
%  Slice selection (MNI space):
%    axial z=+10       .. basal ganglia, ventricles, frontal/occipital lobe
%    coronal y=0       .. subcortical structures
%    sagittal x=0      .. between the hemispheres, shows the origin offset
%                         (x=+30 for EPI images, i.e. func, dwi, and perf with
%                         their maps and composites, as the midline shows
%                         little of their lower resolution, see epiSlices)
%  One slice is limited to understand the whole volume, whereas the three
%  orientations already show much better what is happening in the volume.
%  Further interesting slices (e.g. for the overview pages) are
%    coronal y=-60     .. symmetric cut through the cerebellum
%    sagittal x=+/-30  .. characterize the brain (frontal, parietal,
%                         temporal, and cerebellar areas, and especially the
%                         hippocampus) of both hemispheres to avoid
%                         side-wise bias
%
%  Outputs:
%   R1) Overview pages with m x n tiles of all subjects/sessions with one
%       slice per scan (one set of pages for each slice of ropts.slices):
%         [dataset/]datatype/subtype/render_<subtype>_slice_<orientation>_<axis><pos>_p##.png
%       This gives a very brief overview of many images but is biased by
%       the selected slice, i.e., it is useful for a rough global review.
%       Each tile shows the subject, the session with the quality rating
%       SQR, and the scan (BIDS entities, e.g. the acquisition label with
%       the series number and protocol).
%   R2) Scan-row pages with one row per scan with a header (BIDS filename
%       and an underline over the whole page), an information panel
%       (quality ratings, image and acquisition parameters, registration),
%       and the slices axial z=+10, sagittal x=0 (x=+30 for EPI, x=-30 for mwc1, anterior on the left), and
%       coronal y=0:
%         [dataset/]datatype/subtype/render_<subtype>_rows_p##.png
%       with 6 scans per page.
%   R3) Session reports with the scan rows (as R2) of selected images of
%       each session of a subject (subject perspective, see
%       renderSubjectOrder): original anatomical scan of the segmentation
%       (e.g. T1w, with the ventricles in blue), its label map (c0, with
%       the ventricles and the intensity histogram of the tissue classes),
%       the atlas, normalized GM (sagittal x=-30), DEC map with the
%       bias-corrected T1w as underlay, and mean EPI with the network of the
%       rs-fMRI, otherwise all scans, and the quick surfaces of the T1w
%       (see surfaceOrder, as large as the slices, with the colorbar and
%       the histogram of the values of each measure):
%         [dataset/]sessions-full/render_<sub>_<ses>.pdf
%       (summary page with the best image of each selected type, the scans,
%       and the surfaces of the session), and the summary page, the
%       anatomical rows (scan, label map, atlas, normalized GM), and the
%       anatomical surfaces (T1w intensity, atlas, thickness, curvature,
%       depth) of each session as PNG:
%         [dataset/]session-overview/<sub>_<ses>.png
%         [dataset/]session-anat/<sub>_<ses>.png
%         [dataset/]session-anat/surf_<sub>_<ses>.png
%       The pages of these reports have the subject and session, sex and
%       age, scanner, and processing level in the title (see reportTitle)
%       and short scan headers (prefix, acq, task, and run entities, and the
%       image type in the color of the power mean of the SQR and the scan
%       setup rating SSR, see nameText and setupRatings). A report of the
%       subject with its longitudinal data is not available.
%   rows/  .. slice row of each scan without text as separate image
%             (e.g. for a later interactive HTML report)
%   cache/ .. sampled slices of each scan (see renderScanSlices)
%  The A4 portrait format of SPM is used. It allows to compare multiple
%  pages on one screen and limits the number of output pages.
%  4D data is represented by the denoised average of its first volumes of
%  the QC (see cat_io_dcm2bids_qc), otherwise by its first volume. The
%  denoised average is not rendered as own image type, realigned 4D data
%  (prefix r) not at all, as it equals its scan, as well as field maps
%  (fmap) and the normalized FA (wFA, for voxel-based analyses).
%  The DTI maps of cat_io_dcm2bids_pp_dwi (FA, the direction-encoded color
%  map DEC, and MD, AD, and RD for opts.dtimaps > 1) are rendered as own
%  image types (e.g. dwi/dwi_FA) with fixed intensity windows (FA 0-1,
%  diffusivities 0-0.003 mm2/s, see renderWindow), the DEC map in color
%  (principal direction in head orientation: x red, y green, z blue, with
%  the FA as brightness).
%  Composite images are rendered as own image types (e.g. for the subject
%  report): the DEC map on the darkened bias-corrected image of the
%  segmentation of the session (e.g. dwi_DECt1w, FA as opacity, the DEC map
%  in the space of the T1w by the non-linear coregistration if available,
%  see toT1w in cat_io_dcm2bids_pp_anat, with the abbreviations of the
%  major WM tracts of the hcp1065 atlas of the T1w in the slices and their
%  FA in the information panel, see majorTracts in cat_io_dcm2bids_pp_anat),
%  the atlas label map of the segmentation (lotter2025 GM regions with the
%  FreeSurfer colors and the GM as opacity, the abbreviations of the larger
%  GM regions in the slices of the scan rows, see sliceLabels, and the
%  volumes of the lobes in the information panel, see lobeVolumes in
%  cat_io_dcm2bids_pp_anat), the quick surfaces of the T1w (see
%  cat_io_dcm2bids_pp_surf) with its intensity, thickness, curvature,
%  sulcal depth, and atlas regions (with the abbreviations of the larger
%  visible regions), with the superficial WM directions of the DEC map, and
%  with the mean EPI of the rs-fMRI (left, top, and right view in MNI
%  orientation instead of the slices, sulci darkened by the depth, the
%  values of the lobes in the information panel, see surfComposite,
%  surfaceViews, and surfaceLobes), and the mean EPI with the network of the
%  rs-fMRI (bold_conn: schematic network as vector graphics on the pages,
%  i.e. axial slices with the 7 networks of both hemispheres, sagittal
%  slices with the parts of the networks (hemispheres averaged, ring for
%  the connectivity between the hemispheres), both at schematic positions
%  where the edges do not pass other nodes, and the matrix of the
%  connectivity within and between the
%  networks instead of the coronal slice, nodes by the connectivity within
%  and edges by the connectivity between them, and the segregation of each
%  network in the legend, see networkGeometry). DWI and fMRI scans with a
%  coregistration to the T1w of their preprocessing (see coregAnat in
%  cat_io_dcm2bids_pp_anat) use the registration of the T1w and this
%  coregistration (e.g. after a repositioning of the subject), i.e. the
%  images are aligned by the rigid coregistration and the affine
%  registration of the session (the DEC composite by the non-linear
%  coregistration, without normalization), as well as other scans that
%  are not aligned with the anatomical scan of the session (coregistration
%  of the alignment test in their QC JSON, see scannerAlignment in
%  cat_io_dcm2bids_pp_anat).
%
%  cat_io_dcm2bids_render(PBIDS,Preport,ropts)
%
%  PBIDS     .. main BIDS directory (e.g. outdir/study/BIDS/BIDS)
%  Preport   .. output directory (e.g. outdir/study/BIDS-report/render/BIDS)
%  ropts     .. render options (defaults in brackets, see the opts.render
%                fields of cat_io_dcm2bids_defaults)
%   .source    .. 1-raw data, 2-derivatives (catDCM2BIDS), 3-both  (3)
%   .sessions  .. 1-only the first session per subject, 0-all sessions (0)
%   .slicemode .. 'mni'      - affine registration, i.e., also scaled (default)
%                 'mnirigid' - rigid part of the registration (original size)
%   .sort      .. order of the scans in R1 and R2:
%                 'name' - by subject and session name (default)
%                 'SQR'  - subjects by their worst quality rating (worst
%                          first), the sessions of a subject stay together
%                 (the order by rating can differ between image types)
%   .slices    .. R1 slices as [orientation position] rows with orientation
%                 3-axial, 2-coronal, 1-sagittal and MNI position in mm
%                 ([3 10; 2 0; 1 0], sagittal x=0 of EPI images at x=+30),
%                 empty for no R1 (also as structure array with the fields
%                 orient and pos)
%   .tiles     .. R1 tiles per page: [3 4], [4 5], [5 7], or [6 8] ([4 5])
%   .rows      .. R2 scan-row pages (1)
%   .subjects  .. R3 subject and session reports (1)
%   internal:
%   .infoside  .. side of the information panel in R2/R3: 'left' or 'right'
%                 ('left', i.e., a row reads like a table row: identity,
%                 quality, and then the images)
%   .rowimg    .. write the slice row of each scan as image (1)
%   .cache     .. use and write the slice cache (1)
%   .fov       .. in-plane field of view in mm (200)
%   .res       .. in-plane resolution in mm (default 300/dpi, i.e., 1 mm
%                 for 300 dpi and 0.5 mm for 600 dpi)
%   .interp    .. interpolation: 0-nearest neighbor, 1-trilinear, 2-7 B-spline
%                 degree (default: trilinear for dpi<=300 (fast), otherwise
%                 4th degree B-spline for the finer sampling (slower))
%   .dpi       .. print resolution (300)
%   .subfilter .. only the subject and session reports (R3) of these
%                 subjects (BIDS labels, e.g. sub-01) with the slice cache
%                 and the slice rows for R1/R2, e.g. of a subject package of
%                 a parallel process (see cat_io_dcm2bids_parallel), whereas
%                 R1/R2 of all subjects are rendered after all packages ({})
%   .dbdir     .. database directory with the derivatives index, i.e. the
%                 derivatives that were not exported to the BIDS
%                 derivatives (opts.preprocessing = 1, see registerDerivative
%                 in cat_io_dcm2bids_helper) are rendered from the database
%                 as if they were exported ('' - catDCM2BIDSdb of the output
%                 directory of PBIDS if available)
%
%  The intensities of a scan are scaled for all its slices together
%  (1-99% percentile) to keep the slices of a scan comparable. The colored
%  lines show the coordinate planes of the original (scanner) space, i.e.,
%  x=0 (light red), y=0 (green), and z=0 (blue), not for derived anatomical
%  images (e.g. the label map c0 or the normalized GM mwc1). Labels are colored by the
%  overall quality rating SQR. Unreadable (e.g. corrupted) files give
%  black tiles ('read error').

  % defaults of the render options (see cat_io_dcm2bids_defaults)
  def = cat_io_dcm2bids_defaults;
  def = def.opts.render;
  if ~exist('ropts','var'), ropts = struct(); end
  if isfield(ropts,'orient') || isfield(ropts,'slice')
    warning('cat_io_dcm2bids_render:oldopts', ...
      'The render options "orient" and "slice" were replaced by "slices" and are ignored.');
    ropts = rmfield(ropts,intersect(fieldnames(ropts),{'orient','slice'}));
  end
  % the slice list is handled separately as cat_io_checkinopt does not
  % replace matrices by structures (and keeps the default for empty input)
  if isfield(ropts,'slices'), slices = renderSliceList(ropts.slices); ropts = rmfield(ropts,'slices'); else, slices = def.slices; end
  ropts = cat_io_checkinopt(ropts,def);
  ropts.slices = slices;
  ropts.rows   = ropts.rows > 0;  % former option with two rows (2)
  % the sampling resolution follows the print resolution (300 dpi - 1 mm),
  % i.e., only higher resolutions use the slower B-spline interpolation
  if isempty(ropts.res),    ropts.res    = 300 / ropts.dpi; end
  if isempty(ropts.interp), ropts.interp = 1 + 3*(ropts.dpi > 300); end

  if numel(ropts.tiles)~=2 || ~any( all( [3 4; 4 5; 5 7; 6 8] == ropts.tiles(:)' , 2 ) )
    error('cat_io_dcm2bids_render:tiles','Tiles has to be [3 4], [4 5], [5 7], or [6 8].');
  end
  if ~isempty(ropts.slices) && ( size(ropts.slices,2)~=2 || ...
     ~all(ismember(ropts.slices(:,1),1:3)) || ~all(isfinite(ropts.slices(:,2))) )
    error('cat_io_dcm2bids_render:slices',['Slices have to be [orientation position] rows ' ...
      'with orientation 3 (axial), 2 (coronal), or 1 (sagittal).']);
  end
  if ~any(strcmp(ropts.slicemode,{'mni','mnirigid'}))
    error('cat_io_dcm2bids_render:slicemode','Slicemode has to be ''mni'' or ''mnirigid''.');
  end
  if ~any(strcmpi(ropts.sort,{'name','SQR'}))
    error('cat_io_dcm2bids_render:sort','Sort has to be ''name'' or ''SQR''.');
  end
  if ~any(strcmp(ropts.infoside,{'left','right'}))
    error('cat_io_dcm2bids_render:infoside','Infoside has to be ''left'' or ''right''.');
  end
  if ~exist(PBIDS,'dir'), return; end

  % derivatives index of the database (see sourceFile)
  if isempty(ropts.dbdir), ropts.dbdir = databaseDir(PBIDS); end
  Ddb = cat_io_dcm2bids_helper('derivativeIndex',ropts.dbdir);
  sourceFile('',Ddb);

  % all slices (K) of R1 and of the scan rows of R2/R3 to sample each scan
  % only once (the sagittal slice of EPI images at x=+30, see epiSlices)
  rowslices = [3 10; 1 0; 2 0];
  userows   = ropts.rows || ropts.subjects || ropts.rowimg;
  K = unique([ropts.slices; rowslices(1:3*userows,:)],'rows','stable');
  if isempty(K), return; end

  % common render settings
  G.pw  = 21; G.ph = 29.7;                                % A4 portrait (as SPM) in cm
  G.ovc = [1 0.25 0.25; 0.25 1 0.25; 0.35 0.55 1];        % overlay colors of the x/y/z-planes
  G.orientnam = {'sagittal','coronal','axial'}; G.axisnam = 'xyz';
  MarkColor   = cat_io_colormaps('marks+',40);            % quality colors (as command line)
  G.col2mark  = @(val) min(1,max(0,MarkColor(min(size(MarkColor,1)-3, ...
    max(1,floor( val/9.5 * size(MarkColor,1)))),:)));


  %% find and describe images
  % (with the derivatives that are only in the database, see sourceFile)
  P  = cat_vol_findfiles(PBIDS,'*sub-*.nii*');
  Pv = keys(Ddb); Pv = Pv(strncmp(Pv,[PBIDS filesep],numel(PBIDS)+1));
  Pv = Pv(~cellfun(@(f) exist(f,'file')>0,Pv));
  P  = [P(:); Pv(:)];
  P = P( ~cellfun('isempty',regexp(P,'\.nii(\.gz)?$','once')) );
  P = P( cellfun('isempty',regexp(spm_file(P,'filename'),'^catDCM2BIDS(qc|dwi_wFA|dwi_DECt1w|dwimix_wFA|dwimix_DECt1w)_','once')) ); % QC maps (shown with their scan), wFA (analyses), and DECt1w (composite)
  P = P( cellfun('isempty',regexp(spm_file(P,'filename'),'^rsub-','once')) );          % realigned 4D data (equals its scan)
  P = P( cellfun('isempty',regexp(spm_file(P,'filename'),'^hcp1065_','once')) );       % WM tracts (labels of the DEC composite)
  P = P( cellfun('isempty',regexp(P,'[\\/]fmap[\\/][^\\/]*$','once')) );                   % field maps
  isderiv = cat_io_contains(P,[filesep 'derivatives' filesep]);
  P = P( ~isderiv | cat_io_contains(P,[filesep 'derivatives' filesep 'catDCM2BIDS' filesep]) ); % (no derivatives of other pipelines)
  isderiv = cat_io_contains(P,[filesep 'derivatives' filesep]);
  switch ropts.source
    case 1, P = P(~isderiv); isderiv = isderiv(~isderiv);
    case 2, P = P( isderiv); isderiv = isderiv( isderiv);
  end
  if ~isempty(ropts.subfilter) % (subject packages, see cat_io_dcm2bids_parallel)
    psub = cellfun(@(f) regexp(f,'sub-[^_]+','match','once'),spm_file(P,'filename'),'UniformOutput',false);
    P    = P(ismember(psub,cellstr(ropts.subfilter))); isderiv = isderiv(ismember(psub,cellstr(ropts.subfilter)));
  end
  if isempty(P), return; end

  F = struct('file',P,'name','','bidsname','','prefix','','sub','','ses','','dataset','', ...
    'datatype','','subtype','','group','','json','','SQR',nan,'QR',[],'T',[],'reg',[], ...
    'readerr',0,'dim',[],'vx',[],'nvol',nan,'qcmaps',struct(),'qcused',0,'pp',[],'kind','','under','','over','','Tu',[], ...
    'seg',[],'dwi','','c0','','foreign','','t1other','','lab',{{}},'summary',0,'hist',[],'dwiset',[],'level',nan);
  for fi = 1:numel(P)
    [pp,ff]  = fileparts(P{fi});
    ff       = regexprep(ff,'\.nii$','');
    si       = strfind(ff,'sub-');
    prefix   = regexprep(regexprep(ff(1:si(1)-1),'_$',''),{'^catDCM2BIDSdwimix_','^catDCM2BIDS(dwi|rsfmri)_'},{'mix',''}); % (e.g. FA, mixFA of the mixed DTI, or mean)
    bidsname = ff(si(1):end);
    F(fi).name = ff; F(fi).bidsname = bidsname; F(fi).prefix = prefix;

    % BIDS entities
    tok = regexp(bidsname,'sub-([^_]+)','tokens','once'); F(fi).sub = ['sub-' tok{1}];
    tok = regexp(bidsname,'ses-([^_]+)','tokens','once');
    if ~isempty(tok), F(fi).ses = ['ses-' tok{1}]; end
    parts = strsplit(bidsname,'_');
    F(fi).datatype = spm_file(pp,'basename');
    F(fi).subtype  = lower(parts{end});
    % other image parts (e.g. phase) and inversions (MP2RAGE) as own types
    tok = regexp(bidsname,'_(part-(?:phase|real|imag)|inv-\d+)(?=_)','tokens');
    for ti = 1:numel(tok), F(fi).subtype = [F(fi).subtype '_' tok{ti}{1}]; end
    if ~isempty(prefix), F(fi).subtype = [F(fi).subtype '_' prefix]; end

    % dataset (protocol subdirectory) relative to the main BIDS directory
    si     = strfind(P{fi},[filesep 'sub-']);
    root   = P{fi}(1:si(1)-1);
    reldir = pp(numel(root)+2:end);
    if isderiv(fi), droot = root; rroot = fileparts(fileparts(root)); else, droot = cat_io_dcm2bids_helper('derivativesDir',root); rroot = root; end
    dataset = regexprep(root(min(numel(root),numel(PBIDS)+2):end), ...
      ['(^|' regexptranslate('escape',filesep) ')derivatives.*$'],'');
    if strcmp(root,PBIDS), dataset = ''; end
    F(fi).dataset = dataset;
    F(fi).group   = fullfile(dataset,F(fi).datatype,F(fi).subtype);
    F(fi).json    = fullfile(rroot,reldir,[bidsname '.json']);  % sidecar of the raw scan

    % session registration (world to MNI), whereas spatially normalized
    % derivatives (prefix w or mw, e.g. wc1/mwc1 of SPM or wp1/mwp1 of CAT)
    % are already in MNI space (identity)
    if ~isempty(regexp(prefix,'^m?w','once'))
      F(fi).T   = eye(4);
      F(fi).reg = struct('method','template','ll',nan,'imat',spm_imatrix(eye(4)),'SOR',nan);
    else
      if isempty(F(fi).ses), sesname = F(fi).sub; else, sesname = [F(fi).sub '_' F(fi).ses]; end
      Paff = fullfile(droot,fileparts(reldir),['catDCM2BIDSaffine_' sesname '.json']);
      if exist(Paff,'file')
        try
          A = cat_io_json(Paff);
          if strcmp(ropts.slicemode,'mni'), T = A.Affine; else, T = A.Rigid; end
          if isnumeric(T) && isequal(size(T),[4 4])
            F(fi).T   = double(T);
            F(fi).reg = struct('method',A.method,'ll',A.ll,'imat',spm_imatrix(double(A.Affine)),'SOR',nan);
            if isfield(A,'qualityrating') && isfield(A.qualityrating,'SOR') && isnumeric(A.qualityrating.SOR)
              F(fi).reg.SOR = double(A.qualityrating.SOR); % session orientation rating
            end
          end
        end
      end
    end

    % denoised average of 4D data of the QC (see cat_io_dcm2bids_qc), but
    % not of phase images (e.g. part-phase or phasediff)
    if ~isderiv(fi) && isempty(regexp(bidsname,'_part-phase_|_phase(diff|1|2)$','once'))
      Pm = niiOf(fullfile(droot,reldir,['catDCM2BIDSqc_denoisedavg_' bidsname]));
      if ~isempty(Pm), F(fi).qcmaps.denoisedavg = Pm; end
    end

    % results of the DTI and rs-fMRI preprocessing of the scan (see
    % cat_io_dcm2bids_pp_dwi/_rsfmri): the coregistration to the T1w, i.e.
    % the scan and its maps in the space of the scan use the registration of
    % the T1w and the coregistration (e.g. after a repositioning of the
    % subject), and the global values (information panel)
    pps = {'dwi','rsfmri'}; if startsWith(prefix,'mix'), pps = {'dwimix'}; end % (mixed DTI, see cat_io_dcm2bids_pp_dwi)
    ppcoreg = false;
    for pp = pps
      Pj = fullfile(droot,reldir,['catDCM2BIDS' pp{1} '_' bidsname '.json']);
      if exist(Pj,'file')
        try
          F(fi).pp = cat_io_json(Pj);
          if isempty(regexp(prefix,'^m?w','once')) && isfield(F(fi).pp,'coreg') && ...
              isnumeric(F(fi).pp.coreg) && isequal(size(F(fi).pp.coreg),[4 4])
            % (the T1w of another session, i.e. a session without anatomical
            % scan, with the registration of the session of the T1w,
            % otherwise the registration of the session by the coregistration,
            % see coregSessionAffine in cat_io_dcm2bids_pp_anat)
            so = regexp(otherT1w(F(fi)),'_(ses-[^_]+)_','tokens','once');
            if ~isempty(so)
              T2 = sessionTransform(fullfile(droot,F(fi).sub,so{1},['catDCM2BIDSaffine_' F(fi).sub '_' so{1} '.json']),ropts);
              if ~isempty(T2), F(fi).T = T2 * double(F(fi).pp.coreg); ppcoreg = true; end
            elseif ~isempty(F(fi).T)
              F(fi).T = F(fi).T * double(F(fi).pp.coreg); ppcoreg = true;
            end
          end
        end
      end
    end

    % segmentation (TIV and relative volumes, see cat_io_dcm2bids_pp_anat)
    % of the label map and the normalized GM, and the diffusion directions
    % of the b-value shells of DWI scans and their maps (bval of the scan)
    if any(strcmp(prefix,{'c0','mwc1','lotter2025'})) || (isempty(prefix) && strcmp(F(fi).datatype,'anat')) % (T1w: lateral ventricles)
      Ps = fullfile(droot,reldir,['catDCM2BIDSsegus_' bidsname '.json']);
      if exist(Ps,'file'), try, F(fi).seg = cat_io_json(Ps); end, end %#ok<TRYNC>
      if strcmp(prefix,'mwc1') && isstruct(F(fi).seg), F(fi).seg.jacobian = meanJacobian(P{fi}); end
    end
    % label map of the segmented anatomical scan for the scan and its bias-
    % corrected image (intensity window of the WM, see renderScanSlices)
    if strcmp(F(fi).datatype,'anat') && any(strcmp(prefix,{'','m','lotter2025'}))
      F(fi).c0 = niiOf(fullfile(droot,reldir,['c0' bidsname]));
    end
    % atlas label map of the segmentation (see regionalVolumes in
    % cat_io_dcm2bids_pp_anat): colored GM regions (lotter2025) on the
    % bias-corrected image (otherwise the scan) with the registration of
    % the session
    if strcmp(F(fi).datatype,'anat') && strcmp(prefix,'lotter2025')
      F(fi).kind  = 'atlas'; F(fi).Tu = F(fi).T;
      F(fi).under = niiOf(fullfile(droot,reldir,['m' bidsname]));
      if isempty(F(fi).under), F(fi).under = niiOf(fullfile(rroot,reldir,bidsname)); end
    end
    if strcmp(F(fi).datatype,'dwi')
      Pb = regexprep(F(fi).json,'\.json$','.bval');
      if exist(Pb,'file'), try, F(fi).dwi = shellString(load(Pb)); end, end %#ok<TRYNC>
      F(fi).dwiset = dwiSetup(fileparts(F(fi).json),bidsname);
    end
    % processing level of the DTI and rs-fMRI (see levelParameters in
    % cat_io_dcm2bids_pp_anat, page title of the session reports)
    if isstruct(F(fi).pp) && isfield(F(fi).pp,'method') && isfield(F(fi).pp.method,'level') && isnumeric(F(fi).pp.method.level)
      F(fi).level = double(F(fi).pp.method.level(1));
    end

    % quality ratings and the coregistration of scans that are not aligned
    % with the anatomical scan of the session (e.g. after a repositioning of
    % the subject, see scannerAlignment in cat_io_dcm2bids_pp_anat), if the
    % scan has no coregistration of its preprocessing
    Pqc = fullfile(droot,reldir,['catDCM2BIDSqc_' bidsname '.json']);
    if exist(Pqc,'file')
      try
        QC = cat_io_json(Pqc);
        if ~ppcoreg && ~isempty(F(fi).T) && isempty(regexp(prefix,'^m?w','once')) && isfield(QC,'alignment') && ...
            isfield(QC.alignment,'coreg') && isnumeric(QC.alignment.coreg) && isequal(size(QC.alignment.coreg),[4 4])
          F(fi).T = F(fi).T * double(QC.alignment.coreg);
        end
        F(fi).QR = QC.qualityrating;
        SQR = QC.qualityrating.SQR;
        if isnumeric(SQR) && isscalar(SQR) && isfinite(SQR), F(fi).SQR = double(SQR); end % e.g. empty if QC failed
      end
    end
  end
  % derivatives of the database without their raw scan (e.g. of former
  % runs with other BIDS names)
  idb = find(ismember({F.file},Pv));
  F(idb(~arrayfun(@(f) exist(f.json,'file')>0,F(idb)))) = [];
  if isempty(F), return; end


  % sessions without anatomical scan: the T1w of another session (BIDS
  % name) for all images of the session that rely on it, i.e. the DTI and
  % rs-fMRI results of the session (method.T1w_other_session, see otherT1w)
  % and the scans with the registration of the session by their
  % coregistration (see coregSessionAffine in cat_io_dcm2bids_pp_anat),
  % shown as warning (see anatOther)
  t1o = containers.Map('KeyType','char','ValueType','char');
  for fi = 1:numel(F), t1 = otherT1w(F(fi)); if ~isempty(t1), t1o([F(fi).dataset '|' F(fi).sub '|' F(fi).ses]) = t1; end, end
  for fi = 1:numel(F)
    key = [F(fi).dataset '|' F(fi).sub '|' F(fi).ses];
    if isKey(t1o,key) && (~isempty(otherT1w(F(fi))) || (isstruct(F(fi).reg) && startsWith(F(fi).reg.method,'coreg ')))
      F(fi).t1other = t1o(key);
    end
  end

  %% composite images (own image types, e.g. for the subject report): the
  % DEC map on the bias-corrected image of the segmentation of the session
  % (see method.T1w of the DTI) as underlay with its own registration (e.g.
  % dwi_DECt1w), where the DEC map in the space of the T1w (non-linear
  % coregistration, see toT1w in cat_io_dcm2bids_pp_anat) is used if
  % available (otherwise the DEC map of the scan with the rigid
  % coregistration), the mean EPI with the network of the rs-fMRI
  % (bold_conn), and the quick surfaces of the T1w (see surfComposite)
  Fc = F([]);
  for fi = 1:numel(F)
    pp = fileparts(F(fi).file);
    switch F(fi).prefix
      case {'DEC','mixDEC'} % (DEC map of a scan or of the mixed DTI)
        if isstruct(F(fi).pp) && isfield(F(fi).pp,'method') && isfield(F(fi).pp.method,'T1w') && ~isempty(F(fi).pp.method.T1w)
          ba = regexprep(char(F(fi).pp.method.T1w),'\.nii$','');
          Fm = F(strcmp({F.prefix},'m') & strcmp({F.bidsname},ba) & strcmp({F.dataset},F(fi).dataset));
          if ~isempty(Fm) && ~isempty(Fm(1).T)
            st = regexp(ba,'_([^_]+)$','tokens','once'); % suffix of the underlay (e.g. T1w)
            C  = composite(F(fi),'dec',Fm(1).file,'',[F(fi).prefix lower(st{1})]); C.Tu = Fm(1).T;
            C.c0 = Fm(1).c0; % (window of the underlay by its WM, see renderScanSlices)
            C.over = niiOf(fullfile(fileparts(Fm(1).file),['hcp1065_' ba])); % (WM tracts of the T1w, labels)
            pf = 'catDCM2BIDSdwi'; if strcmp(F(fi).prefix,'mixDEC'), pf = 'catDCM2BIDSdwimix'; end
            Pt = niiOf(fullfile(pp,[pf '_DECt1w_' F(fi).bidsname]));
            if ~isempty(Pt), C.file = Pt; C.T = Fm(1).T; end % (DEC map in the space of the T1w)
            Fc(end+1) = C; %#ok<AGROW>
            % superficial WM directions on the surfaces of the T1w (DEC map in
            % its space, otherwise of the scan by the coregistration)
            if ~isempty(surfFiles(Fm(1)))
              Pd = Pt; if isempty(Pd), Pd = F(fi).file; end
              Fc(end+1) = surfComposite(F(fi),Fm(1),Pd,[F(fi).prefix 'surf']); %#ok<AGROW>
            end
          end
        end
      case 'mean'
        Pc = fullfile(pp,['catDCM2BIDSrsfmri_conn_' F(fi).bidsname '.tsv']);
        if exist(sourceFile(Pc),'file'), Fc(end+1) = composite(F(fi),'conn','',Pc,'conn'); end %#ok<AGROW>
        % mean EPI on the surfaces of the T1w (by the coregistration of the rs-fMRI)
        if isstruct(F(fi).pp) && isfield(F(fi).pp,'coreg') && isfield(F(fi).pp,'method') && isfield(F(fi).pp.method,'T1w')
          ba = regexprep(char(F(fi).pp.method.T1w),'\.nii$','');
          Fm = F(strcmp({F.prefix},'m') & strcmp({F.bidsname},ba) & strcmp({F.dataset},F(fi).dataset));
          if ~isempty(Fm) && ~isempty(Fm(1).T) && ~isempty(surfFiles(Fm(1)))
            Fc(end+1) = surfComposite(F(fi),Fm(1),F(fi).file,'meansurf'); %#ok<AGROW>
          end
        end
      case 'm' % (bias-corrected T1w of the segmentation: its quick surfaces, see cat_io_dcm2bids_pp_surf)
        if strcmp(F(fi).datatype,'anat') && ~isempty(F(fi).T) && ~isempty(surfFiles(F(fi)))
          for tag = {'surfT1w','surfthickness','surfcurvature','surfdepth','surfatlas'}
            Fc(end+1) = surfComposite(F(fi),F(fi),'',tag{1}); %#ok<AGROW>
          end
        end
    end
  end
  F = [F(:); Fc(:)];


  %% render each group (image type)
  % To keep the graphics load low (the interactive desktop crashed with many
  % axes), all tiles of a page are composed into one RGB image that is shown
  % in one axes, and one invisible figure is used for all pages.
  n  = round(ropts.fov / ropts.res);                         % slice size in pixel
  fh = figure('Visible','off','Color','k','InvertHardcopy','off','MenuBar','none', ... % keep the black page and white text in print (e.g. R2023b inverts them)
    'ToolBar','none','Units','centimeters','Position',[1 1 G.pw G.ph], ...
    'PaperUnits','centimeters','PaperSize',[G.pw G.ph],'PaperPosition',[0 0 G.pw G.ph]);
  fhclean = onCleanup(@() close(fh));
  Pcache  = @(F) fullfile(Preport,F.group,'cache',[F.name '.mat']);

  [groups,~,gid] = unique({F.group});
  for gi = 1:numel(groups)
    Fg = renderSortScans(F(gid==gi),ropts);
    % slices of the image type (Kg) with the slices of R1 (k1) and of the scan rows (k2)
    Kg = unique(epiSlices(Fg(1),K),'rows','stable');
    [~,k1] = ismember(unique(epiSlices(Fg(1),ropts.slices),'rows','stable'),Kg,'rows');
    [~,k2] = ismember(epiSlices(Fg(1),rowslices),Kg,'rows');

    % prepare output directory (remove old pages, not for the subject
    % packages that only fill the cache, see ropts.subfilter)
    Pout = fullfile(Preport,groups{gi});
    if ~exist(Pout,'dir'), mkdir(Pout); end
    if isempty(ropts.subfilter)
      Pold = cat_vol_findfiles(Pout,'render_*.png',struct('depth',0));
      for oi = 1:numel(Pold), delete(Pold{oi}); end
    end

    % sample all slices of each scan once (or load them from the cache)
    Y = zeros(n,n,size(Kg,1),numel(Fg),'uint8'); Yov = Y; Yc = cell(1,numel(Fg)); nnew = 0;
    for fi = 1:numel(Fg)
      S = renderScanSlices(Fg(fi),Kg,ropts,Pcache(Fg(fi)));
      Y(:,:,:,fi) = S.Y; Yov(:,:,:,fi) = S.Yov; Yc{fi} = S.C; nnew = nnew + S.new; Fg(fi).lab = S.lab;
      Fg(fi).readerr = S.readerr; Fg(fi).dim = S.dim; Fg(fi).vx = S.vx; Fg(fi).nvol = S.nvol; Fg(fi).qcused = S.qc; Fg(fi).hist = S.hist;

      % slice row without text (e.g. for a later HTML report)
      if ropts.rowimg
        Prow = fullfile(Pout,'rows',[Fg(fi).name '_row.png']);
        if S.new || ~exist(Prow,'file')
          if ~exist(fileparts(Prow),'dir'), mkdir(fileparts(Prow)); end
          Yr = cell(1,3);
          for ci = 1:3, Yr{ci} = renderTileRGB(S.Y(:,:,k2(ci)),S.Yov(:,:,k2(ci)),G.ovc,colorSlice(Yc,fi,k2(ci))); end
          imwrite(cat(2,Yr{:}),Prow);
        end
      end
    end

    np1 = 0; np2 = 0;
    if ~isempty(ropts.subfilter), continue; end % (R1/R2 of all subjects after all packages)
    if ~isempty(k1)
      np1 = renderOverviewPages(fh,Fg,Y(:,:,k1,:),Yov(:,:,k1,:),colorSlices(Yc,k1),Kg(k1,:),groups{gi},Pout,ropts,G);
    end
    if ropts.rows
      Fr = Fg; for fi = 1:numel(Fr), Fr(fi).lab = Fr(fi).lab(k2); end % (labels of the row slices)
      np2 = renderRowPages(fh,Fr,Y(:,:,k2,:),Yov(:,:,k2,:),colorSlices(Yc,k2),Kg(k2,:),groups{gi}, ...
        fullfile(Pout,['render_' Fg(1).subtype '_rows_p%02d.png']),0,ropts,G);
    end
    cat_io_cprintf('blue',sprintf('  Rendered %4d images (%4d new) in %3d overview and %3d row page(s): %s\n', ...
      numel(Fg), nnew, np1, np2, Pout));
  end

  % remove the pages of image types of former runs that are not rendered
  % anymore (e.g. maps of former versions), i.e. other directories with a
  % slice cache (and their then empty datatype directories), only if all
  % images were rendered (raw images and derivatives, ropts.source = 3)
  Pc = {}; if ropts.source == 3 && isempty(ropts.subfilter), Pc = cat_vol_findfiles(Preport,'cache',struct('dirs',1)); end
  for ci = 1:numel(Pc)
    Pg = fileparts(Pc{ci});
    if strncmp(Pg,Preport,numel(Preport)) && ~any(endsWith(Pg,strcat(filesep,groups))) % (keeps all rendered groups)
      rmdir(Pg,'s'); Pp = fileparts(Pg); D = dir(Pp);
      if ~strcmp(Pp,Preport) && all(ismember({D.name},{'.','..'})), rmdir(Pp); end
    end
  end


  %% session reports (all scans of each session of a subject in the order
  % of the subject perspective, slices from the cache)
  if ropts.subjects
    [subs,~,sid] = unique(strcat({F.dataset},'|',{F.sub}));
    for si = 1:numel(subs)
      [Fs,Y,Yov,Yc,Ks] = subjectSlices(renderSubjectOrder(F(sid==si),ropts),rowslices,ropts,Pcache,n);
      [Fu,Yu,Yuov,Yuc,Ku] = subjectSlices(surfaceOrder(F(sid==si),ropts),rowslices,ropts,Pcache,n); % (surfaces)
      if isempty(Fs), continue; end
      % outputs of former versions: the subject pages (subjects/p##_<sub>.png
      % and surf_p##_<sub>.png, replaced by the session reports) and the
      % session PDFs in sessions/ (now sessions-full/), with their then empty
      % directories, and the session PNGs of the subject of former runs
      Pd = fullfile(Preport,Fs(1).dataset);
      Pold = [dir(fullfile(Pd,'subjects',['p*_' Fs(1).sub '.png'])); dir(fullfile(Pd,'subjects',['surf_p*_' Fs(1).sub '.png'])); ...
        dir(fullfile(Pd,'subjects',['render_' Fs(1).sub '.pdf'])); dir(fullfile(Pd,'sessions',['render_' Fs(1).sub '_*.pdf'])); ...
        dir(fullfile(Pd,'session-overview',[Fs(1).sub '_*.png'])); dir(fullfile(Pd,'session-anat',[Fs(1).sub '_*.png'])); ...
        dir(fullfile(Pd,'session-anat',['surf_' Fs(1).sub '_*.png']))];
      for oi = 1:numel(Pold), delete(fullfile(Pold(oi).folder,Pold(oi).name)); end
      for d = {'subjects','sessions'}
        D = dir(fullfile(Pd,d{1})); if ~isempty(D) && all(ismember({D.name},{'.','..','.DS_Store'})), rmdir(fullfile(Pd,d{1}),'s'); end
      end
      % each session: the PDF of all its scans (sessions-full: summary page,
      % scans in the order of the subject perspective, and all surfaces),
      % the summary page as PNG (session-overview), and the anatomical rows
      % (scan, label map with the ventricles, atlas, normalized GM) and the
      % anatomical surfaces (T1w intensity, atlas, thickness, curvature,
      % depth) as PNG (session-anat, see sessionPNG), e.g. to compare the
      % sessions one after another
      [uses,~,ise] = unique({Fs.ses},'stable');
      for ei = find(~cellfun('isempty',uses(:)'))
        k    = find(ise(:)' == ei);
        Fse  = Fs(k); % (scans of the session for the page titles, e.g. the processing level of its DTI, see reportTitle)
        % sessions without anatomical scan: the anatomical rows (scan, label
        % map, normalized GM) of the T1w of another session that the DTI
        % and rs-fMRI of this session used (with a label and a warning, see
        % anatOther and renderInfoText)
        Fk = Fs;
        if ~any(strcmp({Fs(k).datatype},'anat'))
          t1 = unique(arrayfun(@otherT1w,Fs(k),'UniformOutput',false)); t1 = t1(~cellfun('isempty',t1));
          if ~isempty(t1)
            ka = find(strcmp({Fs.datatype},'anat') & strcmp({Fs.bidsname},t1{1}) & ~strcmp({Fs.ses},uses{ei}));
            if ~isempty(ka), [Fk(ka).foreign] = deal(uses{ei}); k = [ka k]; end
          end
        end
        Pout = fullfile(Pd,'sessions-full');
        if ~exist(Pout,'dir'), mkdir(Pout); end
        Ppdf = fullfile(Pout,['render_' Fs(1).sub '_' uses{ei} '.pdf']);
        if exist(Ppdf,'file'), delete(Ppdf); end
        ku = find(strcmp({Fu.ses},uses{ei})); % (surfaces of the session)
        % summary page of the session (see summaryScans), followed by the
        % scans and surfaces
        Fa = [reshape(Fk(k),[],1); reshape(Fu(ku),[],1)]; bi = summaryScans(Fa); np = 0;
        if ~isempty(bi)
          Ya = cat(4,Y(:,:,:,k),Yu(:,:,:,ku)); Yaov = cat(4,Yov(:,:,:,k),Yuov(:,:,:,ku)); Yac = [Yc(k) Yuc(ku)]; Ka = cat(3,Ks(:,:,k),Ku(:,:,ku));
          Fb = Fa(bi); [Fb.summary] = deal(1);
          np = renderRowPages(fh,Fb,Ya(:,:,:,bi),Yaov(:,:,:,bi),Yac(bi),Ka(:,:,bi), ...
            reportTitle(Fse,uses{ei},'',PBIDS),Ppdf,2,ropts,G);
          sessionPNG(fh,Fb,Ya(:,:,:,bi),Yaov(:,:,:,bi),Yac(bi),Ka(:,:,bi),reportTitle(Fse,uses{ei},'',PBIDS), ...
            fullfile(Pd,'session-overview'),[Fs(1).sub '_' uses{ei}],ropts,G);
          clear Ya Yaov Yac Ka
        end
        np = np + renderRowPages(fh,Fk(k),Y(:,:,:,k),Yov(:,:,:,k),Yc(k),Ks(:,:,k),reportTitle(Fse,uses{ei},'',PBIDS), ...
          Ppdf,2,ropts,G);
        ka = k(strcmp({Fk(k).datatype},'anat'));
        if ~isempty(ka)
          sessionPNG(fh,Fk(ka),Y(:,:,:,ka),Yov(:,:,:,ka),Yc(ka),Ks(:,:,ka),reportTitle(Fse,uses{ei},'anat',PBIDS), ...
            fullfile(Pd,'session-anat'),[Fs(1).sub '_' uses{ei}],ropts,G);
        end
        if ~isempty(ku)
          np = np + renderRowPages(fh,Fu(ku),Yu(:,:,:,ku),Yuov(:,:,:,ku),Yuc(ku),Ku(:,:,ku), ...
            reportTitle(Fse,uses{ei},'surfaces',PBIDS),Ppdf,2,ropts,G);
          kv = ku(strcmp({Fu(ku).datatype},'anat')); % (anatomical surfaces)
          if ~isempty(kv)
            sessionPNG(fh,Fu(kv),Yu(:,:,:,kv),Yuov(:,:,:,kv),Yuc(kv),Ku(:,:,kv),reportTitle(Fse,uses{ei},'surfaces',PBIDS), ...
              fullfile(Pd,'session-anat'),['surf_' Fs(1).sub '_' uses{ei}],ropts,G);
          end
        end
        cat_io_cprintf('blue',sprintf('  Rendered %4d images in %3d session page(s): %s\n',numel(k) + numel(ku),np,Ppdf));
      end
    end
  end
end
% =========================================================================
function [Fs,Y,Yov,Yc,Ks] = subjectSlices(Fs,rowslices,ropts,Pcache,n)
%subjectSlices. Slices (or surface views) of the scan rows of the scans Fs
%  of a subject report (rowslices of each scan, e.g. sagittal x=+30 for
%  EPI, see epiSlices) from the cache (see renderScanSlices with the cache
%  file Pcache(F)) with the slice size n, and the header information of
%  the scans.
  Y  = zeros(n,n,3,numel(Fs),'uint8'); Yov = Y; Yc = cell(1,numel(Fs)); Ks = zeros(3,2,numel(Fs));
  for fi = 1:numel(Fs)
    Ks(:,:,fi) = epiSlices(Fs(fi),rowslices);
    S = renderScanSlices(Fs(fi),Ks(:,:,fi),ropts,Pcache(Fs(fi)));
    Y(:,:,:,fi) = S.Y; Yov(:,:,:,fi) = S.Yov; Yc{fi} = S.C; Fs(fi).lab = S.lab;
    Fs(fi).readerr = S.readerr; Fs(fi).dim = S.dim; Fs(fi).vx = S.vx; Fs(fi).nvol = S.nvol; Fs(fi).qcused = S.qc; Fs(fi).hist = S.hist;
  end
end
% =========================================================================
function np = sessionPNG(fh,Fg,Y,Yov,Yc,K,ttl,Pout,name,ropts,G)
%sessionPNG. Scan rows of a session report (see renderRowPages) as PNG
%  pages <name>.png in the directory Pout (<name>_p##.png for several
%  pages), e.g. the summary page of each session in session-overview.
  if ~exist(Pout,'dir'), mkdir(Pout); end
  np = renderRowPages(fh,Fg,Y,Yov,Yc,K,ttl,fullfile(Pout,[name '_p%02d.png']),2,ropts,G);
  if np == 1, movefile(fullfile(Pout,[name '_p01.png']),fullfile(Pout,[name '.png']),'f'); end
end
% =========================================================================
function t = reportTitle(F,ses,tag,PBIDS)
%reportTitle. TeX title of the subject (ses empty) and session reports of
%  the images F (see renderRowPages): the dataset (gray), subject and
%  session (yellow), sex (M cyan, F red) and age (of the session in the
%  sessions table, otherwise of the participants table of the BIDS
%  directory) in brackets, the scanner ("by" manufacturer, model, and field
%  strength of the sidecar of the first scan of the session), the
%  processing level of the DTI and rs-fMRI (e.g. preview processing, see
%  levelParameters in cat_io_dcm2bids_pp_anat), and the tag (gray, e.g.
%  anat).
  esc = @(s) regexprep(s,'([_\\{}^])','\\$1');
  gry = '\color[rgb]{0.6 0.6 0.6}';
  root = PBIDS; if ~isempty(F(1).dataset), root = fullfile(PBIDS,F(1).dataset); end
  sub = F(1).sub; t = '';
  if ~isempty(F(1).dataset), t = [gry esc(F(1).dataset) '/']; end
  t = [t '\color[rgb]{1 0.85 0.2}' esc(sub)];
  if ~isempty(ses), t = [t '  ' esc(ses)]; end
  [sex,age] = participantInfo(root,sub,ses); sa = {};
  if strcmpi(sex,'M'), sa{end+1} = '\color[rgb]{0.35 0.85 1}M'; elseif strcmpi(sex,'F'), sa{end+1} = '\color[rgb]{1 0.4 0.4}F'; end
  if isfinite(age), sa{end+1} = sprintf('\\color[rgb]{1 1 1}%0.1f y',age); end
  if ~isempty(sa), t = [t '  ' gry '[' strjoin(sa,' ') gry ']']; end
  Fj = F; if ~isempty(ses), Fj = F(strcmp({F.ses},ses)); end
  sc = scannerName(Fj);
  if ~isempty(sc), t = [t '  ' gry 'by \color[rgb]{0.8 0.8 0.8}' esc(sc)]; end
  lv = [Fj.level]; lv = lv(isfinite(lv)); % (processing level of the DTI and rs-fMRI, see levelParameters in cat_io_dcm2bids_pp_anat)
  if ~isempty(lv)
    ln = {'high reliability','full quality','optimized','quick review','preview'};
    t = [t '  ' gry '(' ln{min(5,max(1,round(max(lv)) + 1))} ' processing)'];
  end
  if ~isempty(tag), t = [t '  ' gry tag]; end
end
% =========================================================================
function [sex,age] = participantInfo(root,sub,ses)
%participantInfo. Sex and age of the subject sub (participants.tsv of the
%  BIDS directory root) with the age of the session ses (sessions table of
%  the subject, if available).
  sex = ''; age = nan;
  T = readTSV(fullfile(root,'participants.tsv'));
  if ~isempty(T)
    r = find(strcmp(T(2:end,1),sub),1) + 1;
    if ~isempty(r)
      c = find(strcmpi(T(1,:),'sex'),1); if ~isempty(c), sex = T{r,c}; end
      c = find(strcmpi(T(1,:),'age'),1); if ~isempty(c), age = str2double(T{r,c}); end
    end
  end
  if ~isempty(ses)
    T = readTSV(fullfile(root,sub,[sub '_sessions.tsv']));
    if ~isempty(T)
      r = find(strcmp(T(2:end,1),ses),1) + 1; c = find(strcmpi(T(1,:),'age'),1);
      if ~isempty(r) && ~isempty(c) && isfinite(str2double(T{r,c})), age = str2double(T{r,c}); end
    end
  end
end
% =========================================================================
function T = readTSV(P)
%readTSV. Cell table of the TSV file P (header and rows, strings, empty if
%  not available).
  T = {};
  if ~exist(P,'file'), return; end
  try
    l = regexp(fileread(P),'\r?\n','split'); l = l(~cellfun('isempty',strtrim(l)));
    l = cellfun(@(x) strsplit(x,'\t','CollapseDelimiters',false),l,'UniformOutput',false);
    n = numel(l{1}); l = l(cellfun('length',l) == n); T = vertcat(l{:});
  catch
    T = {};
  end
end
% =========================================================================
function s = scannerName(F)
%scannerName. Scanner of the first image of F with a sidecar of its raw
%  scan (manufacturer, model, and field strength, e.g. Siemens Prisma 3T).
  s = '';
  for fi = 1:numel(F)
    if ~exist(F(fi).json,'file'), continue; end
    try, J = cat_io_json(F(fi).json); catch, continue; end
    str = {};
    for fn = {'Manufacturer','ManufacturersModelName'}
      if isfield(J,fn{1}) && ischar(J.(fn{1})) && ~isempty(strtrim(J.(fn{1}))), str{end+1} = strtrim(J.(fn{1})); end %#ok<AGROW>
    end
    if isfield(J,'MagneticFieldStrength') && isnumeric(J.MagneticFieldStrength) && ~isempty(J.MagneticFieldStrength)
      str{end+1} = sprintf('%gT',J.MagneticFieldStrength(1)); %#ok<AGROW>
    end
    if ~isempty(str), s = strjoin(str,' '); return; end
  end
end
% =========================================================================
function bi = summaryScans(Fs)
%summaryScans. Scans of the summary page of a subject (see
%  renderSubjectOrder and surfaceOrder): the best scan (lowest SQR, the
%  first for equal ratings) of each selected image type, i.e. the
%  anatomical scan of the segmentation, its atlas labels, normalized GM,
%  and the thickness of its quick surfaces (otherwise its label map), the
%  DEC map (of the mixed DTI if available), and the network of the rs-fMRI.
  st  = regexprep({Fs(~cellfun('isempty',regexp({Fs.subtype},'_c0$','once'))).subtype},'_c0$','');
  dec = {Fs(strcmp({Fs.kind},'dec')).subtype}; mix = dec(contains(dec,'mix')); if ~isempty(mix), dec = mix; end
  sf  = strcat(st,'_surfthickness'); if ~any(ismember({Fs.subtype},sf)), sf = strcat(st,'_c0'); end
  types = {st, strcat(st,'_lotter2025'), strcat(st,'_mwc1'), sf, dec, {'bold_conn'}}; bi = [];
  for ti = 1:numel(types)
    k = find(ismember({Fs.subtype},types{ti}));
    if isempty(k), continue; end
    q = [Fs(k).SQR]; q(isnan(q)) = inf; [~,m] = min(q); bi(end+1) = k(m); %#ok<AGROW>
  end
end
% =========================================================================
function str = shellString(b)
%shellString. Number of volumes of each b-value shell, e.g. '3x b0, 8x
%  b50, 64x b1200' (b-values rounded to 50, values within 10% combined, and
%  shells with less than 3 volumes counted to the closest shell).
  b = 50 * round(b(:)' / 50); u = unique(b); c = arrayfun(@(v) nnz(b == v),u);
  k = 1;
  while k < numel(u) % (combine values within 10%)
    if u(k) >= 200 && u(k+1) - u(k) <= 0.1 * u(k+1)
      [~,m] = max(c(k:k+1)); v = u(k + m - 1); u(k) = v; c(k) = c(k) + c(k+1); u(k+1) = []; c(k+1) = [];
    else
      k = k + 1;
    end
  end
  while numel(u) > 1 && any(c < 3) % (small shells to the closest shell)
    [~,k] = min(c); d = abs(u - u(k)); d(k) = inf; [~,m] = min(d);
    c(m) = c(m) + c(k); u(k) = []; c(k) = [];
  end
  str = strjoin(arrayfun(@(i) sprintf('%dx b%d',c(i),u(i)),1:numel(u),'UniformOutput',false),', ');
end
% =========================================================================
function np = renderOverviewPages(fh,Fg,Y,Yov,Yc,K,group,Pout,ropts,G)
%renderOverviewPages. R1 pages with one slice per scan in m x n tiles.
%  Y and Yov are the slices (n x n x slices x scans) of the slices K, Yc
%  the color slices of each scan (empty for gray-scale images). Each
%  tile shows the subject, the session with the quality rating SQR, and
%  the scan (BIDS entities besides the subject, session, and suffix, e.g.
%  the acquisition label with series number and protocol) in its header.
  nx = ropts.tiles(1); ny = ropts.tiles(2); nt = nx*ny;
  fs = [8 7 6 5]; fs = fs( all( [3 4; 4 5; 5 7; 6 8] == ropts.tiles(:)' , 2 ) ); % font size
  mg = 0.002; ht = 0.02; % margin and title height (normalized)
  tw = (1 - 2*mg) / nx * G.pw; th = (1 - 2*mg - ht) / ny * G.ph; % tile size in cm
  n  = size(Y,1);
  % free header above each slice for about three text lines to reduce the
  % overlay of the labels (sub, ses with SQR, scan) with the image
  hd = round(3 * 1.2 * fs/72*2.54 * n/min(tw,th));            % header in pixel
  cw = round(max(n, (n+hd)*tw/th)); ch = round(max(n+hd, n*th/tw)); % tile size in pixel
  np = ceil(numel(Fg)/nt);

  % labels: subject, session with the quality rating, and scan (e.g.
  % acq-007T1wMPR, i.e. several scans or protocols of a subject) in rows
  lab = cell(1,numel(Fg));
  for fi = 1:numel(Fg)
    lab{fi} = {Fg(fi).sub};
    if isempty(Fg(fi).T), lab{fi}{1} = [lab{fi}{1} ' (no MNI)']; end
    if Fg(fi).readerr,    lab{fi}{1} = [lab{fi}{1} ' (read error)']; end
    str = Fg(fi).ses;
    if ~isnan(Fg(fi).SQR), str = strtrim(sprintf('%s  SQR %0.1f',str,Fg(fi).SQR)); end
    if ~isempty(str), lab{fi}{end+1} = str; end
    scan = regexprep(regexprep(Fg(fi).bidsname,'^sub-[^_]+_(ses-[^_]+_)?',''),'_?[^_]+$','');
    if ~isempty(scan), lab{fi}{end+1} = scan; end
    % (within the tile width, e.g. long subject names)
    maxc = floor(tw / (0.6 * fs/72*2.54));
    for li = 1:numel(lab{fi})
      if numel(lab{fi}{li}) > maxc, lab{fi}{li} = [lab{fi}{li}(1:maxc-1) char(8230)]; end
    end
  end

  Gn = cell(1,numel(Fg)); % schematic networks of the rs-fMRI (vector graphics, see networkGeometry)
  for fi = find(strcmp({Fg.kind},'conn')), Gn{fi} = networkGeometry(K,Fg(fi).over,ropts,n); end
  Lv = arrayfun(@(F) overlayLines(planeTransform(F),K,ropts,n),Fg,'UniformOutput',false); % lines of the scanner planes

  % pages for each orientation and slice position
  for ki = 1:size(K,1)
    for pgi = 1:np
      clf(fh);

      % page title and legend of the overlay lines
      ax = axes('Parent',fh,'Position',[mg 1-mg-ht 1-2*mg ht],'Color','k','Visible','off');
      ttl = sprintf('%s  (%s, %s, %s=%+0.0fmm, page %d/%d)', group, ...
        G.orientnam{K(ki,1)}, ropts.slicemode, G.axisnam(K(ki,1)), K(ki,2), pgi, np);
      if strcmp(Fg(1).kind,'surf'), ttl = sprintf('%s  (%s view, %s, page %d/%d)',group,surfViewName(K(ki,:)),ropts.slicemode,pgi,np); end
      text(ax,0,0.5,ttl, ...
        'Color','w','FontSize',fs+1,'Interpreter','none','VerticalAlignment','middle');
      renderLegend(ax,1,0.5,fs,G.ovc);

      % compose all tiles of the page into one RGB image with the overlay
      ntp  = min(nt, numel(Fg) - (pgi-1)*nt);
      page = zeros(ny*ch, nx*cw, 3, 'single');
      pos  = zeros(ntp,2);
      for ti = 1:ntp
        fi = (pgi-1)*nt + ti;
        % slice below the header and centered in the remaining space
        [ix,iy]   = ind2sub([nx ny],ti);
        pos(ti,:) = [(ix-1)*cw, (iy-1)*ch]; % upper left corner of the tile
        page(pos(ti,2) + hd + floor((ch-hd-n)/2) + (1:n), pos(ti,1) + floor((cw-n)/2) + (1:n), :) = ...
          renderTileRGB(Y(:,:,ki,fi),0*Yov(:,:,ki,fi),G.ovc,colorSlice(Yc,fi,ki)) * ~(strcmp(Fg(fi).kind,'conn') && K(ki,1) == 2); % (lines as vector graphics, matrix of the networks)
      end
      ax = axes('Parent',fh,'Position',[mg mg 1-2*mg 1-2*mg-ht],'Color','k');
      image(ax,uint8(min(254,round(255*page)))); axis(ax,'image','off'); hold(ax,'on'); % (max. 254: the vector PDF masks white pixels, i.e. they become black)
      for ti = 1:ntp % (lines of the scanner planes and networks as vector graphics on the tiles)
        fi = (pgi-1)*nt + ti; tx = pos(ti,1) + floor((cw-n)/2); ty = pos(ti,2) + hd + floor((ch-hd-n)/2);
        if ~(strcmp(Fg(fi).kind,'conn') && K(ki,1) == 2), drawOverlayLines(ax,Lv{fi},ki,tx,ty,G.ovc); end
        if ~isempty(Gn{fi}), drawNetworkVector(ax,Gn{fi},ki,tx,ty); end
      end

      % labels (in page coordinates) colored by the quality rating (white if not available)
      for ti = 1:ntp
        fi = (pgi-1)*nt + ti;
        if isnan(Fg(fi).SQR), col = [1 1 1]; else, col = G.col2mark(Fg(fi).SQR); end
        text(ax,pos(ti,1) + cw*0.02,pos(ti,2) + 1,lab{fi},'Color',col,'FontSize',fs, ...
          'Interpreter','none','VerticalAlignment','top');
      end

      % print page and give the graphics system time to finish
      Ppng = fullfile(Pout,sprintf('render_%s_slice_%s_%s%+0.0f_p%02d.png', ...
        Fg(1).subtype,G.orientnam{K(ki,1)},G.axisnam(K(ki,1)),K(ki,2),pgi));
      print(fh, Ppng, '-dpng', sprintf('-r%d',ropts.dpi));
      drawnow;
    end
  end
  np = np * size(K,1);
end
% =========================================================================
function np = renderRowPages(fh,Fg,Y,Yov,Yc,K,ttl,Ppage,showgroup,ropts,G,nps,p0)
%renderRowPages. Pages with one row of 3 slices per scan (R2 and R3), with
%  the color slices Yc of each scan (empty for gray-scale images).
%  Each scan starts with a header with its BIDS filename (colored parts and
%  the protocol rating PFR, see nameText, and its image type for showgroup
%  1 and 2, i.e. the subject and session reports with the short header and
%  the scanner in the TeX title ttl, see reportTitle) and an underline over
%  the whole page, followed by
%  an information panel (see renderInfoText) and the slices K (common, or
%  per scan as 3 x 2 x scans, e.g. the sagittal slice x=+30 of EPI images,
%  see epiSlices). The tile size is given by the page height with nps
%  scans per page (6 by default, 8 for the surface report), whereas the
%  panel uses the remaining width. Ppage is either a PNG filename pattern
%  with the page number (%02d, after the pages p0 of former calls, e.g. of
%  other sessions) or a PDF file to which all pages are
%  appended (one file, e.g. per subject).
  if ~exist('nps','var'), nps = 6; end           % scans per page
  if ~exist('p0','var'), p0 = 0; end             % pages before
  n   = size(Y,1); fs = 7;
  mg  = 0.2; ht = 0.6; hh = 0.55;                % margin, page title, and scan header in cm
  s   = (G.ph - 2*mg - ht)/nps - hh;             % tile size in cm
  ppc = n / s;                                   % pixel per cm
  W   = round((G.pw - 2*mg)*ppc); H = round((G.ph - 2*mg)*ppc);  % page in pixel
  pht = round(ht*ppc); phh = round(hh*ppc);      % title and header in pixel
  bh  = phh + n;                                 % height of a scan block in pixel
  if strcmp(ropts.infoside,'left'), x0 = W - 3*n; xi = 0; else, x0 = 0; xi = 3*n; end % slices and panel
  np  = ceil(numel(Fg)/nps);
  Kf  = @(fi) K(:,:,min(fi,size(K,3)));           % slices of a scan
  ism = @(fi,ci) strcmp(Fg(fi).kind,'conn') && K(ci,1,min(fi,size(K,3))) == 2; % matrix of the networks instead of the coronal slice
  ispdf = strcmpi(spm_file(Ppage,'ext'),'pdf');
  Gn = cell(1,numel(Fg)); % schematic networks of the rs-fMRI (vector graphics, see networkGeometry)
  for fi = find(strcmp({Fg.kind},'conn')), Gn{fi} = networkGeometry(Kf(fi),Fg(fi).over,ropts,n); end
  Lv = arrayfun(@(fi) overlayLines(planeTransform(Fg(fi)),Kf(fi),ropts,n),1:numel(Fg),'UniformOutput',false); % lines of the scanner planes
  lh = 1.02 * fs/72*2.54 * ppc;                  % line height of the information panel (about the font size)

  for pgi = 1:np
    clf(fh);
    nsp  = min(nps, numel(Fg) - (pgi-1)*nps);
    page = zeros(H,W,3,'single');
    for si = 1:nsp
      fi = (pgi-1)*nps + si;
      y0 = pht + (si-1)*bh;                        % top of the scan block
      page(y0 + phh - (2:-1:1), :, :) = 0.6;       % underline over the whole page
      for ci = 1:3
        page(y0 + phh + (1:n), x0 + (ci-1)*n + (1:n), :) = renderTileRGB(Y(:,:,ci,fi),0*Yov(:,:,ci,fi),G.ovc,colorSlice(Yc,fi,ci)); % (lines as vector graphics)
        if ism(fi,ci), page(y0 + phh + (1:n), x0 + (ci-1)*n + (1:n), :) = 0; end % (matrix of the networks)
      end
    end
    ax = axes('Parent',fh,'Position',[mg/G.pw mg/G.ph 1-2*mg/G.pw 1-2*mg/G.ph],'Color','k');
    image(ax,uint8(min(254,round(255*page)))); axis(ax,'image','off'); hold(ax,'on'); % (max. 254: the vector PDF masks white pixels, i.e. they become black)
    for si = 1:nsp % (lines of the scanner planes and networks as vector graphics on the tiles)
      fi = (pgi-1)*nps + si;
      for ci = 1:3
        if ~ism(fi,ci), drawOverlayLines(ax,Lv{fi},ci,x0 + (ci-1)*n,pht + (si-1)*bh + phh,G.ovc); end
        if numel(Fg(fi).lab) >= ci, drawSliceLabels(ax,Fg(fi).lab{ci},x0 + (ci-1)*n,pht + (si-1)*bh + phh,fs-3); end
        if ~isempty(Gn{fi}), drawNetworkVector(ax,Gn{fi},ci,x0 + (ci-1)*n,pht + (si-1)*bh + phh); end
      end
    end

    % page title and legend of the overlay lines
    if startsWith(ttl,'\color') % (TeX title of the session reports, see reportTitle, the page number only for several pages)
      pg = ''; if np > 1, pg = sprintf('  \\color[rgb]{0.6 0.6 0.6}(page %d/%d)',pgi,np); end
      text(ax,1,pht/2,[ttl pg],'Color','w','FontSize',fs+1,'Interpreter','tex','VerticalAlignment','middle');
    else
      text(ax,1,pht/2,sprintf('%s  (%s, page %d/%d)',ttl,ropts.slicemode,pgi,np), ...
        'Color','w','FontSize',fs+1,'Interpreter','none','VerticalAlignment','middle');
    end
    renderLegend(ax,W,pht/2,fs,G.ovc);

    % scan header, slice positions, and information panel
    for si = 1:nsp
      fi = (pgi-1)*nps + si;
      y0 = pht + (si-1)*bh;
      text(ax,1,y0 + phh/2,nameText(Fg(fi),G.col2mark,showgroup),'Color','w','FontSize',fs,'FontWeight','bold', ...
        'Interpreter','tex','VerticalAlignment','middle');
      if showgroup
        text(ax,W,y0 + phh/2,Fg(fi).group,'Color',[.6 .6 .6],'FontSize',fs, ...
          'Interpreter','none','VerticalAlignment','middle','HorizontalAlignment','right');
      end
      Ki = Kf(fi);
      for ci = 1:3
        sl = sprintf('%s=%+0.0f',G.axisnam(Ki(ci,1)),Ki(ci,2)); if ism(fi,ci), sl = 'networks (mean z)'; end
        if strcmp(Fg(fi).kind,'surf'), sl = surfViewName(Ki(ci,:)); end
        text(ax,x0 + (ci-1)*n + 3,y0 + phh + n - 2,sl,'Color',[.6 .6 .6], ...
          'FontSize',fs-1,'Interpreter','none','VerticalAlignment','bottom');
      end
      % left and right in the first axial slice of the page (neurological
      % view, i.e. left is left, see renderSlice)
      ci = find(Ki(:,1) == 3,1);
      if si == 1 && ~isempty(ci) && ~strcmp(Fg(fi).kind,'surf')
        text(ax,x0 + (ci-1)*n + 3,y0 + phh + n/2,'L','Color',[.6 .6 .6],'FontSize',fs,'FontWeight','bold','VerticalAlignment','middle');
        text(ax,x0 + ci*n - 3,y0 + phh + n/2,'R','Color',[.6 .6 .6],'FontSize',fs,'FontWeight','bold', ...
          'VerticalAlignment','middle','HorizontalAlignment','right');
      end
      % histograms: intensities of the bias-corrected T1w with the tissue
      % classes in the information panel (label map, see tissueHistogram)
      % and the values of the surface measures above the colorbar in the
      % lower right corner of the left hemisphere (see surfaceViews)
      if isstruct(Fg(fi).hist) && strcmp(Fg(fi).hist.type,'tissue')
        pw = min(1.5*n,(W - 3*n) - 12); drawHistogram(ax,Fg(fi).hist,xi + 6,y0 + phh + n - 6,pw,0.36*n,fs);
      elseif isstruct(Fg(fi).hist) && strcmp(Fg(fi).hist.type,'surf')
        ci = find(arrayfun(@(k) strcmp(surfViewName(Ki(k,:)),'left'),1:size(Ki,1)),1); if isempty(ci), ci = 1; end
        drawColorbar(ax,Fg(fi).hist,x0 + (ci-1)*n + 0.30*n,y0 + phh + n - 0.04*n,0.5*n,0.015*n,0.1*n,fs);
      end
      % session without anatomical scan: warning on top of the sagittal
      % slice of all images that rely on the T1w of another session (see
      % anatOther)
      ao = anatOther(Fg(fi)); ci = find(Ki(:,1) == 1,1);
      if ~isempty(ao) && ~isempty(ci)
        text(ax,x0 + (ci-1)*n + n/2,y0 + phh + 2,ao,'Color',[1 0.3 0.3],'FontSize',fs-1,'Interpreter','tex', ...
          'HorizontalAlignment','center','VerticalAlignment','top','BackgroundColor','k','Margin',1);
      end
      ti = renderInfoText(Fg(fi),G.col2mark,showgroup); % (one text per line for the line height,
      yl = 0;                                  %  baseline: superscripts do not shift the line)
      for li = 1:numel(ti)
        if isempty(ti{li}), yl = yl + 0.5; continue; end % (half line between the blocks)
        yl = yl + 1;
        text(ax,xi + 3,y0 + phh + 3 + (yl-0.2)*lh,ti{li},'Color','w','FontSize',fs,'Interpreter','tex','VerticalAlignment','baseline');
      end
    end

    if ispdf
      cat_io_dcm2bids_helper('printPDF',fh,Ppage,true); % (page of its paper size, see printPDF)
    else
      Pp = Ppage; if contains(Ppage,'%'), Pp = sprintf(Ppage,p0 + pgi); end % (pattern with the page number)
      print(fh, Pp, '-dpng', sprintf('-r%d',ropts.dpi));
    end
    drawnow;
  end
end
% =========================================================================
function drawHistogram(ax,H,x,y,w,h,fs)
%drawHistogram. Histogram H (see tissueHistogram) as gray area with the
%  tissue classes (GM green, WM red, CSF blue, thin lines) in the axes ax
%  of a page image (pixel, y downwards) with the lower left corner x,y, the
%  width w, and the height h.
  sc = max([double(H.h(:)); double(H.g(:))]); if sc <= 0, return; end
  xx = x + (0:numel(H.x)-1) / max(1,numel(H.x)-1) * w; yy = @(v) y - double(v) / sc * h;
  patch(ax,[xx xx(end) xx(1)],[yy(H.h) y y],[0.45 0.45 0.45],'EdgeColor','none');
  col = [0.35 0.85 0.35; 1 0.35 0.35; 0.4 0.6 1];
  for k = 1:3, plot(ax,xx,yy(H.g(k,:)),'-','Color',col(k,:),'LineWidth',0.5); end
  plot(ax,[x x+w],[y y],'-','Color',[0.6 0.6 0.6],'LineWidth',0.25);
  text(ax,x + w,y + 1,'intensity','Color',[0.6 0.6 0.6],'FontSize',fs-2,'HorizontalAlignment','right','VerticalAlignment','top');
end
% =========================================================================
function drawColorbar(ax,H,x,y,w,hc,hh,fs)
%drawColorbar. Colorbar of the surface measure (colormap and range of H,
%  see surfaceViews) with the histogram of its values on top (bars of the
%  equal bins of the range in the colors of the bar) in the axes ax of a
%  page image (pixel, y downwards): bar with the upper left corner x,y,
%  the width w, and the height hc, histogram with the height hh above it,
%  and the range at the ends of the bar.
  cm = double(H.cmap); m = size(cm,1);
  image(ax,'XData',[x x+w],'YData',[y y+hc],'CData',permute(cm(round(linspace(1,m,64)),:),[3 1 2]));
  sc = max(double(H.h(:)));
  if sc > 0
    nb = numel(H.x); xe = x + (0:nb) / nb * w; hv = double(H.h(:)') / sc * hh;
    patch(ax,[xe(1:end-1); xe(2:end); xe(2:end); xe(1:end-1)],[y; y; y; y] - [0; 0; 1; 1] * hv, ...
      permute(valueColors(double(H.x(:)),H.range,cm),[3 1 2]),'EdgeColor','none');
  end
  fm = @(v) regexprep(sprintf('%g',v),'^0\.','.');
  text(ax,x - 2,y + hc/2,fm(H.range(1)),'Color',[0.7 0.7 0.7],'FontSize',fs-2,'HorizontalAlignment','right','VerticalAlignment','middle');
  text(ax,x + w + 2,y + hc/2,strtrim([fm(H.range(2)) ' ' H.unit]),'Color',[0.7 0.7 0.7],'FontSize',fs-2,'VerticalAlignment','middle');
end
% =========================================================================
function s = nameText(F,col2mark,mode)
%nameText. TeX string of the header of a scan row. Type pages (mode 0):
%  the file name with the prefix (e.g. c0 or catDCM2BIDSrsfmri_mean) and
%  the acq entity yellow, the subject white, the session gray, further
%  entities (e.g. task, dir) light gray, and the suffix with the tag of
%  composites (image type, e.g. T1w_surfthickness) orange, followed by the
%  protocol fit rating PFR in its color. Subject and session reports (mode
%  1 and 2, subject and session in the page title, see reportTitle): only
%  the prefix (if the image type has no tag), the session (subject report),
%  the acq, task, and run entities, and the image type (suffix with the
%  tag) in the color of the power mean of the SQR and SSR (see setupRatings).
  if ~exist('mode','var'), mode = 0; end
  esc = @(s) regexprep(s,'([_\\{}^])','\\$1');
  rgb = @(c) sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}',c);
  yel = rgb([1 0.85 0.2]); org = rgb([1 0.55 0.15]); wht = rgb([1 1 1]); gry = rgb([0.6 0.6 0.6]); lgr = rgb([0.8 0.8 0.8]);
  si  = strfind(F.name,F.bidsname);
  if mode > 0 && ~isempty(F.bidsname) && ~isempty(si)
    post  = F.name(si(1)+numel(F.bidsname):end); parts = strsplit(F.bidsname,'_');
    keep  = {'acq-','task-','run-'}; if mode == 1, keep = [{'ses-'} keep]; end
    str   = parts(cellfun(@(p) any(startsWith(p,keep)),parts(1:end-1)));
    if isempty(post) && ~isempty(F.prefix), str = [{F.prefix} str]; end
    str{end+1} = [parts{end} post];
    q = combinedRating([F.SQR setupRatings(F)]);
    col = wht; if isfinite(q), col = rgb(col2mark(q)); end
    s = [col esc(strjoin(str,'  '))];
    return
  end
  if isempty(F.bidsname) || isempty(si)
    s = [wht esc(F.name)];
  else
    pre = F.name(1:si(1)-1); post = F.name(si(1)+numel(F.bidsname):end); % (e.g. the tag of composites)
    parts = strsplit(F.bidsname,'_'); s = [yel esc(pre)];
    for k = 1:numel(parts)
      if k == numel(parts),                col = org;
      elseif startsWith(parts{k},'sub-'), col = wht;
      elseif startsWith(parts{k},'ses-'), col = gry;
      elseif startsWith(parts{k},'acq-'), col = yel;
      else,                               col = lgr;
      end
      if k > 1, s = [s gry '\_']; end %#ok<AGROW>
      s = [s col esc(parts{k})]; %#ok<AGROW>
    end
    s = [s org esc(post)];
  end
  if isstruct(F.QR) && isfield(F.QR,'PFR') && isnumeric(F.QR.PFR) && isscalar(F.QR.PFR) && isfinite(F.QR.PFR)
    s = sprintf('%s   %sPFR %0.1f',s,rgb(col2mark(F.QR.PFR)),F.QR.PFR);
  end
end
% =========================================================================
function [v,nam] = setupRatings(F)
%setupRatings. Ratings of the scan setup of the image F (values v and
%  names nam): protocol fit PFR, session orientation SOR (registration of
%  the session, otherwise of the QC), coverage BBR, phase-encoding reversal
%  PRR, and further ratings of the QC that do not rate the image itself
%  (not BSM, ISR, NSR, WSM, RES, and the FDR and TNR of the rs-fMRI), i.e.
%  the scan setup rating SSR is their power mean (see combinedRating, as the
%  SQR of the image ratings).
  v = []; nam = {};
  isr = @(fn) isstruct(F.QR) && isfield(F.QR,fn) && isnumeric(F.QR.(fn)) && isscalar(F.QR.(fn)) && isfinite(F.QR.(fn));
  fn  = {'PFR','SOR','BBR','PRR'};
  if isstruct(F.QR), fn = [fn setdiff(fieldnames(F.QR)',[fn imageRatingNames {'SQR','vx_vol','FDR','TNR'}],'stable')]; end
  for k = 1:numel(fn)
    if strcmp(fn{k},'SOR') && isstruct(F.reg) && isfield(F.reg,'SOR') && isfinite(F.reg.SOR)
      v(end+1) = F.reg.SOR; nam{end+1} = 'SOR'; %#ok<AGROW>
    elseif isr(fn{k})
      v(end+1) = double(F.QR.(fn{k})); nam{end+1} = fn{k}; %#ok<AGROW>
    end
  end
end
% =========================================================================
function fn = imageRatingNames
%imageRatingNames. Ratings of the image quality (their power mean is the SQR).
  fn = {'BSM','ISR','NSR','WSM','RES'};
end
% =========================================================================
function r = combinedRating(v)
%combinedRating. Power mean of the finite ratings v (as the SQR of the QC,
%  see ratingMean in cat_io_dcm2bids_helper), NaN without ratings.
  r = cat_io_dcm2bids_helper('ratingMean',v(:)',2);
end
% =========================================================================
function s = asymText(lab,v,range)
%asymText. TeX of the asymmetry v (left - right in % of the mean) with the
%  label lab, colored from light blue (-range) to white (0) to light red
%  (+range).
  s = sprintf('\\color[rgb]{0.7 0.7 0.7}%s %s',lab,asymValue(v,range));
end
% =========================================================================
function s = valueText(prefix,x,fmt,def)
%valueText. TeX string of the value x (format fmt, without leading zero,
%  e.g. .735) in the lighter color of the colormap of the surface measure
%  prefix (see surfaceScale and textColor), otherwise in the color def.
  [~,rng,cm] = surfaceScale(prefix); s = def;
  if ~isempty(cm) && isfinite(x), s = sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}',textColor(valueColors(x,rng,cm))); end
  s = [s regexprep(sprintf(fmt,x),'^0\.','.')];
end
% =========================================================================
function c = textColor(c)
%textColor. Lighter color c for text on black (e.g. of a colormap value),
%  with a brightness of at least 0.8 (e.g. dark blue or black values).
  c = 0.6 * c + 0.4; if max(c) < 0.8, c = c * 0.8 / max(c); end
end
% =========================================================================
function v = firstFinite(v)
%firstFinite. First finite value of v (NaN if none).
  v = v(isfinite(v)); if isempty(v), v = nan; else, v = v(1); end
end
% =========================================================================
function s = asymValue(v,range)
%asymValue. TeX of the asymmetry value v (in %) colored from light blue
%  (-range) to white (0) to light red (+range), see asymText.
  t = max(-1,min(1,v / range)); c = [1 1 1];
  if t < 0, c = c + abs(t) * ([0.45 0.65 1] - c); else, c = c + t * ([1 0.45 0.45] - c); end
  s = sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}%+0.1f%%',c,v);
end
% =========================================================================
function txt = renderInfoText(F,col2mark,mode)
%renderInfoText. TeX lines of the information panel of a scan in R2/R3 in
%  blocks that are separated by an empty entry (half line, see 
%  renderRowPages): 
%    (1) image: the protocol of the sidecar of the raw scan ("Protocol:"
%        acquisition type, timing, and flip angle, with the scanner only on
%        the type pages, mode 0, otherwise in the page title, see
%        reportTitle) of scans, their bias-corrected images, and maps of DWI
%        and fMRI, and a description of the derived anatomical maps (label
%        map with the ventricles, modulated GM in MNI space), with the image
%        matrix (#x#x#[x#[x#]]) and voxel size (not of the atlas)
%    (2) ratings (not of the derived anatomical maps, i.e. the label map,
%        atlas, normalized GM, and surfaces): the setup ratings (PFR, SOR,
%        BBR, PRR, see setupRatings) with their power mean SSR and the image
%        ratings with their power mean SQR (the single ratings in brackets from
%        gray to red, the SSR and SQR in the colors of the ratings)
%    (3) processing parameters (e.g. atlas, quick surfaces, coregistration)
%    (4) global values (e.g. TIV, WM FA, FD and tSNR)
%    (5) local values (e.g. of the lobes, major tracts, networks)
%    (6) asymmetry (GM of the lobes, FA of the major tracts)
%    (7) explanations (e.g. colors)
%  Surface composites show only the values of their measure (no
%  acquisition, image, and preprocessing values), the thickness of a
%  summary page (F.summary) all global values of the quick surfaces.
%  Measures are gray and their values white (e.g. "TR" and "2400 ms", see
%  pv), ratings and regions in their colors.
  if ~exist('mode','var'), mode = 0; end
  tex    = @(s) regexprep(s,'([_\\{}^])','\\$1');
  colstr = @(v) sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}',col2mark(v));
  wht    = '\color[rgb]{1 1 1}';
  gry    = '\color[rgb]{0.7 0.7 0.7}';
  pv     = @(m,v) [gry m ' ' wht v];                 % measure and value
  sep    = strrep([gry ', '],'\','\\');              % gray separator (strjoin processes escape sequences of the delimiter)
  red    = '\color[rgb]{1 0.3 0.3}';
  issurf = strcmp(F.kind,'surf');
  isanatmap = strcmp(F.datatype,'anat') && (issurf || any(strcmp(F.prefix,{'c0','mwc1'})) || strcmp(F.kind,'atlas')); % (derived anatomical maps)
  isr    = @(fn) isstruct(F.QR) && isfield(F.QR,fn) && isnumeric(F.QR.(fn)) && isscalar(F.QR.(fn)) && isfinite(F.QR.(fn));
  Q = {}; R = {}; P = {}; Gv = {}; L = {}; A = {}; E = {}; % blocks (1-7)

  % (1) protocol (acquisition of the sidecar of the raw scan) of scans,
  % their bias-corrected images, and maps of DWI and fMRI (not of the
  % segmentation), otherwise the description of the derived anatomical maps
  if strcmp(F.prefix,'c0')
    Q{end+1} = [wht 'CSF-GM-WM label map with ' '\color[rgb]{0.35 0.6 1}blue ventricles'];
  elseif strcmp(F.prefix,'mwc1')
    Q{end+1} = [wht 'Modulated GM map in MNI space'];
    j = fieldValue(F.seg,'jacobian',nan); if isfinite(j), Q{end} = [Q{end} gry ' (' pv('GM Jacobian',sprintf('%0.2f',j)) gry ')']; end
  elseif ~issurf && ~isanatmap
    J = struct();
    if exist(F.json,'file'), try, J = cat_io_json(F.json); end, end %#ok<TRYNC>
    str = {};
    if mode == 0
      sc = '';
      if isfield(J,'Manufacturer') && ischar(J.Manufacturer), sc = [sc J.Manufacturer ' ']; end
      if isfield(J,'MagneticFieldStrength') && isnumeric(J.MagneticFieldStrength), sc = [sc sprintf('%gT',J.MagneticFieldStrength)]; end
      if ~isempty(strtrim(sc)), str{end+1} = [wht tex(strtrim(sc))]; end
    end
    if isfield(J,'MRAcquisitionType') && ischar(J.MRAcquisitionType), str{end+1} = [wht tex(J.MRAcquisitionType)]; end
    tim = {'RepetitionTime','TR'; 'EchoTime','TE'; 'InversionTime','TI'};
    for i = 1:size(tim,1)
      if isfield(J,tim{i,1}) && isnumeric(J.(tim{i,1})) && ~isempty(J.(tim{i,1}))
        str{end+1} = pv(tim{i,2},sprintf('%0.5g ms',round(1000*J.(tim{i,1})(1),2))); %#ok<AGROW>
      end
    end
    if isfield(J,'FlipAngle') && isnumeric(J.FlipAngle) && ~isempty(J.FlipAngle), str{end+1} = pv('flip',sprintf('%g%s',J.FlipAngle(1),char(176))); end
    if ~isempty(str), Q{end+1} = [gry 'Protocol: ' strjoin(str,sep)]; end
  end
  % image matrix (with the volumes and further dimensions) and QC maps
  if ~issurf && ~strcmp(F.kind,'atlas') && ~isempty(F.dim)
    d = double(F.dim(:)'); if numel(d) < 4 && isfinite(F.nvol), d(4) = F.nvol; end
    while numel(d) > 3 && d(end) <= 1, d(end) = []; end
    Q{end+1} = [gry 'Volume: ' pv('matrix',strjoin(arrayfun(@(x) sprintf('%d',x),d,'UniformOutput',false),'x')) gry ', ' ...
      pv('voxel',sprintf('%0.2fx%0.2fx%0.2f mm',F.vx))];
  end
  if ~issurf && F.qcused, Q{end+1} = [wht 'denoised average of the QC']; end
  if ~issurf && ~startsWith(F.prefix,'mix') && ~isempty(F.dwi), Q{end+1} = pv('directions:',F.dwi); end
  % DTI setup of DWI scans and their maps (see dwiSetup): available (green)
  % or missing (red) field maps, reference scans, and diffusion directions
  % of the scan and its reference scans (phase-encoding direction labels)
  if ~issurf && isstruct(F.dwiset)
    D = F.dwiset; av = @(lab,n) sprintf('\\color[rgb]{%s}%s',num2str([0.45 0.9 0.45]*(n > 0) + [1 0.35 0.35]*~(n > 0)),lab);
    dl = D.dir; dl(cellfun('isempty',dl)) = {'?'}; nd = D.ndir; nd(~isfinite(nd)) = 0;
    P{end+1} = [gry 'Scans: ' strjoin({av(sprintf('fieldmaps %d',D.fmap),D.fmap),av(sprintf('refscans %d',D.ref),D.ref), ...
      [av(sprintf('directions %s %d',dl{1},nd(1)),nd(1)) gry '/' av(sprintf('%s %d',dl{2},nd(2)),nd(2))]},sep)];
  end
  if isempty(F.prefix) && strcmp(F.datatype,'anat') && ~isempty(F.c0) % (see ventricleSlices)
    sg = @(f) fieldValue(F.seg,f,nan); vl = ventricleVolume(fieldValue(F.seg,'regional',struct()),{'lLV','rLV','lILV','rILV'});
    csf = firstFinite([sg('aCSFV') sg('rCSFV') * sg('TIV')]); vs = '';
    if isfinite(vl) && isfinite(csf) && csf > 0, vs = sprintf(' %0.1f ml (%0.1f%% of CSF, %0.1f%% of TIV)',vl,100*vl/csf,100*vl/sg('TIV')); end
    E{end+1} = ['\color[rgb]{0.35 0.6 1}lateral ventricle' gry vs];
  end

  % (2) ratings of the scan setup and of the image (single ratings in gray
  % brackets from gray to red, i.e. the SSR and SQR stand out), not for the
  % derived anatomical maps
  if ~isanatmap
    dcol = @(v) sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}',[0.6 0.6 0.6] + max(0,min(1,(v - 0.5)/6)) * ([1 0.25 0.25] - [0.6 0.6 0.6]));
    rline = @(lab,nam,v,tot,totn) [gry lab ': ' gry '[' strjoin(arrayfun(@(k) sprintf('%s%s %0.1f',dcol(v(k)),nam{k},v(k)), ...
      1:numel(v),'UniformOutput',false),' ') gry ']' wht ' \rightarrow ' colstr(tot) sprintf('{\\bf%s %0.1f}',totn,tot)];
    [v,nam] = setupRatings(F);
    if ~isempty(v), R{end+1} = rline('Setup ratings',nam,v,combinedRating(v),'SSR'); end
    nam = imageRatingNames; nam = nam(cellfun(isr,nam)); v = cellfun(@(fn) double(F.QR.(fn)),nam);
    if ~isempty(v) && ~isnan(F.SQR)
      R{end+1} = rline('Image ratings',nam,v,F.SQR,'SQR');
    elseif ~isnan(F.SQR)
      R{end+1} = [gry 'Image ratings: ' colstr(F.SQR) sprintf('{\\bfSQR %0.1f}',F.SQR)];
    end
  end
  if isempty(F.T), R{end+1} = [red 'no MNI registration']; end
  if F.readerr,    R{end+1} = [red 'read error']; end

  % segmentation (label map and normalized GM) and atlas: TIV and global
  % volumes, the mean Jacobian of the normalized GM (see meanJacobian)
  sg  = @(f) fieldValue(F.seg,f,nan);
  abv = @(t) firstFinite([sg(['a' t 'V']) sg(['r' t 'V']) * sg('TIV')]); % (absolute volume, otherwise relative volume times TIV)
  gva = @() [gry 'Volumes: ' strjoin({pv('TIV',sprintf('%0.0f ml',sg('TIV'))),pv('GMV',sprintf('%0.0f ml',abv('GM'))), ...
      pv('WMV',sprintf('%0.0f ml',abv('WM'))),pv('CSFV',sprintf('%0.0f ml',abv('CSF')))},sep)];
  gvr = @() strjoin({pv('rGMV',sprintf('%0.1f%%',100*sg('rGMV'))),pv('rWMV',sprintf('%0.1f%%',100*sg('rWMV'))), ...
      pv('rCSFV',sprintf('%0.1f%%',100*sg('rCSFV')))},sep);
  if isstruct(F.seg) && strcmp(F.prefix,'c0')
    Gv = [Gv {gva(),gvr()}];
    if ~isempty(F.hist) % (see tissueHistogram and renderRowPages)
      E{end+1} = [gry 'histogram: bias-corrected T1w (brain) and SPM classes ' '\color[rgb]{0.35 0.85 0.35}GM ' ...
        '\color[rgb]{1 0.35 0.35}WM ' '\color[rgb]{0.4 0.6 1}CSF'];
    end
  elseif isstruct(F.seg) && strcmp(F.prefix,'mwc1')
    Gv{end+1} = [gry 'Volumes: ' strjoin({pv('TIV',sprintf('%0.0f ml',sg('TIV'))),pv('GMV',sprintf('%0.0f ml',abv('GM'))), ...
      pv('rGMV',sprintf('%0.1f%%',100*sg('rGMV')))},sep)];
  elseif strcmp(F.kind,'atlas')
    % atlas, the global volumes of the segmentation, and the volumes of the
    % lobes and further parts (both hemispheres) in % of the GM with the
    % asymmetry (see lobeVolumes in cat_io_dcm2bids_pp_anat)
    Rg = fieldValue(F.seg,'regional',struct());
    P{end+1} = pv('GM atlas:',sprintf('lotter2025 (CAT, Desikan-Killiany and aseg, %d regions)',numel(fieldnames(Rg))));
    if isfinite(sg('TIV'))
      Gv = [Gv {gva(),gvr()}];
      vv = ventricleVolume(Rg); % (CSF in and outside of the ventricles in ml and % of the TIV)
      if isfinite(vv) && isfinite(abv('CSF'))
        Gv{end+1} = [gry 'CSF: ' strjoin({pv('ventricles',sprintf('%0.1f ml (%0.1f%%)',vv,100*vv/sg('TIV'))), ...
          pv('outside',sprintf('%0.0f ml (%0.1f%%)',abv('CSF') - vv,100*(abv('CSF') - vv)/sg('TIV')))},sep)];
      end
    end
    gmv = sg('aGMV'); if ~isfinite(gmv), gmv = sg('rGMV') * sg('TIV'); end
    if isfinite(gmv) && gmv > 0
      Lv = cat_io_dcm2bids_pp_anat('lobeVolumes',Rg,gmv);
      fl = setdiff(fieldnames(Lv),{'asymmetry'},'stable');
      if any(cellfun(@(f) Lv.(f),fl) > 0)
        vol = @(v) sprintf('%0.*f',1 + (v < 1),v); % (e.g. 12.1 or 0.54)
        str = cellfun(@(f) pv(f,vol(Lv.(f))),fl(:)','UniformOutput',false);
        for k = 1:4:numel(str)
          pre = [gry '% GM: ']; if k > 1, pre = ''; end
          L{end+1} = [pre strjoin(str(k:min(end,k+3)),sep)]; %#ok<AGROW>
        end
      end
    end
    % asymmetry of the GM, WM, and CSF (mostly the lateral ventricles, i.e.
    % a wider color range) and of the hemispheres (see tissueAsymmetry)
    [At,at] = tissueAsymmetry(Rg);
    if any(isfinite(At))
      tn = {'GM','WM','CSF'}; rg = [1 1 10]; ok = find(isfinite(At));
      A{end+1} = [gry 'Asymmetry (L-R): [' strjoin(arrayfun(@(k) [gry tn{k} ' ' asymValue(At(k),rg(k))],ok,'UniformOutput',false),' ') ...
        gry ']' wht ' \rightarrow ' asymValue(at,1)];
    end
  end

  % quick surfaces of the T1w: the global value (both hemispheres, area-
  % weighted mean, sum of the area) and its asymmetry, and the values of
  % the lobes of the measure of the composite (all global values on the
  % summary page; not for the DEC map and mean EPI) in the color of their
  % measure (see surfaceScale and valueText), and the colors (see
  % surfaceColors, sulci darkened by the depth)
  if issurf && isstruct(F.seg) && isfield(F.seg,'global')
    g = F.seg.global; m = fieldValue(F.seg,'method',struct());
    ms = struct('surfT1w',{{'intensity','%0.3f',1,'T1w intensity','gray 0.45-0.9 (GM 2/3)'}}, ...
      'surfthickness',{{'thickness','%0.2f',1,'thickness in mm','jet 0.5-5 mm'}}, ...
      'surfcurvature',{{'curvature','%0.0f',1,'|mean curvature| in degrees','hot 15-55'}}, ...
      'surfdepth',{{'depth','%0.1f',1,'sulcal depth in mm','bone 0-25 mm'}}, ...
      'surfatlas',{{'area','%0.0f',0.01,'area in cm^2','lotter2025 regions'}}, ...
      'DECsurf',{{'','','','','superficial WM: DEC with the highest FA 0-3 mm below the GM'}}, ...
      'mixDECsurf',{{'','','','','superficial WM: DEC with the highest FA 0-3 mm below the GM'}}, ...
      'meansurf',{{'','','','','mean EPI at the central surface / median (parula 0.2-1.4)'}});
    if isfield(ms,F.prefix), ms = ms.(F.prefix); else, ms = {'','','','',''}; end
    if ~isempty(ms{1})
      gs = @(f) fieldValue(g.lh,f,nan) + fieldValue(g.rh,f,nan);
      gm = @(f) (g.lh.(f) * g.lh.area + g.rh.(f) * g.rh.area) / (g.lh.area + g.rh.area);
      df = ''; if isfield(g.lh,'defects'), df = sprintf(', %d defects',gs('defects')); end
      P{end+1} = pv('quick surface:',sprintf('PBT %g mm, %0.0fk faces%s',fieldValue(m,'resolution',nan),gs('faces')/1000,df));
      sp = struct('thickness','surfthickness','intensity','surfT1w','curvature','surfcurvature','depth','surfdepth','area','surfatlas');
      gl = struct('thickness',gm('thickness'),'intensity',gm('intensity'),'curvature',gm('curvature'),'depth',gm('depth'),'area',gs('area')/100);
      fm = struct('thickness',{{'thickness','%0.2f',' mm'}},'area',{{'area','%0.0f',' cm^2'}},'depth',{{'depth','%0.1f',' mm'}}, ...
        'curvature',{{'|curvature|','%0.1f',''}},'intensity',{{'intensity','%0.3f',''}});
      gv = @(f) [gry fm.(f){1} ' ' valueText(sp.(f),gl.(f),fm.(f){2},wht) gry fm.(f){3}];
      if isfield(F,'summary') && F.summary % (all global values on the summary page)
        Gv{end+1} = strjoin({gv('thickness'),gv('area'),gv('depth')},sep);
        Gv{end+1} = strjoin({gv('curvature'),gv('intensity')},sep);
      else
        Gv{end+1} = gv(ms{1});
        if g.lh.(ms{1}) + g.rh.(ms{1}) > 0 % (asymmetry of the measure)
          A{end+1} = asymText(sprintf('%s asymmetry (L-R)',ms{1}),200 * (g.lh.(ms{1}) - g.rh.(ms{1})) / (g.lh.(ms{1}) + g.rh.(ms{1})),2);
        end
      end
      [nam,v,va] = surfaceLobes(fieldValue(F.seg,'regional',struct()),ms{1});
      ok = any(isfinite(v),2); v(~isfinite(v)) = 0; va(~isfinite(va)) = 0;
      if strcmp(ms{1},'area'), vg = sum(v,2); else, vg = sum(v .* va,2) ./ max(eps,sum(va,2)); end
      str = arrayfun(@(k) [gry nam{k} ' ' valueText(F.prefix,ms{3} * vg(k),ms{2},wht)],find(ok)','UniformOutput',false);
      for k = 1:3:numel(str), L{end+1} = strjoin(str(k:min(end,k+2)),sep); end %#ok<AGROW>
      E{end+1} = [gry 'lobes: ' ms{4} ', colors: ' ms{5}];
    elseif ~isempty(ms{5})
      E{end+1} = [gry ms{5}];
    end
  end

  % DTI and rs-fMRI (not for the surface composites): coregistration to the
  % T1w (Dice of the brain masks), global values, the FA of the major tracts
  % and the segregation of the networks
  if startsWith(F.prefix,'mix') && ~issurf && isstruct(F.pp) && isfield(F.pp,'method') && isfield(F.pp.method,'mix')
    P{end+1} = pv(sprintf('mixed DTI of %d scans:',1 + numel(fieldValue(F.pp.method.mix,'further',[]))), ...
      sprintf('%d volumes (b <= 1300)',fieldValue(F.pp.method,'volumes',nan)));
  end
  if isstruct(F.pp) && ~issurf
    if isfield(F.pp,'method') && isfield(F.pp.method,'coregistration') && isfield(F.pp.method.coregistration,'Dice')
      Qc = F.pp.method.coregistration; dn = nan; if isfield(Qc,'Dice_nonlinear'), dn = Qc.Dice_nonlinear; end
      P{end+1} = [pv('Dice to T1w',sprintf('%0.2f',Qc.Dice)) gry ' (' pv('scanner',sprintf('%0.2f',Qc.Dice_scanner)) gry ')'];
      if isfinite(dn) && isfield(Qc,'displacement')
        P{end} = [P{end} gry ', ' pv('non-linear',sprintf('%0.2f',dn)) gry ' (' wht sprintf('%0.1f mm',Qc.displacement(1)) gry ')'];
        if isfield(Qc,'method') && ischar(Qc.method) && contains(Qc.method,'not used'), P{end} = [P{end} gry ' not used']; end
      end
      if max([Qc.Dice Qc.Dice_scanner dn]) < 0.8, P{end} = [red regexprep(P{end},'\\color\[rgb\]\{[^}]*\}','')]; end % (warning)
    end
    if isfield(F.pp,'global') && isfield(F.pp.global,'FA_WM')
      g = F.pp.global;
      Gv{end+1} = [gry 'WM: ' strjoin({pv('FA',sprintf('%0.3f',g.FA_WM)),pv('MD',sprintf('%0.2f',1000*g.MD_WM)), ...
        pv('AD',sprintf('%0.2f',1000*g.AD_WM)),pv('RD',sprintf('%0.2f',1000*g.RD_WM))},sep) gry ' (10^{-3} mm^2/s)'];
    end
    if isfield(F.pp,'major') && isstruct(F.pp.major) && (strcmp(F.kind,'dec') || any(strcmp(F.prefix,{'DEC','mixDEC','FA','mixFA'})))
      % FA of the major tracts (mean of both hemispheres, lighter colors of
      % the tracts, see majorTracts in cat_io_dcm2bids_pp_anat) and the
      % asymmetry of the tracts of both hemispheres (left - right in % of
      % their mean)
      Gt = cat_io_dcm2bids_pp_anat('majorTracts'); [nam,ia] = unique(Gt.abbr,'stable'); str = {}; lr = zeros(0,2);
      for k = 1:numel(nam)
        key = Gt.key(strcmp(Gt.abbr,nam{k}));
        v   = cellfun(@(h) fieldValue(fieldValue(F.pp.major,h,struct()),'FA',nan),key);
        if all(isnan(v)), continue; end
        str{end+1} = sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}%s %s',0.5 * Gt.rgb(ia(k),:) + 0.5,nam{k},fmtValue(mean(v(isfinite(v))))); %#ok<AGROW>
        h = cellfun(@(x) x(1),key);
        if any(h == 'l') && any(h == 'r') && all(isfinite(v(h == 'l' | h == 'r'))), lr(end+1,:) = [v(h == 'l') v(h == 'r')]; end %#ok<AGROW>
      end
      for k = 1:4:numel(str)
        pre = [gry 'FA: ']; if k > 1, pre = ''; end
        L{end+1} = [pre strjoin(str(k:min(end,k+3)),' ')]; %#ok<AGROW>
      end
      if ~isempty(lr), A{end+1} = asymText('FA asymmetry (L-R)',200 * (sum(lr(:,1)) - sum(lr(:,2))) / sum(lr(:)),2); end
    end
    if isfield(F.pp,'qc') && isfield(F.pp.qc,'FD_mean') && isfield(F.pp,'connectivity')
      % (FD and tSNR in the color of their ratings FDR and TNR of the QC
      % JSON, see qualityRatings in cat_io_dcm2bids_pp_rsfmri; without
      % connectivity for scans of unknown task)
      fc = wht; if isr('FDR'), fc = colstr(F.QR.FDR); end
      tc = wht; if isr('TNR'), tc = colstr(F.QR.TNR); end
      str = {[gry 'FD ' fc sprintf('%0.2f mm',F.pp.qc.FD_mean)],[gry 'tSNR ' tc sprintf('%0.0f',F.pp.qc.tSNR)]};
      if isnumeric(F.pp.connectivity.GCOR) && isfinite(F.pp.connectivity.GCOR)
        str = [str {pv('GCOR',sprintf('%0.3f',F.pp.connectivity.GCOR)),pv('segregation',sprintf('%0.2f',F.pp.connectivity.segregation))}];
      end
      Gv{end+1} = strjoin(str,sep);
    end
  end
  if any(strcmp(F.prefix,{'DEC','mixDEC'})) || strcmp(F.kind,'dec')
    st = regexp(F.under,'_([^_\\/]+)\.nii(\.gz)?$','tokens','once'); un = '';
    if strcmp(F.kind,'dec') && ~isempty(st), un = [' on ' tex(st{1})]; end % (underlay: bias-corrected T1w)
    E{end+1} = ['\color[rgb]{1 0.3 0.3}x left-right  \color[rgb]{0.3 1 0.3}y post.-ant.  ' ...
      '\color[rgb]{0.45 0.6 1}z inf.-sup.' wht ' (FA)' un];
  end
  if strcmp(F.kind,'conn')
    % segregation of each network in its color (legend of the nodes) and the
    % description of the nodes and edges (see drawNetwork)
    N = networkNodes; nets = {'Vis','SMN','DAN','VAN','Lim','FPN','DMN'}; % (visual, somatomotor, dorsal and
    lc = 0.65 * N.col + 0.35;                        % ventral attention, limbic, frontoparietal control, default mode; lighter text)
    Rc = readConn(F.over); sgn = nan(1,7); if ~isempty(Rc) && size(Rc,1) == numel(N.net), sgn = networkSegregation(Rc,N.net); end
    L{end+1} = [gry 'seg. ' strjoin(arrayfun(@(i) sprintf('\\color[rgb]{%0.2f %0.2f %0.2f}%s %s',lc(i,:),nets{i}, ...
      regexprep(sprintf('%0.2f',sgn(i)),'^(-?)0\.','$1.')),1:numel(nets),'UniformOutput',false),' ')]; % (e.g. .83)
    E{end+1} = [gry 'axial: networks per side, sagittal: parts (ring: left-right), matrix: z'];
  end

  % blocks with half lines between them (empty entries), for DWI the
  % processing (DTI setup, mixed DTI, coregistration) before the ratings
  txt = {}; B = {Q,R,P,Gv,L,A,E};
  if strcmp(F.datatype,'dwi') && ~issurf, B = {Q,P,R,Gv,L,A,E}; end
  for bi = 1:numel(B)
    if isempty(B{bi}), continue; end
    if ~isempty(txt), txt{end+1} = ''; end %#ok<AGROW>
    txt = [txt B{bi}]; %#ok<AGROW>
  end
end
% =========================================================================
function Fs = renderSubjectOrder(Fs,ropts)
%renderSubjectOrder. Scans of one subject in the subject report: the
%  selected images of the subject perspective (if available) in the order
%  (1) original anatomical scans of the type of the segmentation (e.g.
%  T1w), (2) label map of the segmentation (c0) and the atlas labels
%  (lotter2025 GM regions), (3) normalized GM (mwc1), (4) DEC map with the
%  bias-corrected image as underlay, and (5)
%  mean EPI with the network, i.e. similar images of several scans
%  together (e.g. first all original T1w), ordered by session and BIDS
%  name. Without these images (e.g. without anatomical scan), all scans by
%  session, datatype (anat, dwi, func, perf, others), and BIDS name, where
%  derivatives follow their scan (first the bias-corrected image m and the
%  segmentation c0, the DTI maps FA, DEC, MD, AD, and RD, then the others
%  by prefix), without the quick surfaces (surface report, see
%  surfaceOrder). Only the first session for ropts.sessions.
  Fs  = Fs(~strcmp({Fs.kind},'surf')); % (quick surfaces in the surface report, see surfaceOrder)
  st  = regexprep({Fs(~cellfun('isempty',regexp({Fs.subtype},'_c0$','once'))).subtype},'_c0$',''); % (e.g. t1w)
  if isempty(st), st = {'t1w'}; end
  dec = unique({Fs(strcmp({Fs.kind},'dec')).subtype});
  sel = [st strcat(st,'_c0') strcat(st,'_lotter2025') strcat(st,'_mwc1') dec {'bold_conn'}];
  nr  = [ones(1,numel(st)) 2*ones(1,numel(st)) 3*ones(1,numel(st)) 4*ones(1,numel(st)) 5*ones(1,numel(dec)) 6];
  [iss,ri] = ismember({Fs.subtype},sel);
  if any(iss)
    Fs = Fs(iss); row = nr(ri(iss));
    [~,so] = sort(strcat(arrayfun(@(r) sprintf('%05.1f',r),row,'UniformOutput',false),'|',{Fs.ses},'|',{Fs.bidsname})); Fs = Fs(so);
    if ropts.sessions && ~isempty(Fs), Fs = Fs( strcmp({Fs.ses},Fs(1).ses) ); end
    return
  end
  dto = {'anat','dwi','func','perf'};
  [~,dti] = ismember({Fs.datatype},dto); dti(dti==0) = numel(dto) + 1;
  pro = {'','m','c0','FA','DEC','MD','AD','RD'};
  [~,pri] = ismember({Fs.prefix},pro); pri(pri==0) = numel(pro) + 1;
  key = strcat({Fs.ses},'|',cellstr(num2str(dti(:)))','|',{Fs.datatype},'|',{Fs.bidsname},'|', ...
    cellstr(num2str(pri(:)))','|',{Fs.prefix});
  [~,so] = sort(key); Fs = Fs(so);
  if ropts.sessions && ~isempty(Fs)
    Fs = Fs( strcmp({Fs.ses},Fs(1).ses) );
  end
end
% =========================================================================
function Fu = surfaceOrder(Fs,ropts)
%surfaceOrder. Surface composites of one subject in the surface report
%  (see surfComposite): by session, then the T1w intensity, atlas regions,
%  thickness, curvature, and depth of the quick surfaces of the T1w (i.e.
%  the atlas as second row as in the volume reports),
%  the superficial WM directions of the DEC map (of the mixed DTI if
%  available, otherwise of each DWI scan), and the mean EPI, and by BIDS
%  name. Only the first session for ropts.sessions.
  Fu  = Fs(strcmp({Fs.kind},'surf'));
  if isempty(Fu), return; end
  for ses = unique({Fu.ses}) % (DEC of the mixed DTI of the session)
    s = strcmp({Fu.ses},ses{1});
    if any(s & strcmp({Fu.prefix},'mixDECsurf')), Fu(s & strcmp({Fu.prefix},'DECsurf')) = []; end
  end
  tag = {'surfT1w','surfatlas','surfthickness','surfcurvature','surfdepth','DECsurf','mixDECsurf','meansurf'};
  [~,ri] = ismember({Fu.prefix},tag); ri(ri == 0) = numel(tag) + 1;
  [~,so] = sort(strcat({Fu.ses},'|',arrayfun(@(r) sprintf('%02d',r),ri,'UniformOutput',false),'|',{Fu.bidsname})); Fu = Fu(so);
  if ropts.sessions, Fu = Fu( strcmp({Fu.ses},Fu(1).ses) ); end
end
% =========================================================================
function S = renderScanSlices(F,K,ropts,Pcache)
%renderScanSlices. Sampled slices of a scan (with cache).
%  Each scan is read only once and all slices K ([orientation position]
%  rows) are sampled in MNI space and scaled together to uint8. The result
%  is saved in Pcache and reused if the source file, its QC maps, the
%  registration, and the sampling parameters were not changed and the cache
%  includes all requested slices. This avoids reading all images again (e.g.
%  for large datasets) and keeps the slices for further outputs (e.g. HTML).
%  With the denoised average of the QC (F.qcmaps, see cat_io_dcm2bids_qc),
%  it is sampled instead of the first volume of 4D data.
%  The DTI maps have fixed intensity windows (see renderWindow) and the DEC
%  map (volumes red, green, blue) and the composite images give color
%  slices S.C (uint8 n x n x 3 x slices, otherwise empty).
%  S.Y (uint8 slices), S.Yov (overlay labels: 1-3 lines of the x/y/z-planes),
%  S.lab (text labels of the regions of each slice of the atlas and DEC
%  composites, see sliceLabels), S.K (slices), S.readerr, header information of the scan (S.dim, S.vx,
%  S.nvol), S.qc (1 - denoised average), and S.new (newly sampled).
  n   = round(ropts.fov / ropts.res);
  srcdate = dateOf(F.file);
  qcmaps = struct2cell(F.qcmaps); qcdate = nan(1,numel(qcmaps));
  for mi = 1:numel(qcmaps), D = dir(qcmaps{mi}); if ~isempty(D), qcdate(mi) = D(1).datenum; end; end
  par = struct('version',32,'srcdate',srcdate,'qc',{fieldnames(F.qcmaps)'},'qcdate',qcdate, ...
    'kind',F.kind,'part',{{F.under F.over}},'partdate',[dateOf(F.under) dateOf(F.over)], ...
    'T',F.T,'Tu',F.Tu,'fov',ropts.fov,'res',ropts.res,'interp',ropts.interp, ...
    'c0',F.c0,'c0date',dateOf(F.c0),'other',~isempty(otherT1w(F)));

  % cached slices
  if ropts.cache && exist(Pcache,'file')
    try
      C = load(Pcache,'S','par');
      [isK,ki] = ismember(K,C.S.K,'rows');
      if isequal(C.par,par) && all(isK)
        S = C.S; S.K = K; S.Y = S.Y(:,:,ki); S.Yov = S.Yov(:,:,ki); S.lab = S.lab(ki); S.new = 0;
        if ~isempty(S.C), S.C = S.C(:,:,:,ki); end
        return
      end
    end
  end

  S = struct('K',K,'Y',zeros(n,n,size(K,1),'uint8'),'Yov',zeros(n,n,size(K,1),'uint8'),'C',[], ...
    'lab',{cell(1,size(K,1))},'readerr',0,'dim',[],'vx',[],'nvol',nan,'qc',0,'new',1,'hist',[]);
  try
    % header (for .nii.gz without decompressing the whole file), where 4D
    % data is represented by its denoised average or first volume (see
    % below), i.e. only images with up to 3 volumes are read completely
    % (spm_vol of a .nii.gz reads all volumes as double, e.g. 2.6 GB for a
    % 112x112x64x403 BOLD), e.g. the DEC map
    Pf = sourceFile(F.file);
    [~,dim,mat] = cat_io_dcm2bids_helper('niiHeaderInfo',Pf);
    S.nvol = dim(4); S.dim = dim(1:3); S.vx = sqrt(sum(mat(1:3,1:3).^2));
    if S.nvol > 3
      V = struct('dim',S.dim,'mat',mat); Vall = V; % (geometry of the volume, see renderSlice)
    else
      txt = evalc('V = spm_vol(Pf);'); %#ok<NASGU> % avoid gz-messages
      Vall = V; V = V(1);
    end
  catch
    S.readerr = 1; % e.g. corrupted files
  end
  if ~S.readerr && ~isempty(F.T)
    try
      % denoised average of 4D data of the QC (if it has finite values)
      Yvol = [];
      if isfield(F.qcmaps,'denoisedavg')
        [Yvol,Vu] = renderAverage(F.qcmaps.denoisedavg);
        if ~isempty(Yvol), V = Vu; S.qc = 1; end
      end
      % first volume of other 4D data (without reading the whole file)
      if isempty(Yvol) && S.nvol > 3
        try
          Yvol = cat_io_dcm2bids_helper('niiVolume',Pf,1);
        catch % (e.g. NIfTI-2)
          txt = evalc('V = spm_vol(Pf);'); V = V(1); %#ok<NASGU>
        end
      end

      % B-spline coefficients of the volume (non-finite values set to 0)
      % for higher interpolation degrees or volumes in memory, otherwise
      % direct sampling
      if ropts.interp > 1 || ~isempty(Yvol)
        if isempty(Yvol), Yvol = spm_read_vols(V); end
        Yvol(~isfinite(Yvol)) = 0;
        C    = spm_bsplinc(Yvol,[ropts.interp*[1 1 1] 0 0 0]); clear Yvol
      else
        C    = [];
      end
      Ys   = zeros(n,n,size(K,1),'single');
      for ki = 1:size(K,1)
        [Ys(:,:,ki),S.Yov(:,:,ki)] = renderSlice(C,V,F.T,K(ki,1),K(ki,2),ropts);
      end
      clear C
      % common intensity scaling of all slices of the scan (fixed for DTI
      % maps), for anatomical scans with segmentation the 98th percentile of
      % the WM (label map c0 > 2.5) as upper limit, i.e. bright fat or skull
      % do not darken the brain and the noise of the WM stays visible
      clim = renderWindow(F);
      if isempty(clim)
        Yv   = Ys(Ys~=0);
        clim = [cat_stat_prctile(Yv,1) cat_stat_prctile(Yv,99)];
        if ~isempty(F.c0) && ~any(strcmp(F.kind,{'dec','atlas'})) % (composites: the underlay, see below)
          try
            wm = sampleSlices(F.c0,1,F.T,K,ropts) > 2.5 & Ys ~= 0;
            if nnz(wm) > 100, clim(2) = cat_stat_prctile(Ys(wm),98); end
          end
        end
        if ~(numel(clim)==2 && all(isfinite(clim)) && diff(clim)>0), clim = [0 max(1,max(Ys(:)))]; end
      end
      S.Y  = uint8(255 * min(1,max(0,(Ys - clim(1)) / diff(clim))));

      % label map of the segmentation and the segmented anatomical scan
      % with the ventricles in blue (see ventricleSlices)
      if strcmp(F.prefix,'c0') && strcmp(F.datatype,'anat')
        try, S.C = ventricleSlices(S.Y,Ys,K,ropts); end %#ok<TRYNC>
        try, S.hist = tissueHistogram(F); end %#ok<TRYNC>
      elseif isempty(F.prefix) && strcmp(F.datatype,'anat') && ~isempty(F.c0)
        try, S.C = ventricleSlices(S.Y,sampleSlices(F.c0,1,F.T,K,ropts),K,ropts); end %#ok<TRYNC>
      end

      % color slices of the DEC map of DTI (volumes red, green, and blue)
      if strcmp(F.prefix,'DEC') && numel(Vall) == 3
        S.C = zeros(n,n,3,size(K,1),'uint8');
        for ci = 1:3
          Cc = [];
          if ropts.interp > 1
            Yd = spm_read_vols(Vall(ci)); Yd(~isfinite(Yd)) = 0; Cc = spm_bsplinc(Yd,[ropts.interp*[1 1 1] 0 0 0]);
          end
          for ki = 1:size(K,1)
            S.C(:,:,ci,ki) = uint8(255 * min(1,max(0,(renderSlice(Cc,Vall(ci),F.T,K(ki,1),K(ki,2),ropts) - clim(1)) / diff(clim))));
          end
        end
      end

      % composite images (see the help of this file)
      switch F.kind
        case 'dec'  % DEC map (direction as color, FA as opacity) on the darkened underlay (own registration,
                    % window by the WM of its label map as for anatomical scans, e.g. for bright fat)
          u  = sampleSlices(F.under,1,F.Tu,K,ropts); g = windowSlices(u);
          if ~isempty(F.c0)
            try
              wm = sampleSlices(F.c0,1,F.Tu,K,ropts) > 2.5 & u ~= 0; v = u(u ~= 0);
              if nnz(wm) > 100, g = min(1,max(0,(u - cat_stat_prctile(v,1)) / max(eps,cat_stat_prctile(u(wm),98) - cat_stat_prctile(v,1)))); end
            end
          end
          g  = 0.6 * g;
          d  = cat(4,sampleSlices(F.file,1,F.T,K,ropts),sampleSlices(F.file,2,F.T,K,ropts),sampleSlices(F.file,3,F.T,K,ropts));
          fa = sqrt(sum(d.^2,4)); a = 0.9 * min(1,max(0,(fa - 0.1) / 0.35)); % (no colors for low FA, e.g. GM)
          S.C = (1-a).*g + a.*(d ./ max(eps,max(d,[],4)));
          if ~isempty(F.over) % (abbreviations of the major WM tracts of the T1w, their FA in the information panel)
            [Lt,Gt] = majorTractSlices(round(sampleSlices(F.over,1,F.Tu,K,ropts,0))); Lt = modeFilter(Lt);
            S.lab = arrayfun(@(ki) sliceLabels(Lt(:,:,ki),1:numel(Gt.abbr),Gt.abbr,[1 1 1],40,ropts,false),1:size(K,1),'UniformOutput',false);
          end
          S.C = uint8(255 * permute(S.C,[1 2 4 3]));
        case 'atlas' % GM regions of the lotter2025 atlas (FreeSurfer colors, nearest neighbor with 3x3 majority, see
                     % modeFilter, also in the partial volume of the GM, see fillLabels) with the GM of the label map
                     % of the segmentation as opacity (up to 70%, as the FA of the DEC map), and the abbreviations
                     % of the larger GM regions (see sliceLabels), on the underlay (window by the WM of the label
                     % map of the segmentation as for anatomical scans)
          u  = sampleSlices(F.under,1,F.Tu,K,ropts); g = windowSlices(u);
          if ~isempty(F.c0)
            try
              wm = sampleSlices(F.c0,1,F.Tu,K,ropts) > 2.5 & u ~= 0; v = u(u ~= 0);
              if nnz(wm) > 100, g = min(1,max(0,(u - cat_stat_prctile(v,1)) / max(eps,cat_stat_prctile(u(wm),98) - cat_stat_prctile(v,1)))); end
            end
          end
          an = atlasOf(F.prefix);
          L  = modeFilter(round(sampleSlices(F.file,1,F.T,K,ropts,0)));
          if isempty(F.c0), gm = single(L > 0); else, gm = max(0,1 - abs(sampleSlices(F.c0,1,F.Tu,K,ropts) - 2)); end
          gm = convn(gm,[1 2 1]' * [1 2 1] / 16,'same'); % (less noise of the GM/WM partial volume, e.g. in the thalamus)
          L  = fillLabels(L,gm > 0); [c,a] = labelColors(L,an); a = 0.7 * gm .* (a > 0);
          S.C = uint8(255 * permute((1-a).*g + a.*c,[1 2 4 3]));
          T  = cat_io_dcm2bids_pp_anat('atlasTable',an);
          S.lab = arrayfun(@(ki) sliceLabels(L(:,:,ki) .* (gm(:,:,ki) > 0.5),T.id,T.abbr,[1 1 1],150,ropts,false),1:size(K,1),'UniformOutput',false);
        case 'conn' % mean EPI (the network is drawn as vector graphics on the pages, see networkGeometry)
          S.C = [];
        case 'surf' % views of the quick surfaces of the T1w (see surfaceViews) with the abbreviations of the
                    % larger visible atlas regions (surfatlas)
          [S.C,L,S.hist] = surfaceViews(F,K,ropts);
          if ~isempty(L)
            T = cat_io_dcm2bids_pp_anat('atlasTable','lotter2025_aparc');
            S.lab = arrayfun(@(ki) sliceLabels(double(L(:,:,ki)),T.id,T.abbr,[1 1 1],150,ropts,false,30),1:size(K,1),'UniformOutput',false);
          end
      end
    catch
      S.readerr = 1; % e.g. unsupported datatype
    end
  end
  if ropts.cache
    try
      if ~exist(fileparts(Pcache),'dir'), mkdir(fileparts(Pcache)); end
      save(Pcache,'S','par');
    end
  end
end
% =========================================================================
function C = ventricleSlices(Y,Ys,K,ropts)
%ventricleSlices. Color slices (uint8 n x n x 3 x slices) of the gray
%  slices Y (e.g. the label map of the segmentation or the T1w) with the
%  ventricles in blue: CSF (partial volume of the label map of the
%  segmentation Ys: CSF 1, GM 2, WM 3) of the connected CSF areas of each
%  slice that overlap the ventricles of the lotter2025 atlas in MNI space
%  (lateral and inferior lateral ventricle, at the same MNI positions as
%  the slices, i.e. by the affine registration of the session; not the 3rd
%  and 4th ventricle, as they are difficult to separate from the CSF
%  around them),
%  within 8 mm of the atlas ventricles, smoothed (1 mm) and with 70%
%  opacity (30% transparency).
  persistent ids
  if isempty(ids)
    T = cat_io_dcm2bids_pp_anat('atlasTable','lotter2025_aparc');
    ids = T.id(~cellfun('isempty',regexp(T.name,'Vent(ricle)?$','once')) & cellfun('isempty',regexp(T.name,'^(3rd|4th)','once')));
  end
  Pa = fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym','lotter2025_aparc.nii');
  Lv = ismember(round(sampleSlices(Pa,1,eye(4),K,ropts,0)),ids);
  r  = max(1,round(8 / ropts.res)); [x,y] = meshgrid(-r:r); disk = double(x.^2 + y.^2 <= r^2);
  sg = 1 / ropts.res; x = -ceil(2*sg):ceil(2*sg); gk = exp(-x.^2 / (2*sg^2)); gk = gk' * gk / sum(gk)^2; % (smoothing, 1 mm)
  csf = max(0,min(1,2 - Ys)) .* (Ys > 0.5);
  g  = single(Y) / 255; C = repmat(permute(g,[1 2 4 3]),[1 1 3 1]); bl = [0.25 0.5 1];
  for ki = 1:size(K,1)
    m  = csf(:,:,ki) > 0.5;
    cc = spm_bwlabel(double(m),6); hit = unique(cc(Lv(:,:,ki) & m)); hit(hit == 0) = [];
    v  = ismember(cc,hit) | (Lv(:,:,ki) & csf(:,:,ki) > 0); % (connected CSF areas of the ventricles)
    v  = v & conv2(double(Lv(:,:,ki)),disk,'same') > 0;      % (within 8 mm of the atlas ventricles)
    a  = 0.7 * min(1,conv2(csf(:,:,ki) .* v,gk,'same'));
    for ci = 1:3, C(:,:,ci,ki) = (1 - a) .* C(:,:,ci,ki) + a * bl(ci); end
  end
  C = uint8(255 * C);
end
% =========================================================================
function D = dwiSetup(Pdir,bidsname)
%dwiSetup. Scans of the DTI setup of the DWI scan bidsname (or its maps) in
%  its raw BIDS directory Pdir (<sub>/<ses>/dwi): the number of spin-echo
%  field maps of the session (fmap/*_epi), the number of reference scans
%  (DWI scans with another phase-encoding direction, e.g. the PA refscan of
%  an AP DWI), and the number of diffusion directions (volumes with b > 25)
%  of the scan and of its reference scans (maximum) with their direction
%  labels (dir entity or AP/PA/LR/RL at the end of the acq label, otherwise
%  the PhaseEncodingDirection of the sidecar, e.g. j-).
  D  = struct('fmap',0,'ref',0,'dir',{{'',''}},'ndir',[nan nan]);
  Pd = dir(fullfile(Pdir,'*_dwi.bval')); nd = nan(1,numel(Pd)); dl = repmat({''},1,numel(Pd)); own = false(1,numel(Pd));
  for i = 1:numel(Pd)
    nam = regexprep(Pd(i).name,'\.bval$','');
    try, b = load(fullfile(Pdir,Pd(i).name)); nd(i) = nnz(b > 25); end %#ok<TRYNC>
    dl{i} = peLabel(fullfile(Pdir,[nam '.json']),nam);
    own(i) = strcmp(nam,bidsname);
  end
  mydir = peLabel(fullfile(Pdir,[bidsname '.json']),bidsname);
  if ~any(own) && ~isempty(Pd) % (maps of a scan with another name: the scan of its direction with most directions)
    own = strcmp(dl,mydir) & nd == max(nd(strcmp(dl,mydir)));
  end
  ref = ~strcmp(dl,mydir) & ~own;
  D.fmap = numel(dir(fullfile(fileparts(Pdir),'fmap','*_epi.nii*')));
  D.ref  = nnz(ref);
  D.dir  = {mydir,''}; if any(own), D.ndir(1) = max(nd(own)); end
  if any(ref), r = find(ref); [D.ndir(2),m] = max(nd(r)); D.dir{2} = dl{r(m)}; end
end
% =========================================================================
function l = peLabel(Pj,nam)
%peLabel. Phase-encoding direction label of the scan nam: the dir entity,
%  otherwise AP, PA, LR, or RL at the end of the acq label, otherwise the
%  PhaseEncodingDirection of its sidecar Pj (e.g. j-), empty if unknown.
  t = regexp(nam,'_dir-([^_]+)','tokens','once');
  if isempty(t), t = regexp(nam,'_acq-[^_]*?(AP|PA|LR|RL)(?=_)','tokens','once'); end
  if ~isempty(t), l = t{1}; return; end
  l = '';
  if exist(Pj,'file')
    try, J = cat_io_json(Pj); if isfield(J,'PhaseEncodingDirection'), l = char(J.PhaseEncodingDirection); end, end %#ok<TRYNC>
  end
end
% =========================================================================
function H = tissueHistogram(F)
%tissueHistogram. Intensity histogram of the bias-corrected anatomical scan
%  (m, in the database next to the label map F, see sourceFile) in the
%  brain (label map > 0.5) and the Gaussian mixture of the GM, WM, and CSF
%  classes of the SPM segmentation (seg8.mat: mg, mn, vr of the classes
%  1-3 by lkp), scaled to the voxels of each class of the label map, e.g.
%  to show the tissue contrast and the fit of the segmentation (see
%  renderRowPages). Empty without these files.
  H = [];
  Pc = sourceFile(F.file); [pth,nam,ext] = fileparts(Pc);
  if strcmp(ext,'.gz'), [~,nam] = fileparts(nam); ext = ['.nii' ext]; end
  base = regexprep(nam,'^c0','');
  Pm = fullfile(pth,['m' base ext]); Ps = fullfile(pth,[base '_seg8.mat']);
  if ~exist(Pm,'file') || ~exist(Ps,'file'), return; end
  s = load(Ps,'mg','mn','vr','lkp');
  txt = evalc('Vm = spm_vol(Pm); Vc = spm_vol(Pc); Ym = spm_read_vols(Vm(1)); Yc = spm_read_vols(Vc(1));'); %#ok<NASGU> (avoid gz-messages)
  b  = Yc > 0.5 & isfinite(Ym); y = Ym(b); c = round(Yc(b)); clear Ym Yc
  mn = s.mn(:)'; vr = s.vr(:)'; lkp = s.lkp(:)'; mg = s.mg(:)'; % (one channel)
  wm = sum(mg(lkp == 2) .* mn(lkp == 2));
  x  = linspace(0,1.3 * wm,121); x = (x(1:end-1) + x(2:end)) / 2; bw = x(2) - x(1);
  h  = histcounts(y,[x - bw/2 x(end) + bw/2]);
  g  = zeros(3,numel(x)); lab = [2 3 1];           % (SPM classes GM, WM, CSF and their labels of c0)
  for k = 1:3
    i = find(lkp == k); nk = nnz(c == lab(k));
    for j = i, g(k,:) = g(k,:) + mg(j) * exp(-(x - mn(j)).^2 / (2*vr(j))) / sqrt(2*pi*vr(j)); end
    g(k,:) = nk * bw * g(k,:);
  end
  H = struct('type','tissue','x',single(x),'h',single(h),'g',single(g));
end
% =========================================================================
function [col,rng,cm,unit] = surfaceScale(prefix)
%surfaceScale. Column col of the vertex values of the quick surfaces (see
%  cat_io_dcm2bids_pp_surf: thickness, intensity, curvature, depth, ROIid),
%  value range rng, colormap cm, and unit of the surface measure prefix
%  (see surfaceColors), empty for measures without colormap (e.g. atlas).
  col = []; rng = []; cm = []; unit = '';
  switch prefix
    case 'surfT1w',       col = 2; rng = [0.45 0.9]; cm = gray(256);   unit = '';
    case 'surfthickness', col = 1; rng = [0.5 5];    cm = jet(256);    unit = 'mm';
    case 'surfcurvature', col = 3; rng = [15 55];    cm = hot(320); cm = cm(65:end,:); unit = char(176); % (without black)
    case 'surfdepth',     col = 4; rng = [0 25];     cm = flipud(bone(256)); unit = 'mm';
  end
end
% =========================================================================
function [A,a] = tissueAsymmetry(R)
%tissueAsymmetry. Asymmetry (left - right in % of the mean) of the GM, WM,
%  and CSF volumes A (Vgm, Vwm, Vcsf of the regions of each hemisphere of
%  the regional volumes R of the lotter2025 atlas, e.g. the lateral
%  ventricles for the CSF) and of their sum a (hemisphere volume).
  A = nan(1,3); fn = {'Vgm','Vwm','Vcsf'}; v = zeros(3,2); k = fieldnames(R); hs = 'lr';
  for hi = 1:2
    kh = k(startsWith(k,hs(hi)));
    for ti = 1:3
      for ri = 1:numel(kh)
        if isfield(R.(kh{ri}),fn{ti}) && isfinite(R.(kh{ri}).(fn{ti})), v(ti,hi) = v(ti,hi) + R.(kh{ri}).(fn{ti}); end
      end
    end
  end
  ok = sum(v,2) > 0; A(ok) = 200 * (v(ok,1) - v(ok,2)) ./ sum(v(ok,:),2);
  a  = nan; if any(ok), a = 200 * (sum(v(:,1)) - sum(v(:,2))) / sum(v(:)); end
end
% =========================================================================
function v = ventricleVolume(R,keys)
%ventricleVolume. CSF volume (ml) of the ventricles keys (default: lateral,
%  inferior lateral, 3rd, and 4th ventricle) of the regional volumes R of
%  the lotter2025 atlas of the segmentation (NaN without these regions).
  if ~exist('keys','var'), keys = {'lLV','rLV','lILV','rILV','bV3','bV4'}; end
  k = intersect(fieldnames(R),keys); v = nan;
  if isempty(k), return; end
  v = sum(cellfun(@(f) fieldValue(R.(f),'Vcsf',0),k));
end
% =========================================================================
function j = meanJacobian(P)
%meanJacobian. Mean Jacobian determinant of the spatial normalization in
%  the GM, i.e. the ratio of the modulated (mwc1, image P) and unmodulated
%  (wc1, same directory, also in the database, see sourceFile) normalized
%  GM, NaN if not available.
  j = nan;
  try
    Pm = sourceFile(P); [pth,nam,ext] = fileparts(Pm);
    Pw = fullfile(pth,[regexprep(nam,'^mwc1','wc1') ext]);
    if strcmp(Pw,Pm) || ~exist(Pw,'file'), return; end
    txt = evalc('Vm = spm_vol(Pm); Vw = spm_vol(Pw);'); %#ok<NASGU>
    Ym = spm_read_vols(Vm(1)); Yw = spm_read_vols(Vw(1)); m = Yw > 0.1 & isfinite(Ym) & isfinite(Yw);
    if nnz(m) > 0, j = sum(Ym(m)) / sum(Yw(m)); end
  end
end
% =========================================================================
function [Y,V] = renderAverage(P)
%renderAverage. Denoised average P of 4D data of the QC (see
%  cat_io_dcm2bids_qc) as image Y with the header V (same space as the
%  first volume of the scan, empty without finite values, e.g. of a failed
%  QC).
  txt = evalc('V = spm_vol(P);'); %#ok<NASGU>
  Y   = single(spm_read_vols(V));
  if ~any(isfinite(Y(:)) & Y(:)~=0), Y = []; V = []; end
end
% =========================================================================
function Fg = renderSortScans(Fg,ropts)
%renderSortScans. Order of the scans of one image type.
%  By subject and session name, optionally only the first session of each
%  subject. For sort='SQR', the subjects are ordered by their worst
%  rating (unrated subjects at the end), whereas the sessions of a subject
%  stay together in their original order.
  [~,so] = sort( strcat({Fg.sub},'_',{Fg.ses},'_',{Fg.file}) ); Fg = Fg(so);
  if ropts.sessions
    [~,ui] = unique({Fg.sub},'first'); Fg = Fg(sort(ui));
  end
  if strcmpi(ropts.sort,'SQR')
    [subs,~,si] = unique({Fg.sub},'stable');
    wSQR = -inf(1,numel(subs));
    for i = 1:numel(subs)
      v = [Fg(si==i).SQR]; v = v(~isnan(v));
      if ~isempty(v), wSQR(i) = max(v); end
    end
    [~,so]   = sort(wSQR,'descend');   % stable for equal ratings
    rk(so)   = 1:numel(so);
    [~,fo]   = sort(rk(si));            % stable, i.e., sessions keep their order
    Fg = Fg(fo);
  end
end
% =========================================================================
function sl = renderSliceList(s)
%renderSliceList. Slices as [orientation position] rows given by a matrix,
%  a (GUI) structure array or cell with the fields orient and pos, or a
%  cell of [orientation position] pairs.
  if isempty(s)
    sl = zeros(0,2);
  elseif isnumeric(s)
    sl = double(s);
  elseif isstruct(s)
    sl = [reshape([s.orient],[],1) reshape([s.pos],[],1)];
  elseif iscell(s)
    sl = cell2mat(cellfun(@renderSliceList,s(:),'UniformOutput',false));
  else
    error('cat_io_dcm2bids_render:slices','Unknown slice definition.');
  end
end
% =========================================================================
function K = epiSlices(F,K)
%epiSlices. Slices K ([orientation position] rows) of the image F, where
%  the sagittal slice x=0 of EPI images (datatypes func, dwi, and perf,
%  also their maps and composites) is replaced by x=+30, as the midline
%  shows little of their lower resolution (e.g. the cortex, insula, and
%  hippocampus at x=+30), and of the modulated GM map (mwc1) by x=-30
%  (more cortex than the midline).
  if strcmp(F.kind,'surf'), K = [1 -1; 3 0; 1 1]; return; end % (views of the surfaces: left, top, right, see surfViewName)
  if any(strcmp(F.datatype,{'func','dwi','perf'})), K(K(:,1) == 1 & K(:,2) == 0,2) = 30; end
  if strcmp(F.prefix,'mwc1'), K(K(:,1) == 1 & K(:,2) == 0,2) = -30; end
end
% =========================================================================
function t1 = otherT1w(F)
%otherT1w. BIDS name of the T1w of another session that the DTI or rs-fMRI
%  of the image F used (session without anatomical scan, see
%  method.T1w_other_session of cat_io_dcm2bids_pp_dwi/_rsfmri), otherwise ''.
  t1 = '';
  if isstruct(F.pp) && isfield(F.pp,'method') && isfield(F.pp.method,'T1w_other_session') && ...
      isequal(F.pp.method.T1w_other_session,true) && isfield(F.pp.method,'T1w')
    t1 = regexprep(char(F.pp.method.T1w),'\.nii(\.gz)?$','');
  end
end
% =========================================================================
function s = anatOther(F)
%anatOther. Warning of a session without anatomical scan in the image F
%  (TeX, e.g. 'no ses-w0001 T1w -> use ses-w0000 T1w', otherwise ''): the
%  anatomical rows of the other session in the session report (F.foreign)
%  and all images of the session that rely on the T1w of the other session
%  (F.t1other, i.e. the DTI and rs-fMRI results and the scans with the
%  registration by their coregistration).
  s = ''; t = {};
  if ~isempty(F.foreign)
    t = [{F.foreign F.ses} regexp(F.bidsname,'_([^_]+)$','tokens','once')];
  elseif ~isempty(F.t1other)
    t = [{F.ses} regexp(F.t1other,'_(ses-[^_]+)_','tokens','once') regexp(F.t1other,'_([^_]+)$','tokens','once')];
  end
  if numel(t) == 3, s = sprintf('no %s %s \\rightarrow use %s %s',t{1},t{3},t{2},t{3}); end
end
% =========================================================================
function T = sessionTransform(Paff,ropts)
%sessionTransform. Transformation from world to MNI space of the session
%  registration Paff (catDCM2BIDSaffine_*.json, affine or rigid part by
%  ropts.slicemode), empty if not available.
  T = [];
  if ~exist(Paff,'file'), return; end
  try
    A = cat_io_json(Paff);
    if strcmp(ropts.slicemode,'mni'), T = A.Affine; else, T = A.Rigid; end
    if isnumeric(T) && isequal(size(T),[4 4]), T = double(T); else, T = []; end
  catch
    T = [];
  end
end
% =========================================================================
function Yrgb = renderTileRGB(Y,Yov,ovc,Yc)
%renderTileRGB. Gray-scale slice (uint8) with colored overlay lines (Yov
%  1-3), or the color slice Yc (uint8 n x n x 3, e.g. of the DEC map of
%  DTI) with the overlay lines.
  if exist('Yc','var') && ~isempty(Yc)
    Yrgb = single(Yc)/255;
  else
    Yg   = single(Y)/255; Yrgb = cat(3,Yg,Yg,Yg);
  end
  for ci = 1:3
    Yc = Yrgb(:,:,ci);
    for k = 1:3, Yc(Yov==k) = ovc(k,ci); end
    Yrgb(:,:,ci) = Yc;
  end
end
% =========================================================================
function Yc = colorSlice(C,fi,k)
%colorSlice. Color slice k of scan fi of the color slices C (cell of
%  n x n x 3 x slices or empty for gray-scale images).
  if isempty(C{fi}), Yc = []; else, Yc = C{fi}(:,:,:,k); end
end
% =========================================================================
function C = colorSlices(C,k)
%colorSlices. Color slices k of all scans (see colorSlice).
  for fi = 1:numel(C), if ~isempty(C{fi}), C{fi} = C{fi}(:,:,:,k); end, end
end
% =========================================================================
function C = composite(F,kind,under,over,tag)
%composite. Composite image of the image F (see the composite images in
%  cat_io_dcm2bids_render): kind (dec, conn) with the underlay and
%  overlay files (or the connectivity matrix) as own image type with the
%  tag (e.g. dwi_DEC to dwi_DECt1w).
  C = F; C.kind = kind; C.under = under; C.over = over; C.prefix = tag; C.name = [F.name '_' tag];
  C.subtype = regexprep(F.subtype,['_' F.prefix '$'],['_' tag]);
  C.group   = fullfile(F.dataset,F.datatype,C.subtype);
end
% =========================================================================
function P = surfFiles(Fm)
%surfFiles. Quick surfaces of both hemispheres of the bias-corrected T1w
%  Fm (catDCM2BIDSsurf_<lh|rh>_<scan>.gii next to it, also in the
%  database, see cat_io_dcm2bids_pp_surf), otherwise empty.
  P = strcat(fullfile(fileparts(Fm.file),'catDCM2BIDSsurf_'),{'lh_','rh_'},Fm.bidsname,'.gii');
  if ~all(cellfun(@(f) exist(sourceFile(f),'file') > 0,P)), P = {}; end
end
% =========================================================================
function C = surfComposite(F,Fm,Pover,tag)
%surfComposite. Surface composite of the image F with the quick surfaces
%  of the bias-corrected T1w Fm (see surfFiles) and its registration as
%  own image type with the tag: the T1w intensity, thickness, and atlas
%  regions of the surfaces (surfT1w, surfthickness, surfatlas), and the
%  values of another image Pover on the surfaces, i.e. the superficial WM
%  directions of the DEC map (in the space of the T1w, otherwise of the 
%  scan by its coregistration, DECsurf, mixDECsurf)
%  and the mean EPI of the rs-fMRI by its coregistration (meansurf), with
%  the surface values of the T1w (seg, for the information panel).
  Ps = surfFiles(Fm);
  C  = composite(F,'surf',Ps{1},Pover,tag); C.Tu = Fm.T; C.c0 = Fm.c0; C.seg = [];
  Pj = fullfile(fileparts(Fm.file),['catDCM2BIDSsurf_' Fm.bidsname '.json']);
  if exist(Pj,'file'), try, C.seg = cat_io_json(Pj); end, end %#ok<TRYNC>
end
% =========================================================================
function [nam,v,va] = surfaceLobes(R,fn)
%surfaceLobes. Values v (lobes x left/right) of the measure fn (e.g.
%  thickness) of the cortical lobes nam (see atlasTable in
%  cat_io_dcm2bids_pp_anat) by the regional values R of the quick surfaces
%  (see cat_io_dcm2bids_pp_surf): area-weighted mean, or sum of the area,
%  and the area va of the lobes (e.g. for the mean of both hemispheres).
  T   = cat_io_dcm2bids_pp_anat('atlasTable','lotter2025_aparc');
  nam = {'frontal','temporal','parietal','occipital','cingulate','insula'}; v = nan(numel(nam),2); va = v; hs = 'lr';
  for li = 1:numel(nam)
    for si = 1:2
      k = T.key(strcmp(T.lobe,nam{li}) & startsWith(T.key,hs(si))); k = k(isfield(R,k));
      if isempty(k), continue; end
      a = cellfun(@(f) R.(f).area,k); x = cellfun(@(f) R.(f).(fn),k);
      if strcmp(fn,'area'), v(li,si) = sum(a); else, v(li,si) = sum(a .* x) / sum(a); end
      va(li,si) = sum(a);
    end
  end
end
% =========================================================================
function T = planeTransform(F)
%planeTransform. Transformation of the lines of the scanner planes of the
%  image F (see overlayLines), none for the views of the surfaces and the
%  derived anatomical images (e.g. m, c0, lotter2025, mwc1).
  T = F.T; if strcmp(F.kind,'surf') || (strcmp(F.datatype,'anat') && ~isempty(F.prefix)), T = []; end
end
% =========================================================================
function v = surfViewName(k)
%surfViewName. View of the surfaces for the slice k ([orientation
%  position], see epiSlices): left (sagittal, x < 0), right (sagittal,
%  x > 0), top (axial), or front (coronal).
  if k(1) == 1 && k(2) < 0, v = 'left'; elseif k(1) == 1, v = 'right'; elseif k(1) == 3, v = 'top'; else, v = 'front'; end
end
% =========================================================================
function [C,L,H] = surfaceViews(F,K,ropts)
%surfaceViews. Color views (uint8 n x n x 3 x views) of the quick surfaces
%  of the surface composite F (see surfComposite) for the views K (see
%  surfViewName), in MNI orientation (affine registration of the T1w) with
%  the same scale and center as the slices (field of view ropts.fov, i.e.
%  comparable between subjects and with the slices, see sliceMatrix), the
%  colors of the vertices (see surfaceColors), and a head light, and for
%  the atlas regions (surfatlas) the visible ROIid of each pixel L (n x n x
%  views, by a second view with the region index as unlit color, e.g. for
%  the labels of the regions, see sliceLabels), otherwise empty.
%  H is the histogram of the values of both hemispheres of measures with a
%  colormap (see surfaceScale, e.g. thickness 0.5-5 mm) for the colorbar of
%  the scan rows (see renderRowPages), otherwise empty.
  n  = round(ropts.fov / ropts.res);
  Ph = {F.under, strrep(F.under,'catDCM2BIDSsurf_lh_','catDCM2BIDSsurf_rh_')};
  fh = figure('Visible','off','Color','k','InvertHardcopy','off','Units','pixels','Position',[1 1 2*n 2*n],'GraphicsSmoothing','off');
  fhclean = onCleanup(@() close(fh));
  ax = axes('Parent',fh,'Position',[0 0 1 1],'Color','k'); hold(ax,'on'); h = gobjects(1,2); col = cell(1,2); lab = cell(1,2); val = lab;
  for si = 1:2
    G = gifti(sourceFile(Ph{si})); V = double(G.vertices); Fa = double(G.faces); D = double(G.cdata);
    W = [V ones(size(V,1),1)] * F.Tu(1:3,:)'; col{si} = surfaceColors(F,V,Fa,D); lab{si} = D(:,5); val{si} = D;
    h(si) = patch(ax,'Vertices',W,'Faces',Fa,'FaceVertexCData',col{si},'FaceColor','interp', ...
      'EdgeColor','none','FaceLighting','gouraud','AmbientStrength',0.45,'DiffuseStrength',0.65,'SpecularStrength',0.1);
  end
  axis(ax,'equal','off'); set(ax,'XLim',[-100 100],'YLim',[-130 100],'ZLim',[-80 110],'Projection','orthographic');
  H = []; [c,rng,cm,unit] = surfaceScale(F.prefix);
  if ~isempty(c) % (histogram of the values of the cortex of both hemispheres, e.g. for the colorbar)
    v = [val{1}(val{1}(:,5) > 0,c); val{2}(val{2}(:,5) > 0,c)]; e = linspace(rng(1),rng(2),61);
    H = struct('type','surf','x',single((e(1:end-1) + e(2:end))/2),'h',single(histcounts(min(rng(2),max(rng(1),v)),e)), ...
      'range',rng,'cmap',single(cm),'unit',unit);
  end
  tc = [0 -18 18]; dc = 1000;                        % (camera: center of the slices, see sliceMatrix)
  C = zeros(n,n,3,size(K,1),'uint8'); vis = {'off','on'};
  isl = strcmp(F.prefix,'surfatlas'); L = []; if isl, L = zeros(n,n,size(K,1),'uint16'); u = unique([lab{1}; lab{2}]); end
  for ki = 1:size(K,1)
    switch surfViewName(K(ki,:))
      case 'left',  vw = [-90 0]; sh = [1 0];
      case 'right', vw = [ 90 0]; sh = [0 1];
      case 'top',   vw = [  0 90]; sh = [1 1];
      otherwise,    vw = [180 0]; sh = [1 1];
    end
    set(h(1),'Visible',vis{sh(1) + 1}); set(h(2),'Visible',vis{sh(2) + 1});
    d  = [sind(vw(1))*cosd(vw(2)), -cosd(vw(1))*cosd(vw(2)), sind(vw(2))]; up = [0 0 1]; if vw(2) == 90, up = [0 1 0]; end
    set(ax,'CameraTarget',tc,'CameraPosition',tc + dc*d,'CameraUpVector',up,'CameraViewAngle',2*atand(ropts.fov/2/dc));
    delete(findobj(ax,'Type','light')); camlight(ax,'headlight');
    C(:,:,:,ki) = fitImage(print(fh,'-RGBImage','-r0'),n);
    if isl % (index of the region as red and green, blue as marker of the surface)
      for si = 1:2
        [~,k] = ismember(lab{si},u);
        set(h(si),'FaceVertexCData',[k k 128 + 0*k] / 255,'FaceColor','flat','FaceLighting','none');
      end
      I = double(print(fh,'-RGBImage','-r0')); I = I(round(linspace(1,size(I,1),n)),round(linspace(1,size(I,2),n)),:);
      k = I(:,:,1); k(I(:,:,3) ~= 128 | I(:,:,1) ~= I(:,:,2) | k < 1 | k > numel(u)) = 0;
      Ls = zeros(n,n); Ls(k > 0) = u(k(k > 0)); L(:,:,ki) = Ls;
      for si = 1:2, set(h(si),'FaceVertexCData',col{si},'FaceColor','interp','FaceLighting','gouraud'); end
    end
  end
end
% =========================================================================
function col = surfaceColors(F,V,Fa,D)
%surfaceColors. RGB colors (0-1) of the vertices V (faces Fa, T1w world
%  space) of a quick surface with the values D (columns thickness,
%  intensity, curvature, depth, and ROIid, see cat_io_dcm2bids_pp_surf) for
%  the surface composite F (see surfComposite): T1w intensity (gray, 0.45
%  to 0.9, i.e. GM 2/3), thickness (jet, 0.5 to 5 mm), absolute mean
%  curvature (hot, 15 to 55 degrees), sulcal depth (inverted bone, 0 to 25
%  mm), atlas regions
%  (lotter2025 colors), superficial WM directions (DEC map with the highest
%  FA 0 to 3 mm below the central surface at the half thickness, on the
%  darkened T1w intensity; the DEC map of the scan by its coregistration
%  if no DEC map in the space of the T1w), and mean EPI (relative to its
%  median, parula,
%  0.2 to 1.4), with the sulci darkened by the sulcal depth (up to 50% at
%  20 mm, not for the depth itself) and the medial wall in dark gray.
  clip = @(x) min(1,max(0,x));
  gi   = clip((D(:,2) - 0.45) / 0.45);
  switch F.prefix
    case {'surfT1w','surfthickness','surfcurvature','surfdepth'} % (see surfaceScale)
      [c,rng,cm] = surfaceScale(F.prefix); col = valueColors(D(:,c),rng,cm);
    case 'surfatlas'
      lc  = atlasColors('lotter2025_aparc',max(1,max(D(:,5)))); col = lc(max(1,D(:,5)),:);
    case {'DECsurf','mixDECsurf'}
      N  = vertexNormals(V,Fa); Po = sourceFile(F.over); evalc('Vd = spm_vol(Po);'); best = zeros(size(V,1),3); bn = zeros(size(V,1),1); %#ok<NASGU> (avoid gz-messages)
      M  = eye(4); if ~contains(F.over,'_DECt1w_'), M = inv(F.pp.coreg); end % (DEC map of the scan: T1w world to its world)
      for d = 0:0.5:3 % (inwards from the central surface)
        X   = Vd(1).mat \ (M * [(V - N .* (D(:,1)/2 + d))'; ones(1,size(V,1))]);
        rgb = cell2mat(arrayfun(@(k) spm_sample_vol(Vd(k),X(1,:),X(2,:),X(3,:),1)',1:3,'UniformOutput',false));
        nr  = sqrt(sum(rgb.^2,2)); u = nr > bn; best(u,:) = rgb(u,:); bn(u) = nr(u);
      end
      a   = 0.9 * clip((bn - 0.1) / 0.35);
      col = (1 - a) .* (0.6 * gi) + a .* (best ./ max(eps,max(best,[],2)));
    case 'meansurf'
      Po  = sourceFile(F.over); evalc('Ve = spm_vol(Po);'); Ve = Ve(1); %#ok<NASGU,NODEF> (avoid gz-messages)
      X   = Ve.mat \ (F.pp.coreg \ [V'; ones(1,size(V,1))]);  % (T1w world to the world of the scan)
      v   = spm_sample_vol(Ve,X(1,:),X(2,:),X(3,:),1)'; m = median(v(D(:,5) > 0 & v > 0));
      col = valueColors(v / max(eps,m),[0.2 1.4],parula(256));
    otherwise
      col = repmat(gi,1,3);
  end
  if ~strcmp(F.prefix,'surfdepth'), col = col .* (1 - 0.5 * clip(D(:,4) / 20)); end
  col(D(:,5) == 0,:) = 0.25;
end
% =========================================================================
function col = valueColors(v,range,cmap)
%valueColors. Colors of the values v by the colormap cmap in the range.
  i   = round(min(1,max(0,(v - range(1)) / diff(range))) * (size(cmap,1) - 1)) + 1; i(~isfinite(i)) = 1;
  col = cmap(i,:);
end
% =========================================================================
function N = vertexNormals(V,F)
%vertexNormals. Outward unit normals of the vertices V of the faces F
%  (area-weighted face normals, oriented away from the center).
  fn = cross(V(F(:,2),:) - V(F(:,1),:),V(F(:,3),:) - V(F(:,1),:),2);
  N  = zeros(size(V));
  for d = 1:3, N(:,d) = accumarray(F(:),repmat(fn(:,d),3,1),[size(V,1) 1]); end
  N  = N ./ max(eps,sqrt(sum(N.^2,2)));
  if mean(sum((V - mean(V,1)) .* N,2)) < 0, N = -N; end
end
% =========================================================================
function I = fitImage(I,n)
%fitImage. Image I (RGB uint8) resized to n x n pixels.
  if exist('imresize','file')
    I = imresize(I,[n n]);
  else
    I = I(round(linspace(1,size(I,1),n)),round(linspace(1,size(I,2),n)),:);
  end
end
% =========================================================================
function P = niiOf(P)
%niiOf. Existing NIfTI of the name P without extension (.nii.gz or .nii,
%  also in the database, see sourceFile), otherwise ''.
  if exist(sourceFile([P '.nii.gz']),'file'), P = [P '.nii.gz']; elseif exist(sourceFile([P '.nii']),'file'), P = [P '.nii']; else, P = ''; end
end
% =========================================================================
function P = sourceFile(P,D)
%sourceFile. File of the BIDS derivative P that is read, i.e. its database
%  file for a derivative that was not exported (opts.preprocessing = 1,
%  see registerDerivative in cat_io_dcm2bids_helper), otherwise P. All
%  names and outputs of the rendering use the BIDS name P, only the reading
%  uses the database file. The derivatives index D (map of the BIDS
%  derivatives to their database files, see derivativeIndex) is set once
%  per call of cat_io_dcm2bids_render by sourceFile('',D).
  persistent index
  if nargin > 1, index = D; return; end
  if ~isempty(index) && ~isempty(P) && isKey(index,P) && ~exist(P,'file'), P = index(P); end
end
% =========================================================================
function Pdb = databaseDir(PBIDS)
%databaseDir. Database directory catDCM2BIDSdb of the output directory of
%  the BIDS directory PBIDS (outdir/BIDSdir/BIDSsubdir), otherwise ''.
  Pdb = ''; P = PBIDS;
  for i = 1:3
    P = fileparts(P);
    if exist(fullfile(P,'catDCM2BIDSdb'),'dir'), Pdb = fullfile(P,'catDCM2BIDSdb'); return; end
  end
end
% =========================================================================
function d = dateOf(P)
%dateOf. Modification date of the file P (also in the database, see
%  sourceFile, NaN if not available).
  d = nan; if ~isempty(P), D = dir(sourceFile(P)); if ~isempty(D), d = D(1).datenum; end, end
end
% =========================================================================
function Ys = sampleSlices(P,vol,T,K,ropts,hold)
%sampleSlices. Slices K of the volume vol of the image P (linear
%  interpolation, or hold 0 for nearest neighbor, e.g. of labels, 0
%  outside) by the transformation T to MNI space (see renderSlice).
  if ~exist('hold','var'), hold = 1; end
  n = round(ropts.fov / ropts.res); Ys = zeros(n,n,size(K,1),'single');
  P = sourceFile(P);
  txt = evalc('V = spm_vol(P);'); V = V(min(vol,numel(V))); o = ropts; o.interp = hold; %#ok<NASGU>
  for ki = 1:size(K,1), Ys(:,:,ki) = renderSlice([],V,T,K(ki,1),K(ki,2),o); end
end
% =========================================================================
function [lc,la] = atlasColors(name,n)
%atlasColors. RGB colors lc (0-1) of the labels 1 to n of the atlas name
%  of CAT (ROIcolor of its table templates_MNI152NLin2009cAsym/<name>.csv,
%  gray for labels without color) and their opacity la (0 for the white
%  matter, i.e. White Matter in the name, otherwise 1).
  persistent cache
  if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
  if ~isKey(cache,name)
    C  = {}; Pc = fullfile(fileparts(mfilename('fullpath')),'templates_MNI152NLin2009cAsym',[name '.csv']);
    if exist(Pc,'file')
      C = regexp(fileread(Pc),'\r?\n','split'); C = C(~cellfun('isempty',strtrim(C)));
      C = cellfun(@(l) strsplit(l,';'),C,'UniformOutput',false);
    end
    id = []; rgb = zeros(0,3); wm = [];
    if numel(C) > 1
      hdr = C{1}; ic = find(strcmp(hdr,'ROIcolor')); ii = find(strcmp(hdr,'ROIid')); in = find(strcmp(hdr,'ROIname'));
      if ~isempty(ic) && ~isempty(ii)
        for k = 2:numel(C)
          v = str2double(strsplit(strtrim(C{k}{ic}),' '));
          if numel(v) == 3 && all(isfinite(v)), id(end+1) = str2double(C{k}{ii}); rgb(end+1,:) = v / 255; end %#ok<AGROW>
          if ~isempty(in) && ~isempty(regexpi(C{k}{in},'white.?matter','once')), wm(end+1) = str2double(C{k}{ii}); end %#ok<AGROW>
        end
      end
    end
    cache(name) = struct('id',id,'rgb',rgb,'wm',wm);
  end
  A  = cache(name); lc = 0.6 * ones(max(1,n),3); la = ones(max(1,n),1);
  ok = A.id >= 1 & A.id <= n; lc(A.id(ok),:) = A.rgb(ok,:);
  w  = A.wm(A.wm >= 1 & A.wm <= n); la(w) = 0;
end
% =========================================================================
function an = atlasOf(prefix)
%atlasOf. CAT atlas (table) of the atlas label map with the prefix (e.g.
%  lotter2025_aparc for lotter2025, see regionalVolumes in
%  cat_io_dcm2bids_pp_anat), otherwise the prefix.
  if strcmp(prefix,'lotter2025'), an = 'lotter2025_aparc'; else, an = prefix; end
end
% =========================================================================
function [c,a] = labelColors(L,name)
%labelColors. Colors c (0-1, size(L) x 3) and opacity a (0.5 for labels,
%  otherwise 0, without white matter, see atlasColors) of the label slices
%  L of the CAT atlas name.
  [lc,la] = atlasColors(name,max(1,max(L(:))));
  c  = zeros([size(L) 3],'single');
  for d = 1:3, cd = lc(:,d); c(:,:,:,d) = reshape(cd(max(1,L(:))),size(L)) .* (L > 0); end
  a  = 0.5 * single(L > 0) .* reshape(la(max(1,L(:))),size(L));
end
% =========================================================================
function L = fillLabels(L,m)
%fillLabels. Label slices L (n x n x slices) with the label of the nearest
%  labeled pixel of the slice in the mask m (e.g. the partial volume of the
%  GM around the label map of the GM, see cat_vbdist).
  for ki = 1:size(L,3)
    Ls = L(:,:,ki); f = m(:,:,ki) & Ls == 0; if ~any(Ls(:)) || ~any(f(:)), continue; end
    [~,I] = cat_vbdist(single(repmat(Ls > 0,1,1,3))); I = double(I(:,:,2));
    f = f & I > 0; Ls(f) = Ls(mod(I(f) - 1,numel(Ls)) + 1); L(:,:,ki) = Ls; % (index of the 3 slices)
  end
end
% =========================================================================
function [L,G] = majorTractSlices(L)
%majorTractSlices. Label slices L of the hcp1065 tracts as label slices of
%  the major tracts G (index, see majorTracts in cat_io_dcm2bids_pp_anat,
%  e.g. lSLF of SLF I-III, other tracts 0).
  G = cat_io_dcm2bids_pp_anat('majorTracts'); M = L; L(:) = 0;
  for gi = 1:numel(G.key), L(ismember(M,G.ids{gi})) = gi; end
end
% =========================================================================
function s = fmtValue(v)
%fmtValue. Short text of a value, e.g. .45 for 0.45 (two decimals).
  s = regexprep(sprintf('%0.2f',v),'^(-?)0\.','$1.');
end
% =========================================================================
function lab = sliceLabels(L,id,str,col,minarea,ropts,box,tile)
%sliceLabels. Text labels of the regions id (texts str, colors col, one
%  row or one per region) of the label slice L that cover at least minarea
%  mm2 of the slice, at the point of the region with the largest distance
%  to its border (i.e. within curved regions), without labels that would
%  overlap the label of a larger region (text size of drawSliceLabels in
%  the scan rows, i.e. about 0.85 x 1.6 mm per character on a tile of 42
%  mm, e.g. 30 mm of the surface report), with pixel positions x and y of
%  the slice and a black box (e.g. on the colored DEC map, see
%  drawSliceLabels).
  if ~exist('tile','var'), tile = 42; end
  lab = struct('x',{},'y',{},'str',{},'col',{},'box',{});
  if size(col,1) == 1, col = repmat(col,numel(id),1); end
  u = unique(L(L > 0)); u = u(ismember(u,id));
  if isempty(u), return; end
  area = arrayfun(@(k) nnz(L == k),u) * ropts.res^2; [area,o] = sort(area,'descend'); u = u(o);
  px = size(L,1) / tile; xyw = zeros(0,3);                     % pixel per mm of the tile, boxes of the labels
  for k = 1:numel(u)
    if area(k) < minarea, break; end
    m = L == u(k);
    try
      D = cat_vbdist(single(repmat(~m,1,1,3)),true(size(m,1),size(m,2),3)); D = D(:,:,2) .* m;
      [~,i] = max(D(:)); [y,x] = ind2sub(size(m),i);
    catch % (centroid of the region)
      [r,c] = find(m); [~,i] = min((r - mean(r)).^2 + (c - mean(c)).^2); y = r(i); x = c(i);
    end
    ri = find(id == u(k),1); w = (numel(str{ri}) * 0.85 + 0.6) * px;
    if ~isempty(xyw) && any(abs(xyw(:,1) - x) < (xyw(:,3) + w)/2 & abs(xyw(:,2) - y) < 1.8 * px), continue; end
    xyw(end+1,:) = [x y w]; %#ok<AGROW>
    lab(end+1) = struct('x',x,'y',y,'str',str{ri},'col',col(ri,:),'box',box); %#ok<AGROW>
  end
end
% =========================================================================
function L = modeFilter(L)
%modeFilter. Majority of the 3x3 neighborhood of the labeled pixels of the
%  label slices L (n x n x slices, background 0 unchanged), i.e. without
%  isolated pixels of the nearest-neighbor sampling of the label maps
%  (smoother borders between the regions).
  for ki = 1:size(L,3)
    Ls = L(:,:,ki); u = unique(Ls(Ls > 0)); if numel(u) < 2, continue; end
    cnt = zeros([size(Ls) numel(u)],'single');
    for k = 1:numel(u), cnt(:,:,k) = conv2(single(Ls == u(k)),ones(3,'single'),'same'); end
    [~,i] = max(cnt,[],3); m = Ls > 0; Ls(m) = u(i(m)); L(:,:,ki) = Ls;
  end
end
% =========================================================================
function drawSliceLabels(ax,lab,x0,y0,fs)
%drawSliceLabels. Text labels lab of a slice (see sliceLabels) in the
%  axes ax of a page image (tile with the upper left corner x0,y0), with a
%  black box for labels on colored images (e.g. the DEC map).
  for k = 1:numel(lab)
    bg = 'none'; if lab(k).box, bg = 'k'; end
    text(ax,x0 + lab(k).x,y0 + lab(k).y,lab(k).str,'Color',lab(k).col,'FontSize',fs,'Interpreter','none', ...
      'HorizontalAlignment','center','VerticalAlignment','middle','BackgroundColor',bg,'Margin',0.1);
  end
end
% =========================================================================
function g = windowSlices(Y)
%windowSlices. Slices Y scaled to 0-1 by the 1st and 99th percentile.
  v = Y(Y ~= 0); clim = [cat_stat_prctile(v,1) cat_stat_prctile(v,99)];
  if ~(numel(clim) == 2 && all(isfinite(clim)) && diff(clim) > 0), clim = [0 max(1,max(Y(:)))]; end
  g = min(1,max(0,(Y - clim(1)) / diff(clim)));
end
% =========================================================================
function G = networkGeometry(K,Pconn,ropts,n)
%networkGeometry. Schematic network of the connectivity matrix Pconn (Fisher
%  z of the 100 cortical parcels of the Schaefer2018 atlas, see
%  cat_io_dcm2bids_pp_rsfmri) for the slices K of n x n pixel at schematic
%  positions (see networkNodes): axial slices with the 14 nodes of the 7
%  networks of both hemispheres, sagittal slices with the parts of the
%  networks (both hemispheres averaged) and a ring for the connectivity
%  between the hemispheres (homotopic), and coronal slices with the matrix
%  of the mean connectivity within and between the networks (both
%  hemispheres averaged). The node diameter (8
%  to 16 mm) and opacity (0.5 to 1) are given by the internal connectivity
%  (mean z of the parcels within a hemisphere, 0.2 to 0.8), the edge width
%  (0 to 8 mm) and opacity (0 to 1) by the mean z between the nodes (0.1
%  to 0.7, within the hemispheres for the parts). G.v{slice} describes
%  each slice (type 'nodes' with xy, d, a, ring, col, edges, ew, ea, or
%  'matrix' with M). Empty without matrix.
  G = []; N = networkNodes; R = readConn(Pconn);
  if isempty(R) || size(R,1) ~= numel(N.node), return; end
  d0 = 8 / ropts.res; Fz = isfinite(R); Rz = R; Rz(~Fz) = 0;
  bm = @(A,B) (A' * Rz * B) ./ max(1,A' * double(Fz) * B);            % mean z between the parcels of groups (columns)
  % axial: nodes of the networks of each hemisphere
  A  = double(N.node(:) == (1:14)); Z = bm(A,A);
  ax = nodeStruct(N.pos,diag(Z),Z,N.col,d0,true(14,1),zeros(14,1));
  % sagittal: parts of the networks (left and right hemisphere averaged)
  np = max(N.part); L = double(N.part(:) == (1:np) & ~N.right(:)); Rh = double(N.part(:) == (1:np) & N.right(:));
  Zs = (bm(L,L) + bm(Rh,Rh)) / 2;                                        % within the hemispheres
  sa = nodeStruct(N.ppos,diag(Zs),Zs,N.col(N.pnet,:),d0,true(np,1),min(1,max(0,(diag(bm(L,Rh)) - 0.1) / 0.6)));
  % matrix: mean z within (diagonal) and between the networks (hemispheres averaged)
  Ln = double(N.net(:) == (1:7) & ~N.right(:)); Rn = double(N.net(:) == (1:7) & N.right(:));
  M  = (bm(Ln,Ln) + bm(Rn,Rn)) / 2;
  G  = struct('n',n,'col',N.col(1:7,:),'v',{cell(1,size(K,1))});
  c0 = [0; -18; 18];                                                     % center of the slices (see renderSlice)
  for ki = 1:size(K,1)
    an = K(ki,1); ap = setdiff(1:3,an); c = c0; c(an) = K(ki,2);
    if an == 2, G.v{ki} = struct('type','matrix','M',M); continue; end
    if an == 1, V = sa; else, V = ax; end
    sx = 1 - 2*(an == 1);                                                % (sagittal with anterior on the left, see sliceMatrix)
    V.xy = [sx * (V.xy(:,1) - c(ap(1))) / ropts.res + (n+1)/2, n + 1 - ((V.xy(:,2) - c(ap(2))) / ropts.res + (n+1)/2)];
    G.v{ki} = V;
  end
end
% =========================================================================
function V = nodeStruct(P,zin,Z,col,d0,show,ring)
%nodeStruct. Nodes at the positions P (mm) with the internal connectivity
%  zin, the mean z between the nodes Z, the colors col, the minimum
%  diameter d0 (pixel), and the ring weight (0 to 1, e.g. of the
%  homotopic connectivity), see networkGeometry.
  w = min(1,max(0,(zin(:) - 0.2) / 0.6)); m = size(P,1);
  [ea,eb] = find(triu(true(m),1)); we = min(1,max(0,(Z(sub2ind([m m],ea,eb)) - 0.1) / 0.6));
  [we,o] = sort(we); k = we > 0.02; o = o(k); we = we(k);
  V = struct('type','nodes','xy',P,'d',d0 * (1 + w),'a',0.5 + 0.5 * w,'ring',ring(:),'col',col,'show',show, ...
    'edges',[ea(o) eb(o)],'ew',d0 * we,'ea',we);
end
% =========================================================================
function drawNetworkVector(ax,G,ki,x0,y0)
%drawNetworkVector. Network G (see networkGeometry) of the slice ki as
%  vector graphics in the axes ax of a page image (data units in pixel of
%  the page, tile with the upper left corner x0,y0): edges as bands with
%  the colors of their nodes (interpolated), nodes as disks with a ring
%  (homotopic connectivity), or the matrix of the networks.
  if isempty(G) || isempty(G.v{ki}), return; end
  V = G.v{ki};
  if strcmp(V.type,'matrix'), drawNetworkMatrix(ax,V.M,G.col,G.n,x0,y0); return; end
  xy = V.xy + [x0 y0]; s = V.show;
  for e = 1:size(V.edges,1)
    i = V.edges(e,1); j = V.edges(e,2);
    if ~(s(i) && s(j)), continue; end
    v = xy(j,:) - xy(i,:); L = norm(v); if L < eps, continue; end
    q = [-v(2) v(1)] / L * V.ew(e) / 2;               % half width perpendicular to the edge
    patch('Parent',ax,'XData',[xy(i,1)+q(1) xy(j,1)+q(1) xy(j,1)-q(1) xy(i,1)-q(1)], ...
      'YData',[xy(i,2)+q(2) xy(j,2)+q(2) xy(j,2)-q(2) xy(i,2)-q(2)],'FaceVertexCData',V.col([i j j i],:), ...
      'FaceColor','interp','EdgeColor','none','FaceAlpha',V.ea(e));
  end
  t = linspace(0,2*pi,41);
  for k = find(s(:)')
    r = V.d(k)/2;
    if V.ring(k) > 0.02 % (ring: annulus outside the node)
      rw = r + 0.4 * min(V.d) * V.ring(k);             % (up to 40% of the smallest node diameter)
      patch('Parent',ax,'XData',xy(k,1) + [rw*cos(t) r*cos(fliplr(t))],'YData',xy(k,2) + [rw*sin(t) r*sin(fliplr(t))], ...
        'FaceColor',0.5 * V.col(k,:) + 0.5,'FaceAlpha',0.3 + 0.7 * V.ring(k),'EdgeColor','none');
    end
    patch('Parent',ax,'XData',xy(k,1) + r*cos(t),'YData',xy(k,2) + r*sin(t),'FaceColor',V.col(k,:), ...
      'FaceAlpha',V.a(k),'EdgeColor','none');
  end
end
% =========================================================================
function drawNetworkMatrix(ax,M,col,n,x0,y0)
%drawNetworkMatrix. Matrix M of the mean Fisher z within (diagonal) and
%  between the 7 networks (colors col) in the tile (n pixel, upper left
%  corner x0,y0) with the names of the networks and the values in the
%  cells (black for z <= 0, red to yellow for z of 0 to 0.8, blue for
%  negative z). The font size is given by the cell size on the page (about
%  6 pt for the scan rows).
  nets = {'Vis','SMN','DAN','VAN','Lim','FPN','DMN'}; cs = 0.12 * n; gx = x0 + 0.14 * n; gy = y0 + 0.09 * n;
  u = get(ax,'Units'); set(ax,'Units','centimeters'); p = get(ax,'Position'); set(ax,'Units',u);
  fs = 0.40 * cs * min(p(3) / diff(get(ax,'XLim')),p(4) / diff(get(ax,'YLim'))) * 72/2.54; % (cell in cm of the page)
  for i = 1:7
    for j = 1:7
      z = M(i,j); t = min(1,max(0,z / 0.8)); tn = min(1,max(0,-z / 0.2));
      c = [min(1,2*t) max(0,2*t - 1) * 0.9 0]; if z < 0, c = [0.1 0.3 1] * tn; end
      if ~isfinite(z), c = [0.2 0.2 0.2]; end
      patch('Parent',ax,'XData',gx + (j-1)*cs + [0 cs cs 0],'YData',gy + (i-1)*cs + [0 0 cs cs],'FaceColor',c, ...
        'EdgeColor',[0.3 0.3 0.3],'LineWidth',0.3);
      if isfinite(z)
        tc = [1 1 1]; if t > 0.55, tc = [0 0 0]; end
        text(ax,gx + (j-0.5)*cs,gy + (i-0.5)*cs,regexprep(sprintf('%0.2f',round(z,2) + 0),'^(-?)0\.','$1.'),'Color',tc,'FontSize',fs, ... % (+0: no -0.00)
          'HorizontalAlignment','center','VerticalAlignment','middle');
      end
    end
    lc = 0.65 * col(i,:) + 0.35;
    text(ax,gx - 0.02*n,gy + (i-0.5)*cs,nets{i},'Color',lc,'FontSize',fs,'HorizontalAlignment','right','VerticalAlignment','middle');
    text(ax,gx + (i-0.5)*cs,gy - 0.02*n,nets{i},'Color',lc,'FontSize',fs,'HorizontalAlignment','center','VerticalAlignment','bottom');
  end
end
% =========================================================================
function s = networkSegregation(R,net)
%networkSegregation. System segregation of each of the 7 networks of the
%  connectivity matrix R (Fisher z of the parcels with the network net),
%  i.e. (within - between) / within with the mean z of the edges within
%  the network and of the edges between the network and all other networks
%  (Chan et al. 2014, as the segregation of the rs-fMRI of all networks).
  s = nan(1,7);
  for ni = 1:7
    in = net(:) == ni; W = R(in,in); W = W(triu(true(nnz(in)),1)); B = R(in,~in);
    w  = mean(W(isfinite(W))); bt = mean(B(isfinite(B))); s(ni) = (w - bt) / w;
  end
end
% =========================================================================
function N = networkNodes
%networkNodes. Schematic network of the rs-fMRI (persistent) of the 100
%  parcels of the Schaefer2018 atlas of CAT (see networks in
%  cat_io_dcm2bids_pp_rsfmri) with the network net (7 networks of Yeo et
%  al. 2011) and hemisphere (right) of each parcel:
%   - the 14 nodes of the networks of both hemispheres (node of each
%     parcel, nodes 1 to 7 left and 8 to 14 right, colors col) with their
%     axial positions pos (MNI x,y in mm)
%   - the parts of the networks in the sagittal projection (part of each
%     parcel, network pnet of each part, both hemispheres): 2 parts of the
%     visual, somatomotor, dorsal and ventral attention, and frontoparietal
%     network (e.g. anterior and posterior), one of the limbic, and 3 of the
%     default mode network (frontal, posterior, and temporal), by k-means
%     of the parcel centers (y,z, deterministic initialization), with their
%     sagittal positions ppos (MNI y,z in mm)
%  The positions are schematic (designed once): close to the main spot of
%  the network or part within the cortex (and within the brain of the axial
%  slice z=+10 and of the sagittal slice x=+30 of EPI images), so that the
%  edges of typical rs-fMRI data (pilot data of several sites) do not pass
%  other nodes, i.e. the frontal and the superior parietal regions are used
%  as well (axial nodes symmetric).
  persistent S
  if isempty(S)
    parc = 'Schaefer2018_100Parcels_17Networks_order';
    P = cat_io_dcm2bids_pp_rsfmri('atlasFile',parc); V = spm_vol(P); Y = round(spm_read_vols(V));
    [~,net] = cat_io_dcm2bids_pp_rsfmri('networks',parc); net = net(:); np = numel(net);
    C = regexp(fileread(spm_file(P,'ext','.csv')),'\r?\n','split'); C = C(~cellfun('isempty',strtrim(C)));
    D = cellfun(@(l) strsplit(l,';'),C(2:end),'UniformOutput',false); D = vertcat(D{:});
    [~,so] = sort(str2double(D(:,1))); D = D(so,:);
    right = contains(D(:,3),'_RH_'); node = net + 7 * right; node(net == 0) = 0;
    X = nan(np,3);
    for p = 1:np
      [i,j,k] = ind2sub(size(Y),find(Y == p));
      if ~isempty(i), x = V.mat * [mean(i); mean(j); mean(k); 1]; X(p,:) = x(1:3)'; end
    end
    % parts of the networks in the sagittal projection
    kn = [2 2 2 2 1 2 3]; part = zeros(np,1); pnet = zeros(0,1);
    for ni = 1:7
      p = find(net == ni & isfinite(X(:,1))); id = kmeansDet(X(p,2:3),kn(ni));
      for c = 1:kn(ni), pnet(end+1,1) = ni; part(p(id == c)) = numel(pnet); end %#ok<AGROW>
    end
    % schematic positions (MNI, mm): axial nodes of the left hemisphere (x,y,
    % right mirrored) and sagittal parts (y,z) in the order of the parts, i.e.
    % superior and inferior visual, superior and lateral somatomotor, posterior
    % and anterior dorsal attention, anterior and posterior ventral attention,
    % limbic, anterior and posterior frontoparietal, and posterior, anterior,
    % and temporal default mode network
    pos  = [-26 -94; -62 -23; -48 -75; -55 12; -12 24; -38 51; -16 66];   % Vis SMN DAN VAN Lim FPN DMN
    ppos = [-86 11; -54 -21; -10 68; 1 -4; -82 36; -40 65; 22 21; 11 54; 12 -37; 51 32; -67 56; -55 19; 47 -2; -15 -36];
    col  = [120 18 134; 70 130 180; 0 118 14; 196 58 250; 220 248 164; 230 148 34; 205 62 78] / 255;
    S = struct('net',net,'right',right,'node',node,'col',[col; col],'pos',[pos; -pos(:,1) pos(:,2)], ...
      'part',part,'pnet',pnet,'ppos',ppos);
  end
  N = S;
end
% =========================================================================
function id = kmeansDet(Z,k)
%kmeansDet. k-means clusters id of the points Z (rows) with a deterministic
%  initialization (the point farthest from the mean, then the points
%  farthest from the chosen centers).
  id = ones(size(Z,1),1); if k < 2, return; end
  dist = @(A,B) sqrt(max(0,sum(A.^2,2) + sum(B.^2,2)' - 2 * A * B'));
  [~,m] = max(dist(Z,mean(Z,1))); C = Z(m,:);
  for c = 2:k, [~,m] = max(min(dist(Z,C),[],2)); C(c,:) = Z(m,:); end
  for it = 1:100
    [~,id] = min(dist(Z,C),[],2); C0 = C;
    for c = 1:k, if any(id == c), C(c,:) = mean(Z(id == c,:),1); end, end
    if isequal(C,C0), break; end
  end
end
% =========================================================================
function v = fieldValue(S,fn,default)
%fieldValue. Field fn of the structure S (default if not available or empty).
  if isstruct(S) && isfield(S,fn) && ~isempty(S.(fn)), v = S.(fn); else, v = default; end
end
% =========================================================================
function R = readConn(P)
%readConn. Connectivity matrix of the table P (parcel names in the first
%  row and column, see cat_io_dcm2bids_pp_rsfmri).
  R = [];
  try
    C = cat_io_csv(sourceFile(P),'','',struct('delimiter','\t','convert2double',1)); C = C(2:end,2:end);
    R = nan(size(C));
    for i = 1:numel(C), if isnumeric(C{i}) && ~isempty(C{i}), R(i) = double(C{i}(1)); end, end
  end
end
% =========================================================================
function clim = renderWindow(F)
%renderWindow. Fixed intensity window of the DTI maps (comparable scans):
%  FA 0-1, DEC 0-0.8 (FA weighted directions), MD/AD/RD 0-0.003 mm2/s,
%  otherwise empty (percentiles of the scan).
  switch F.prefix
    case 'FA',              clim = [0 1];
    case 'DEC',             clim = [0 0.8];
    case {'MD','AD','RD'},  clim = [0 0.003];
    otherwise,              clim = [];
  end
end
% =========================================================================
function renderLegend(ax,x,y,fs,ovc)
%renderLegend. Legend of the overlay lines (right aligned at x,y).
  str = sprintf(['original (scanner) planes:  \\color[rgb]{%g %g %g}x=0  ' ...
    '\\color[rgb]{%g %g %g}y=0  \\color[rgb]{%g %g %g}z=0'], ovc');
  text(ax,x,y,str,'Color','w','FontSize',fs,'Interpreter','tex', ...
    'HorizontalAlignment','right','VerticalAlignment','middle');
end
% =========================================================================
function L = overlayLines(T,K,ropts,n)
%overlayLines. Lines where the slices K (n x n pixel, see renderSlice)
%  cross the coordinate planes x=0, y=0, and z=0 of the original (scanner)
%  space with the transformation T from world to MNI space, as rows
%  [plane x1 y1 x2 y2] in the pixel coordinates of the displayed tile
%  (column and row) for each slice (cell, planes that are nearly parallel
%  to the slice are ignored), e.g. for vector graphics on the pages.
  L = cell(1,size(K,1)); if isempty(T), return; end
  for ki = 1:size(K,1)
    A  = T \ sliceMatrix(K(ki,1),K(ki,2),ropts,n); L{ki} = zeros(0,5);
    for k = 1:3 % plane a*i + b*j + d = 0 of the slice voxel (i,j), displayed at x = i, y = n + 1 - j (rot90)
      a = A(k,1); b = A(k,2); d = A(k,3) + A(k,4);
      if norm([a b]) < 0.3*ropts.res, continue; end
      e = [0.5 n+0.5]; P = zeros(0,2);
      if abs(b) > eps, for x = e, j = -(a*x + d)/b; y = n + 1 - j; if y >= e(1) && y <= e(2), P(end+1,:) = [x y]; end, end, end %#ok<AGROW>
      if abs(a) > eps, for y = e, j = n + 1 - y; x = -(b*j + d)/a; if x >= e(1) && x <= e(2), P(end+1,:) = [x y]; end, end, end %#ok<AGROW>
      if size(P,1) >= 2
        [~,i1] = min(P(:,1) + P(:,2)); [~,i2] = max(P(:,1) + P(:,2)); if i1 == i2, i2 = find((1:size(P,1))' ~= i1,1); end
        L{ki}(end+1,:) = [k P(i1,:) P(i2,:)];
      end
    end
  end
end
% =========================================================================
function drawOverlayLines(ax,L,ki,x0,y0,ovc)
%drawOverlayLines. Lines L (see overlayLines) of the slice ki as vector
%  graphics in the axes ax of a page image (tile with the upper left corner
%  x0,y0 in page pixels) in the colors ovc of the planes.
  if isempty(L) || isempty(L{ki}), return; end
  for li = 1:size(L{ki},1)
    l = L{ki}(li,:);
    plot(ax,x0 + l([2 4]),y0 + l([3 5]),'-','Color',ovc(l(1),:),'LineWidth',0.5);
  end
end
% =========================================================================
function Mw = sliceMatrix(an,pos,ropts,n)
%sliceMatrix. Slice voxel (i,j,1) of an n x n slice to MNI (mm) for the
%  slice normal an (1-x sagittal, 2-y coronal, 3-z axial) at the position
%  pos (mm), with the in-plane axes (the other two axes) centered at the
%  typical brain bounding box. The sagittal slices run from anterior to
%  posterior (i.e. anterior on the left of the displayed slice, see
%  renderSlice), the others from left to right and posterior to anterior.
  ap = setdiff(1:3,an); c = [0; -18; 18]; c(an) = pos;
  sx = 1 - 2*(an == 1);              % (sagittal: decreasing y)
  Mw = zeros(4); Mw(4,4) = 1;
  Mw(ap(1),1) = sx*ropts.res; Mw(ap(1),4) = c(ap(1)) - sx*(n+1)/2*ropts.res;
  Mw(ap(2),2) = ropts.res;    Mw(ap(2),4) = c(ap(2)) - (n+1)/2*ropts.res;
  Mw(an,3)    = 1;            Mw(an,4)    = c(an) - 1;
end
% =========================================================================
function [Ys,Yov] = renderSlice(C,V,T,an,pos,ropts)
%renderSlice. Slice of the (first) volume V sampled in MNI space.
%  C are the B-spline coefficients of V (spm_bsplinc) of degree ropts.interp
%  (>1), otherwise (empty C) spm_slice_vol samples V directly.
%  T is the transformation from world (scanner) to MNI space (identity for
%  spatially normalized images, i.e., world coordinates in MNI space). The slice
%  normal is the MNI axis an (1-x sagittal, 2-y coronal, 3-z axial) at the
%  position pos (mm), the in-plane axes are the other two axes centered
%  at the typical brain bounding box. Yov labels the lines where the slice
%  crosses the coordinate planes x=0 (1), y=0 (2), and z=0 (3) of the
%  original (scanner) space.
  n  = round(ropts.fov / ropts.res);

  % slice voxel (i,j,1) to MNI (mm) and then to image voxel coordinates
  Mw = sliceMatrix(an,pos,ropts,n);
  M  = (T * V.mat) \ Mw;
  [ii,jj] = ndgrid(1:n,1:n);
  if isempty(C)
    Ys = spm_slice_vol(V, M, [n n], [ropts.interp NaN]);
    Ys(isnan(Ys)) = 0;
  else
    x  = M(1,1)*ii + M(1,2)*jj + M(1,3) + M(1,4);
    y  = M(2,1)*ii + M(2,2)*jj + M(2,3) + M(2,4);
    z  = M(3,1)*ii + M(3,2)*jj + M(3,3) + M(3,4);
    Ys = spm_bsplins(C,x,y,z,[ropts.interp*[1 1 1] 0 0 0]);
    Ys( ~isfinite(Ys) | x<0.99 | y<0.99 | z<0.99 | x>V.dim(1)+0.01 | y>V.dim(2)+0.01 | z>V.dim(3)+0.01 ) = 0;
  end

  % original coordinate axes: pixels where the original world coordinate k
  % is (about) zero, i.e., lines of about one pixel but at least 1 mm width
  % (planes that are nearly parallel to the slice are ignored)
  A   = T \ Mw;                      % slice voxel to world (scanner) coordinates
  Yov = zeros(n,'uint8');
  for k = 1:3
    g = A(k,1:2);
    if norm(g) < 0.3*ropts.res, continue; end
    Yov( abs(A(k,1)*ii + A(k,2)*jj + A(k,3) + A(k,4)) <= max(abs(g))/2 * max(1,1/ropts.res) ) = k;
  end

  % first in-plane axis left to right and second upwards, i.e., axial with
  % anterior on top (neurological view, left is left), coronal/sagittal with
  % superior on top (sagittal with anterior on the left, see sliceMatrix)
  Ys  = rot90(Ys);
  Yov = rot90(Yov);
end

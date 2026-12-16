function varargout = cat_io_dcm2bids_db(action,varargin)
%cat_io_dcm2bids_db. Internal database of cat_io_dcm2bids (catDCM2BIDSdb).
%  Each imported scan is stored in a scan directory of the database
%    sub-<DeviceSerialNumber>-<PatientID>/ses-<StudyID>[-<ScanDate>]/snr-<SeriesNumber>-<ProtocolName>/
%  with the JSON sidecar "folder=protocol=time=series.json", the import 
%  information "catDCM2BIDSimport_folder=protocol=time=series.json" (DICOM
%  directory or source file of a BIDS dataset), and the image (only if it 
%  was converted). These functions define the database layout, the identity
%  of the scans, and the access to the import information, i.e., only this 
%  file has to be adapted for another kind of database.
%
%  varargout = cat_io_dcm2bids_db(action,varargin)
%
%  Actions (see the help of the local functions):
%    Pdbdir = cat_io_dcm2bids_db('getDBdir',V)
%    p = cat_io_dcm2bids_db('nameParts',name)
%    name = cat_io_dcm2bids_db('protocolName',V,fnameparts)
%    Pjson = cat_io_dcm2bids_db('getDBscanJSONs',Pdir)
%    V = cat_io_dcm2bids_db('assurePatientDCMfields',V)
%    id = cat_io_dcm2bids_db('getScanID',V,fnameparts)
%    key = cat_io_dcm2bids_db('scanKey',V)
%    [Pdcm, Psnr, Popt, Psrc, Psrcsnr] = cat_io_dcm2bids_db('getImportIndex',Pmdbdir)
%    S = cat_io_dcm2bids_db('readImportJSON',P)
%    cat_io_dcm2bids_db('writeImportJSON',P,S)
%    cat_io_dcm2bids_db('checkGzipi',Pdbdir,gzipi,run)
%    skip = cat_io_dcm2bids_db('ignoredDerived',V)
%
%  See also cat_io_dcm2bids.

  switch action
    case {'getDBdir','nameParts','protocolName','getDBscanJSONs','assurePatientDCMfields','getScanID', ...
          'scanKey','getImportIndex','readImportJSON','writeImportJSON', ...
          'checkGzipi','ignoredDerived'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_db:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function Pdbdir = getDBdir(V)
%getDBdir. Scan directory in the database (relative to the database), with 
%  the scan date in the session directory if available. Wildcards and path
%  separators of the fields are replaced by _ (e.g. *** of anonymized data).
  fn  = @(x) regexprep(char(string(x)),'[*?\[\]/\\:<>|"]','_'); 
  ses = sprintf('ses-%s', fn(V.StudyID)); 
  if ~isnat(datetime(V.ScanDate)), ses = sprintf('%s-%s', ses, datetime( V.ScanDate , 'Format','yyyyMMdd')); end
  Pdbdir = fullfile( ...
    sprintf('sub-%s-%s',   fn(V.DeviceSerialNumber), fn(V.PatientID)), ses, ...
    sprintf('snr-%04d-%s', V.SeriesNumber, fn(V.ProtocolName))); 
end
% =========================================================================
function p = nameParts(name)
%nameParts. Parts of the name of a database file (folder=protocol=time=
%  series of dcm2niix, without extension), also for a protocol name with 
%  the separator (e.g. EPI_PE=AP), i.e. the time and series are the last 
%  parts.
  p = strsplit(name,'=','CollapseDelimiters',false); % (empty parts, e.g. without protocol name)
  if numel(p) > 4, p = [p(1) {strjoin(p(2:end-2),'=')} p(end-1:end)]; end
end
% =========================================================================
function name = protocolName(V,fnameparts)
%protocolName. Protocol name of a scan: the DICOM protocol name of its
%  dcm2niix file name (fnameparts, see nameParts), or for scans without it
%  (e.g. data anonymized by Orthanc) the series description, otherwise the
%  sequence name (SequenceName or PulseSequenceName without '*') with the
%  prefix "seq-", e.g. seq-tfl3d1_256ns, whose datatype and suffix are
%  given by the sidecar (see setupDatatype and setupSuffix in
%  cat_io_dcm2bids_bids).
  name = fnameparts{2};
  if ~isempty(name), return; end
  txt = @(fn) isfield(V,fn) && ~isempty(V.(fn)) && ~strcmp(char(string(V.(fn))),'NA');
  if txt('SeriesDescription')
    name = char(V.SeriesDescription);
  else
    for fn = {'SequenceName','PulseSequenceName'}
      if txt(fn{1}), name = ['seq-' regexprep(char(V.(fn{1})),'[^a-zA-Z0-9_+-]','')]; return; end
    end
  end
  name = regexprep(name,'[=*?\[\]/\\:<>|"]','_'); % (separator of the name parts, paths)
end
% =========================================================================
function Pjson = getDBscanJSONs(Pdir)
%getDBscanJSONs. dcm2niix sidecars of a scan directory of the database. 
%  These are the JSON files with the dcm2niix name pattern 
%  "folder=protocol=time=series" without the files of the import and the
%  further processing (catDCM2BIDSimport_*, catDCM2BIDSqc_*, ...). 
  Pjson = cat_vol_findfiles(Pdir,'*=*=*=*.json',struct('depth',1)); 
  Pjson( strncmp(spm_file(Pjson,'basename'),'catDCM2BIDS',11) ) = []; 
end
% =========================================================================
function V = assurePatientDCMfields(V) 

  % correction of special characters
  Lold = {'ä','ü','ö'};    L2old = {'ß','Ã¤','Ã¼','Ã¶','ÃŸ','Ã„','Ã–','Ãœ'}; 
  Lnew = {'ae','ue','oe'}; L2new = {'ss','ae','ue','oe','ss','Ae','Oe','Ue'}; 
  FN   = {'PatientName','InstitutionName','InstitutionalDepartmentName','InstitutionAddress', ...
          'ProcedureStepDescription','ReferringPhysicianName','ImageComments'};
  FN   = intersect(FN,fieldnames(V)); 
  for fni = 1:numel(FN)
    V.(FN{fni}) = cat_io_strrep(V.(FN{fni}),L2old,L2new);
    V.(FN{fni}) = cat_io_strrep(V.(FN{fni}),Lold,Lnew);
    V.(FN{fni}) = cat_io_strrep(V.(FN{fni}),upper(Lold),upper(Lnew));
  end

  
  %% fields that are required later but may be missing (e.g. in case of 
  %  already anonymized DICOMs)
  % subject ID: use the name or the study UID if no PatientID is available
  % (or without letters and digits, e.g. *** of anonymized data), to avoid
  % that different subjects get the same ID
  alnum = @(fn) isfield(V,fn) && ~isempty(regexprep(char(string(V.(fn))),'[^a-zA-Z0-9]',''));
  if ~alnum('PatientID')
    if alnum('PatientName')
      V.PatientID = regexprep(char(V.PatientName),'[^a-zA-Z0-9]','');
    elseif alnum('StudyInstanceUID')
      uid = regexprep(char(V.StudyInstanceUID),'[^0-9]',''); 
      V.PatientID = ['UID' uid(max(1,end-9):end)];
    else
      V.PatientID = 'NA'; 
    end
  end
  if isnumeric(V.PatientID), V.PatientID = num2str(V.PatientID); end
  
  % numeric fields
  FN = {'SeriesNumber'}; 
  for fni = 1:numel(FN)
    if ~isfield(V,FN{fni}) || isempty(V.(FN{fni})), V.(FN{fni}) = 0; end
  end

  % need this for the session
  if ~isfield(V,'ScanDate') 
    try
      V.ScanDate = datetime(V.AcquisitionDateTime,'Format','uuuu-MM-dd');
    catch
      V.ScanDate = NaT('Format','uuuu-MM-dd'); % missing or unreadable date
    end
  end

  % (re)estimate age
  if isfield(V,'PatientBirthDate') && ~isempty(V.PatientBirthDate)
    try
      ScanDate     = datetime(V.ScanDate,'Format','uuuu-MM-dd');
      BirthDate    = datetime(V.PatientBirthDate,'Format','uuuu-MM-dd');
      BirthDate.Day = 15; % the same age for the anonymized DICOM export (see cat_io_dcm2bids_export)
      V.PatientAge = char(duration( ScanDate - BirthDate, 'Format','y'));
      V.PatientAge = str2double(V.PatientAge(1:end-4)); 
    catch
      V.PatientAge = NaN; 
    end
  elseif ~isfield(V,'PatientAge') 
    V.PatientAge = NaN;
  end

  % numeric fields
  FN = {'PatientAge', 'PatientWeight'}; %, 'PatientHeight'};
  for fni = 1:numel(FN)
    if ~isfield(V,FN{fni}) || isempty(V.(FN{fni})), V.(FN{fni}) = NaN; end
  end
  % ages <= 0 are unknown (e.g. the birth date of test scans set to the scan
  % date, or the undefined age 0 of many DICOMs)
  if isnumeric(V.PatientAge) && isscalar(V.PatientAge) && V.PatientAge <= 0, V.PatientAge = NaN; end

  % text fields (after the age estimation that uses the PatientBirthDate)
  FN = {'PatientSex','PatientName','PatientBirthDate','AcquisitionDateTime', ...
        'StudyID','DeviceSerialNumber','SeriesDescription'};
  for fni = 1:numel(FN)
    if ~isfield(V,FN{fni}) || isempty(V.(FN{fni})), V.(FN{fni}) = 'NA'; end
    if isnumeric(V.(FN{fni})), V.(FN{fni}) = num2str(V.(FN{fni})); end
  end
end
% =========================================================================
function id = getScanID(V,fnameparts)
%getScanID. Identity of a converted scan, i.e., the DICOM series and the 
%  dcm2niix image suffix of the series number (last part of the filename 
%  "folder=protocol=time=series", e.g. 7, 7a, or 17_e2). The folder name is
%  ignored as the same series can be converted from different directories. 
%  A SeriesInstanceUID that is not a DICOM UID (e.g. replaced by the 
%  acquisition time by older anonymization tools, i.e. not unique) is 
%  combined with the StudyInstanceUID. 
  if isfield(V,'SeriesInstanceUID') && ~isempty(V.SeriesInstanceUID)
    uid = char(string(V.SeriesInstanceUID)); 
    if isempty(regexp(uid,'^\d+(\.\d+)+$','once')) && isfield(V,'StudyInstanceUID') && ~isempty(V.StudyInstanceUID)
      uid = sprintf('%s|%s', uid, char(string(V.StudyInstanceUID))); 
    end
    id = sprintf('%s|%s', uid, fnameparts{end}); 
  else
    % without series UID (e.g. BIDS input): site/dataset, subject, and name
    id = sprintf('%s|%s|%s', V.DeviceSerialNumber, V.PatientID, strjoin(fnameparts(2:end),'=')); 
  end
end
% =========================================================================
function key = scanKey(V)
%scanKey. Subject/session/series identifier to count images of one series.
  if ~isfield(V,'SeriesNumber') || isempty(V.SeriesNumber), key = ''; return; end
  key = sprintf('%d',V.SeriesNumber);
  FN  = {'DeviceSerialNumber','PatientID','StudyID','StudyInstanceUID'}; % site/dataset and session also for BIDS input
  for fni = 1:numel(FN)
    if isfield(V,FN{fni}), key = [key '|' char(string(V.(FN{fni})))]; end %#ok<AGROW>
  end
end
% =========================================================================
function [Pdcm, Psnr, Popt, Psrc, Psrcsnr] = getImportIndex(Pmdbdir)
%getImportIndex. DICOM directories (Pdcm), their scan directories (Psnr), 
%  and dcm2niix options (Popt) of the DICOM imports, and source files (Psrc)
%  and scan directories (Psrcsnr) of BIDS imports of the import information 
%  (catDCM2BIDSimport_*.json) in the database. 
  Pimp = cat_vol_findfiles(Pmdbdir,'catDCM2BIDSimport_*.json',struct('depth',4)); 
  Pdcm = {}; Psnr = {}; Popt = {}; Psrc = {}; Psrcsnr = {}; 
  for ii = 1:numel(Pimp)
    try
      I = readImportJSON(Pimp{ii}); 
      if isfield(I,'DICOMdirectory')
        Pdcm{end+1,1} = I.DICOMdirectory; Popt{end+1,1} = I.dcm2niixOptions; %#ok<AGROW>
        Psnr{end+1,1} = fileparts(Pimp{ii}); %#ok<AGROW>
      elseif isfield(I,'SourceFile')
        Psrc{end+1,1} = I.SourceFile; Psrcsnr{end+1,1} = fileparts(Pimp{ii}); %#ok<AGROW>
      end
    end
  end
end
% =========================================================================
function S = readImportJSON(P)
%readImportJSON. Read the import information (UTF-8, e.g. for paths with
%  special characters). 
  fid = fopen(P,'r','n','UTF-8'); txt = fread(fid,'*char')'; fclose(fid); 
  S   = jsondecode(txt); 
end
% =========================================================================
function writeImportJSON(P,S)
%writeImportJSON. Write the import information (UTF-8). 
  cat_io_dcm2bids_helper('writeJSON',P,S); 
end
% =========================================================================
function checkGzipi(Pdbdir, gzipi, run)
%checkGzipi. Assure the internal gzip status of the NIfTIs of the database 
%  defined by gzipi (e.g. after interruptions of previous imports).
  pverb = 1; 
  if exist(Pdbdir,'dir') && run
    if gzipi
      Punpacked = cat_vol_findfiles(Pdbdir,'*.nii'); 
      for fi = 1:numel(Punpacked)
        if ~exist([Punpacked{fi} '.gz'],'file')
          if pverb, fprintf('Updating database storing gzipped NIFTIs... '); pverb = 0; end
          gzip(Punpacked{fi});
        end
        delete(Punpacked{fi}); 
      end
    else
      Ppacked = cat_vol_findfiles(Pdbdir,'*.nii.gz'); 
      for fi = 1:numel(Ppacked)
        if ~exist([Ppacked{fi}(1:end-3)],'file')
          if pverb, fprintf('Updating database storing NIFTIs... '); pverb = 0; end
          gunzip(Ppacked{fi});
        end
        delete(Ppacked{fi}); 
      end
    end
  end
  if pverb == 0, fprintf(' done.\n'); end % if something was printed before 
end
% =========================================================================
function skip = ignoredDerived(V)
%ignoredDerived. Derived images that are not imported (opts.ignoreScouts):
%  images with DERIVED in the ImageType (or ImageTypeText) of the sidecar
%  V, e.g. maps of the scanner (ADC, TRACEW, FA) or reformats (MPR, 
%  RESAMPLED), but not the uniform image and the T1 map of MP2RAGE 
%  (UNIFORM/UNI or T1 MAP, also as T1_MAP or split by dcm2niix as T1 and
%  MAP, without RESAMPLED, i.e. UNIT1 and T1map of BIDS).
  it = {};
  for fn = {'ImageType','ImageTypeText'}
    if isfield(V,fn{1}) && ~isempty(V.(fn{1}))
      it = [it, strsplit(upper(strjoin(cellstr(V.(fn{1})),'\\')),'\\')]; %#ok<AGROW>
    end
  end
  s    = [' ' strjoin(it,' ') ' ']; % (e.g. ImageType T1, MAP and ImageTypeText T1 MAP of dcm2niix)
  skip = any(strcmp(it,'DERIVED')) && ~(contains(s,{' UNIFORM ',' UNI ',' T1_MAP ',' T1 MAP '}) && ...
    ~any(ismember(it,{'RESAMPLED','REFORMATTED','MPR','PROJECTION IMAGE','MIP'})));
end

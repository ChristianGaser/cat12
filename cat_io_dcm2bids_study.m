function varargout = cat_io_dcm2bids_study(action,varargin)
%cat_io_dcm2bids_study. Study setup of cat_io_dcm2bids by the files of the
%  study directory (job.dataset.studydir, e.g. DCM2BIDS/studies/DZPG):
%
%    <study>/                     project (e.g. DZPG) or single study
%      study.json                 BIDS fields of the dataset_description.json
%      readme.txt (or .md)        head of the README.md ("<Name>" is replaced)
%      phenotype*.csv|tsv         phenotypic tables (with optional sidecar
%                                 phenotype*.json, see cat_io_dcm2bids_phenotypic)
%      phenotype_dictionary.json  optional, replaces the CAT dictionary
%                                 (DCM2BIDS/studies/phenotype_dictionary.json)
%      sites.json                 optional site dictionary of the scanners
%      colormap.json, logo.png    optional design of the reports
%      <lang>.json                optional texts of the participant report
%      <name>/                    sub-study <name> (e.g. JE7, the studyName
%        study.json               of the phenotypic tables) with its own
%        readme.txt               description and tables (only these files)
%        phenotype*.csv|tsv
%
%  Versions: each file can have the date of its version at the end of its
%  name, <name>_yyyymmdd.<ext> (e.g. study_20261216.json), where only the
%  latest version of each name is used (a file without date is the oldest
%  version). Directories that start with "_" or "." are ignored (e.g.
%  _old), as well as directories without study files (e.g. flyer).
%
%  The sessions of a sub-study are given by the column studyName of the
%  phenotypic tables (several sub-studies separated by ";"). The rows of
%  the tables of a sub-study directory get its name as studyName (if
%  empty), i.e. the sessions of the sub-study can be given by its tables.
%  Sub-study values replace the values of the project, the list fields of
%  the sub-studies of the BIDS dataset (Funding, EthicsApprovals,
%  ReferencesAndLinks) are added to the dataset_description.json, and
%  their READMEs to the README.md.
%
%  varargout = cat_io_dcm2bids_study(action,varargin)
%
%  Actions (see the help of the local functions):
%    S    = cat_io_dcm2bids_study('resolve',Pstudydir)
%    S    = cat_io_dcm2bids_study('ofJob',job)
%    D    = cat_io_dcm2bids_study('description',S[,names])
%    D    = cat_io_dcm2bids_study('substudy',S,name)
%    txt  = cat_io_dcm2bids_study('readme',S,Name[,names])
%    names = cat_io_dcm2bids_study('bidsStudies',Pbids)
%    cat_io_dcm2bids_study('record',S,Pmdbdir)
%
%  See also cat_io_dcm2bids, cat_io_dcm2bids_bids, cat_io_dcm2bids_phenotypic.
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

  switch action
    case {'resolve','ofJob','description','substudy','readme','bidsStudies','record'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_study:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function S = resolve(Pdir)
%resolve. Study files of the study directory Pdir (latest versions, see
%  the help of this file): the directory and its name, the study JSON,
%  README, site dictionary, colormap, logo, phenotype dictionary (the CAT
%  dictionary without own), the phenotypic tables (file, table name, and
%  sub-study, see studyTables), and the sub-studies (name, directory,
%  study JSON, README). Empty fields without study directory.
  Pcat = fullfile(fileparts(mfilename('fullpath')),'DCM2BIDS','studies');
  S = struct('dir','','name','','study','','readme','','sites','','colormap','','logo','', ...
    'dict',fullfile(Pcat,'phenotype_dictionary.json'),'tables',struct('file',{},'name',{},'study',{}), ...
    'substudies',struct('name',{},'dir',{},'study',{},'readme',{}));
  if iscell(Pdir), Pdir = char(Pdir{~cellfun('isempty',Pdir)}); end
  Pdir = regexprep(strtrim(char(Pdir)),'[\\/]+$','');
  if isempty(Pdir), return; end
  if ~exist(Pdir,'dir')
    error('cat_io_dcm2bids:studydir','Study directory "%s" not found.',Pdir);
  end
  Pdir = cat_io_dcm2bids_helper('absPath',Pdir);
  S.dir = Pdir; [~,S.name] = fileparts(Pdir);
  F = studyFiles(Pdir);
  S.study    = latest(F,'study',{'json'});
  S.readme   = latest(F,'readme',{'txt','md'});
  S.sites    = latest(F,'sites',{'json'});
  S.colormap = latest(F,'colormap',{'json'});
  S.logo     = latest(F,'logo',{'png'});
  d = latest(F,'phenotype_dictionary',{'json'}); if ~isempty(d), S.dict = d; end
  S.tables   = studyTables(F,'');

  % sub-studies (directories with study files)
  D = dir(Pdir); D = D([D.isdir] & ~startsWith({D.name},{'.','_'}));
  for di = 1:numel(D)
    Fs = studyFiles(fullfile(Pdir,D(di).name));
    sub = struct('name',D(di).name,'dir',fullfile(Pdir,D(di).name), ...
      'study',latest(Fs,'study',{'json'}),'readme',latest(Fs,'readme',{'txt','md'}));
    T = studyTables(Fs,D(di).name);
    if isempty(sub.study) && isempty(sub.readme) && isempty(T), continue; end
    ign = {Fs(ismember({Fs.base},{'sites','colormap','logo','phenotype_dictionary'})).file};
    if ~isempty(ign)
      cat_io_cprintf('warn','  Sub-study %s: %s ignored (only used in the study directory).\n',D(di).name,strjoin(ign,', '));
    end
    S.substudies(end+1) = sub;
    S.tables = [S.tables T];
  end
end
% =========================================================================
function S = ofJob(job)
%ofJob. Study setup of the job: the resolved study (job.study, see
%  cat_io_dcm2bids) or the files of the study directory job.dataset.studydir.
  if isfield(job,'study') && isstruct(job.study) && isfield(job.study,'substudies'), S = job.study; return; end
  P = ''; if isfield(job,'dataset') && isfield(job.dataset,'studydir'), P = job.dataset.studydir; end
  S = resolve(P);
end
% =========================================================================
function F = studyFiles(Pdir)
%studyFiles. Files of the directory Pdir with their name without version
%  (base, lower case), version (yyyymmdd as number, 0 without), and
%  extension (lower case).
  F = struct('file',{},'path',{},'base',{},'version',{},'ext',{});
  D = dir(Pdir); D = D(~[D.isdir] & ~startsWith({D.name},'.'));
  for di = 1:numel(D)
    t = regexp(D(di).name,'^(.+)\.([A-Za-z0-9]+)$','tokens','once');
    if isempty(t), continue; end
    base = t{1}; v = 0; d = regexp(base,'^(.+)_(\d{8})$','tokens','once');
    if ~isempty(d), base = d{1}; v = str2double(d{2}); end
    F(end+1) = struct('file',D(di).name,'path',fullfile(Pdir,D(di).name),'base',lower(base), ...
      'version',v,'ext',lower(t{2})); %#ok<AGROW>
  end
end
% =========================================================================
function P = latest(F,base,exts)
%latest. Latest version of the file base with one of the extensions exts
%  (in their order for the same version), '' if not available.
  P = ''; F = F(strcmp({F.base},base) & ismember({F.ext},exts));
  if isempty(F), return; end
  [~,ei] = ismember({F.ext},exts);
  [~,o] = sortrows([-[F.version]' ei(:)]); P = F(o(1)).path;
end
% =========================================================================
function T = studyTables(F,study)
%studyTables. Phenotypic tables (phenotype*.csv|tsv, latest version of
%  each name) of the files F of the study or sub-study directory with the
%  table name (name without version, with the sub-study name as prefix,
%  e.g. JE7_phenotype) and the sub-study ('' for the study directory).
  T = struct('file',{},'name',{},'study',{});
  F = F(startsWith({F.base},'phenotype') & ~strcmp({F.base},'phenotype_dictionary') & ismember({F.ext},{'csv','tsv'}));
  for b = reshape(unique({F.base}),1,[])
    P = latest(F,b{1},{'tsv','csv'});
    n = b{1}; if ~isempty(study), n = [study '_' n]; end
    T(end+1) = struct('file',P,'name',matlab.lang.makeValidName(n),'study',study); %#ok<AGROW>
  end
end
% =========================================================================
function J = readJSON(P)
%readJSON. Fields of the JSON file P without the fields with a leading
%  underscore (comments), empty structure without valid file.
  J = struct(); if isempty(P), return; end
  try
    J = jsondecode(cat_io_dcm2bids_helper('readText',P));
  catch e
    cat_io_cprintf('warn','  Study JSON "%s" is no valid JSON file (%s) - ignored.\n',P,e.message);
  end
  if ~isstruct(J) || ~isscalar(J), J = struct(); end
  fn = fieldnames(J); J = rmfield(J,fn(strncmp(fn,'x_',2))); % "_..." fields (named "x_..." by jsondecode)
end
% =========================================================================
function e = isEmptyValue(v)
%isEmptyValue. Empty text, list, or value (fields that replace nothing).
  if ischar(v) || isstring(v), e = isempty(strtrim(char(v)));
  elseif iscell(v), e = all(cellfun(@isEmptyValue,v));
  else, e = isempty(v);
  end
end
% =========================================================================
function D = description(S,names)
%description. BIDS fields of the study JSON of the study S extended by the
%  list fields (Funding, EthicsApprovals, ReferencesAndLinks) of its
%  sub-studies names (default none), i.e. the sub-studies of the BIDS
%  dataset (see bidsStudies).
  if ~exist('names','var'), names = {}; end
  D = readJSON(S.study);
  for n = reshape(cellstr(names),1,[])
    si = find(strcmpi({S.substudies.name},n{1}),1); if isempty(si), continue; end
    J = readJSON(S.substudies(si).study);
    for f = {'Funding','EthicsApprovals','ReferencesAndLinks'}
      if ~isfield(J,f{1}) || isEmptyValue(J.(f{1})), continue; end
      v = cellstr(J.(f{1})); v = v(:)';
      if isfield(D,f{1}) && ~isEmptyValue(D.(f{1})), u = cellstr(D.(f{1})); v = [u(:)' v]; end %#ok<AGROW>
      [~,ui] = unique(v,'stable'); D.(f{1}) = v(sort(ui));
    end
  end
end
% =========================================================================
function D = substudy(S,name)
%substudy. BIDS fields of the sub-study name of the study S (e.g. 'JE7',
%  or several 'JE1;JE7', where the first sub-study with directory is used):
%  the fields of the project replaced by the non-empty fields of the
%  sub-study, with the fields Project (Name of the project), Study (Name of
%  the sub-study, its directory name without Name, '' without sub-study),
%  and studyName (directory name).
  P = readJSON(S.study); D = P;
  D.Project = ''; if isfield(P,'Name'), D.Project = char(P.Name); end
  D.Study = ''; D.studyName = '';
  n = strtrim(strsplit(char(name),';'));
  si = []; for ni = 1:numel(n), si = find(strcmpi({S.substudies.name},n{ni}),1); if ~isempty(si), break; end, end
  if isempty(si), return; end
  J = readJSON(S.substudies(si).study);
  for f = fieldnames(J)'
    if ~isEmptyValue(J.(f{1})), D.(f{1}) = J.(f{1}); end
  end
  D.studyName = S.substudies(si).name;
  D.Study = D.studyName; if isfield(J,'Name') && ~isEmptyValue(J.Name), D.Study = char(J.Name); end
end
% =========================================================================
function txt = readme(S,Name,names)
%readme. Text of the README.md of the BIDS dataset with the Name: the
%  README of the study S (or a standard text without), where "<Name>" is
%  replaced, and a section "Studies" with the READMEs of the sub-studies
%  names (default none, see bidsStudies) with the Name of the sub-study.
  if ~exist('names','var'), names = {}; end
  if ~isempty(S.readme)
    txt = strrep(cat_io_dcm2bids_helper('readText',S.readme),'<Name>',Name);
  else
    txt = sprintf(['# %s\n\nBIDS dataset created by catDCM2BIDS (CAT), including the evaluation ' ...
      'of the MRI protocols, anonymization, and quality control.\n'], Name);
  end
  sec = {};
  for n = reshape(cellstr(names),1,[])
    si = find(strcmpi({S.substudies.name},n{1}),1); if isempty(si), continue; end
    D = substudy(S,S.substudies(si).name);
    if isempty(S.substudies(si).readme)
      t = '';
    else
      t = strtrim(cat_io_dcm2bids_helper('readText',S.substudies(si).readme));
      t = strrep(t,'<Name>',D.Study);
      t = regexprep(t,'^#\s+[^\n]*\n*','');           % (own title)
      t = regexprep(t,'(^|\n)(#+)(\s)','$1$2##$3');    % (headings below the section)
    end
    sec{end+1} = sprintf('### %s (studyName %s)\n\n%s',D.Study,S.substudies(si).name,t); %#ok<AGROW>
  end
  if ~isempty(sec)
    txt = sprintf('%s\n\n## Studies\n\n%s\n',strtrim(txt),strtrim(strjoin(sec,sprintf('\n\n'))));
  end
end
% =========================================================================
function names = bidsStudies(Pbids)
%bidsStudies. Sub-studies of the BIDS directory Pbids, i.e. the values of
%  the column studyName of its sessions files (sub-*/sub-*_sessions.tsv,
%  several values separated by ";").
  names = {};
  P = cat_vol_findfiles(Pbids,'sub-*_sessions.tsv',struct('depth',2));
  for pi = 1:numel(P)
    try
      C = cat_io_csv(P{pi},'','',struct('delimiter','\t','convert2double',0));
    catch
      continue
    end
    ci = find(strcmpi(C(1,:),'studyName'),1); if isempty(ci) || size(C,1) < 2, continue; end
    v = C(2:end,ci); v = v(cellfun(@ischar,v));
    for vi = 1:numel(v), names = [names strtrim(strsplit(v{vi},';'))]; end %#ok<AGROW>
  end
  names = unique(names(~cellfun('isempty',names) & ~strcmp(names,'n/a')));
end
% =========================================================================
function record(S,Pmdbdir)
%record. Files of the study S used by this run (catDCM2BIDSstudy.json of
%  the database Pmdbdir): list of the files and changes to the former run
%  (added, removed, and changed files), with a warning for changed site
%  entries of the site dictionary (the BIDS labels of the scanner change).
  Pr = fullfile(Pmdbdir,'catDCM2BIDSstudy.json');
  P  = [{S.study S.readme S.sites S.colormap S.logo S.dict} {S.substudies.study} {S.substudies.readme} {S.tables.file}];
  P  = unique(P(~cellfun('isempty',P)),'stable');
  Pcat = fileparts(mfilename('fullpath'));
  rel = @(p) strrep(regexprep(regexprep(p,['^' regexptranslate('escape',[S.dir filesep])],''), ...
    ['^' regexptranslate('escape',[Pcat filesep])],'<CAT>/'),'\','/');
  F  = struct('file',{},'hash',{});
  for pi = 1:numel(P), F(end+1) = struct('file',rel(P{pi}),'hash',fileHash(P{pi})); end %#ok<AGROW>
  R = struct('studydir',S.dir,'time',char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss')), ...
    'files',{F},'sites',{siteEntries(S.sites)});

  fprintf('  Study directory: %s\n',pick(isempty(S.dir),'none (standard description)',S.dir));
  if ~isempty(S.dir)
    fprintf('    files: %s\n',strjoin({F.file},', '));
    if ~isempty(S.substudies), fprintf('    sub-studies: %s\n',strjoin({S.substudies.name},', ')); end
  end
  if exist(Pr,'file')
    try
      O = jsondecode(cat_io_dcm2bids_helper('readText',Pr));
      Of = O.files; if isempty(Of), Of = struct('file',{},'hash',{}); end
      if iscell(Of), Of = [Of{:}]; end
      add = setdiff({F.file},{Of.file}); old = setdiff({Of.file},{F.file});
      [com,ia,ib] = intersect({F.file},{Of.file}); chg = com(~strcmp({F(ia).hash},{Of(ib).hash}));
      if ~strcmp(char(O.studydir),S.dir), fprintf('    former study directory: %s\n',char(O.studydir)); end
      if ~isempty(add), fprintf('    new files: %s\n',strjoin(add,', ')); end
      if ~isempty(old), fprintf('    files not used anymore: %s\n',strjoin(old,', ')); end
      if ~isempty(chg), fprintf('    changed files: %s\n',strjoin(chg,', ')); end
      os = cellstr(O.sites); os = os(~cellfun('isempty',os)); ns = R.sites;
      ser = @(c) regexprep(c,':.*$','');
      chs = setdiff(os(ismember(ser(os),ser(ns))),ns);
      if ~isempty(chs)
        cat_io_cprintf('warn',['    Changed entries of the site dictionary (the BIDS labels of the scans of these ' ...
          'scanners change, the files of the former labels remain in the BIDS directory):\n      %s\n'], ...
          strjoin(cellfun(@(c) sprintf('%s -> %s',c,char(ns(strcmp(ser(ns),ser({c}))))),chs,'UniformOutput',false),sprintf('\n      ')));
      end
    catch e
      cat_io_cprintf('warn','    Former study record not read (%s).\n',e.message);
    end
  end
  cat_io_dcm2bids_helper('writeJSON',Pr,R);
end
% =========================================================================
function E = siteEntries(P)
%siteEntries. Label entries of the site dictionary P (texts "serial:
%  abbreviation siteID") for the comparison of runs.
  E = {}; if isempty(P), return; end
  try
    s = cat_io_dcm2bids_protocols('getSites',{P});
  catch
    return
  end
  E = sort(strtrim(strcat(s(:,1),{': '},s(:,2),{' '},s(:,3))))';
end
% =========================================================================
function h = fileHash(P)
%fileHash. MD5 hash of the file P (size and date without Java).
  try
    fid = fopen(P,'r'); b = fread(fid,inf,'*uint8'); fclose(fid);
    md = java.security.MessageDigest.getInstance('MD5'); md.update(b);
    h = sprintf('%02x',typecast(md.digest,'uint8'));
  catch
    d = dir(P); h = sprintf('%d-%s',d.bytes,datestr(d.datenum,'yyyymmddHHMMSS')); %#ok<DATST>
  end
end
% =========================================================================
function v = pick(c,a,b)
%pick. a if c, otherwise b.
  if c, v = a; else, v = b; end
end

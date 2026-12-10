function varargout = cat_surf_surf2roi(job)
% ______________________________________________________________________
% Function to read surface data for atlas maps and create ROI files.
% The function create CSV, as well as XML files.
% Each atlas requires its own CSV file and existing files will actual  
% be overwriten. 
% In the XML file a structure is used to save the ROIs that allow 
% updating of the data.
%
%   cat_surf_surf2roi(job)
% 
%   job.cdata   .. cell of cells with the left surface cdata files
%                  (same number and order of subjects required)
%   job.rdata   .. cell of left atlas maps
%   job.verb    .. verbose level (default = 1) 
%   job.avg     .. parameter what averaging is use for each ROI
%                  struct('mean',1,'std',1,'min',0,'max',0,'median',1);  
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$ 


% ______________________________________________________________________
% ToDo:
% * read of resampled 
% * area estimation
% * create output (average) maps???
%   > not for calcuation, because of redundant data and this is maybe 
%     a separate function (or use excel) > cat_roi_calc?
%   > not for surface displaying, because this a separate function 
%     cat_roi_display?
% ______________________________________________________________________


  %#ok<*AGROW,*NASGU,*PREALL>>

  % parameter 
  def.verb    = 1; 
  def.debug   = cat_get_defaults('extopts.verb')>2; 
  def.avg     = struct('mean',1,'std',0,'min',0,'max',0,'median',0);  % mean, min, max, median, std
  def.plot    = 0; % not ready
  def.nproc   = 0; % not ready
  def.area    = 0;
  def.vernum  = 0;
  def.resamp  = 1; % resample native data to atlas space (without smoothing)
  job = cat_io_checkinopt(job,def);
    
  % split job and data into separate processes to save computation time
  if isfield(job,'nproc') && job.nproc>0 && (~isfield(job,'process_index'))
    if isfield(job,'pmethod') && job.pmethod==2
      cat_parallelize2(job,mfilename,'cdata'); % queue (with job.popts, e.g. workdir; RD20261210)
    else
      cat_parallelize(job,mfilename,'cdata'); %,'cat_surf_surf2roi');
    end
    return
  elseif isfield(job,'printPID') && job.printPID 
    cat_display_matlab_PID
  end 
  
  % display something
  spm_clf('Interactive'); 
  
  % if rdata is not defined use default atlases
  if ~isfield(job,'rdata')
    job.rdata = cat_vol_findfiles(fullfile(fileparts(mfilename('fullpath')),'atlases_surfaces'),{'lh.aparc_*'});
  end
      
  %% ROI evaluation
  FN = fieldnames(job.avg);
  
  xmlname = cell(numel(job.cdata{1}),1);

  [tmp, pth_templates] = fileparts(cat_get_defaults('extopts.pth_templates'));
  % processing
  [CATrel, CATver] = cat_version; 
  for ri=1:numel(job.rdata)
    %% load atlas map
    %  load the cdata that describe the ROIs of each hemisphere and
    %  read the ROIs IDs and names from the csv or annot files
    rinfo = cat_surf_info(job.rdata{ri},0);

    % skip atlas maps whose lh or rh file is missing (e.g. wrong CAT path in the defaults)
    Prdata_rh = char(cat_surf_rename(job.rdata{ri},'side','rh'));
    if ~exist(job.rdata{ri},'file') || ~exist(Prdata_rh,'file')
      cat_io_cprintf('warn',sprintf(['\n  Surface atlas file "%s" or "%s" not found. ' ...
        'Skip surface ROI estimation for this atlas.\n'],job.rdata{ri},Prdata_rh));
      continue
    end

    switch rinfo.ee
      case '.annot'
        % FreeSurfer annotation files
        [vertices, lrdata, colortable, lrcsv] = cat_io_FreeSurfer('read_annotation',job.rdata{ri});
        [vertices, rrdata, colortable, rrcsv] = cat_io_FreeSurfer('read_annotation',Prdata_rh);
        clear vertices colortable;
      case '.gii'
        % gifti and csv-files
        lrdata = gifti(job.rdata{ri});
        rrdata = gifti(char(cat_surf_rename(rinfo,'side','rh'))); 
        
        rdatacsv = cat_vol_findfiles(strrep(rinfo.pp,'atlases_surfaces',pth_templates),[rinfo.dataname '*.csv']);
        if ~isempty(rdatacsv{1})
          rcsv=cat_io_csv(rdatacsv{1});
        end
      otherwise
        % FreeSurfer and csv-files
        lrdata = cat_io_FreeSurfer('read_surf_data',job.rdata{ri});
        rrdata = cat_io_FreeSurfer('read_surf_data',char(cat_surf_rename(rinfo,'side','rh'))); 
        
        rdatacsv = cat_vol_findfiles(strrep(rinfo.pp,'atlases_surfaces',pth_templates),[rinfo.dataname '*.csv']);
        if ~isempty(rdatacsv{1})
          rcsv=cat_io_csv(rdatacsv{1});
        end
    end
    
    
    %% process the cdata files of each subject
    for si=1:numel(job.cdata{1}) % for each subject
      
      for ti=1:numel(job.cdata)  % for each texture
      
        % check for kind of surface
        sinfo = cat_surf_info(job.cdata{ti}{si},0);
        
        if all(~cell2mat(strfind({'central','hull','sphere','sphere.reg','resampledBySurf2roi'},sinfo.dataname)))
          
          % RD202108: resampled data but without given filename information
          if size(lrdata,1) == 163842 
            type = '164k';
          elseif size(lrdata,1) == 32492
            type = '32k';
          end
          
          % RD202108: data without structured filename
          if isempty(sinfo.name)
            sinfo.name = sinfo.ff;
          end
          
          % load surface cdata 
          if job.resamp && (sinfo.resampled==0 && sinfo.resampled_32k==0) % do temporary resampling
            lCS = get_resampled_values(job.cdata{ti}{si},job.debug,type);
            rCS = get_resampled_values(cat_surf_rename(sinfo,'side','rh'),job.debug,type); 
          elseif strcmp(sinfo.side,'mesh')
            switch sinfo.ee
              case '.gii'
                CS  = gifti(job.cdata{ti}{si});
                CS  = export(CS,'patch');
                CS  = CS.facevertexcdata;
              otherwise
                CS = cat_io_FreeSurfer('read_surf_data',job.cdata{ti}{si});
            end
            lCS.cdata = CS(1:32492);
            rCS.cdata = CS(32492:end); 
          else
            switch sinfo.ee
              case '.gii'
                lCS = gifti(job.cdata{ti}{si});
                rCS = gifti(char(cat_surf_rename(sinfo,'side','rh'))); 
              otherwise
                lCS = cat_io_FreeSurfer('read_surf_data',job.cdata{ti}{si});
                rCS = cat_io_FreeSurfer('read_surf_data',char(cat_surf_rename(sinfo,'side','rh')));
            end
          end

          % basic entries
          clear ccsv; 
          switch rinfo.ee
            case '.annot'
              catROI{si}.(rinfo.dataname).ids(1:2:size(lrcsv,1)*2-2,1)   = cell2mat(lrcsv(2:end,1));
              catROI{si}.(rinfo.dataname).ids(2:2:size(rrcsv,1)*2-2,1)   = cell2mat(rrcsv(2:end,1));
              catROI{si}.(rinfo.dataname).names(1:2:size(lrcsv,1)*2-2,1) = lrcsv(2:end,2);
              catROI{si}.(rinfo.dataname).names(2:2:size(rrcsv,1)*2-2,1) = rrcsv(2:end,2);
              for roii=1:2:numel(catROI{si}.(rinfo.dataname).ids)-1
                catROI{si}.(rinfo.dataname).names{roii,1}   = ['l' catROI{si}.(rinfo.dataname).names{roii}];
                catROI{si}.(rinfo.dataname).names{roii+1,1} = ['r' catROI{si}.(rinfo.dataname).names{roii+1}];
              end 
            otherwise
              catROI{si}.(rinfo.dataname).ids      = rcsv(1:end,1);
              catROI{si}.(rinfo.dataname).names    = rcsv(1:end,2);
          end
          catROI{si}.(rinfo.dataname).comments = {'cat_surf_surf2roi'};
          catROI{si}.(rinfo.dataname).version  = CATver; 

          for ai=1:numel(FN)
            if job.avg.(FN{ai})
              if sum(cell2mat(struct2cell(job.avg)))==1 && strcmp(FN{1},'mean')
                fieldname = sinfo.dataname;
              else
                fieldname = sprintf('%s_%s',FN{ai},sinfo.dataname);
              end
              if strcmpi(spm_check_version,'octave'), maxchar = 127; else, maxchar = 1023; end
              fieldname = cat_io_strrep(fieldname,num2cell(char([33:47,124:maxchar])),'_');
              fieldname = cat_io_strrep(fieldname,'__','_');
              switch FN{ai}
                case {'min','max'},           nanfunc = ''; 
                case {'mean','median','std'}, nanfunc = 'cat_stat_nan';
              end
              
              for roii=1:numel(catROI{si}.(rinfo.dataname).ids)
                switch catROI{si}.(rinfo.dataname).names{roii}(1)
                  case 'l', catROI{si}.(rinfo.dataname).data.(fieldname)(roii,1) = ...
                      eval(sprintf('%s%s(lCS.cdata(lrdata==catROI{si}.(rinfo.dataname).ids(roii)))',nanfunc,FN{ai}));
                  case 'r', catROI{si}.(rinfo.dataname).data.(fieldname)(roii,1) = ...
                      eval(sprintf('%s%s(rCS.cdata(rrdata==catROI{si}.(rinfo.dataname).ids(roii)))',nanfunc,FN{ai})); 
                  case 'b', catROI{si}.(rinfo.dataname).data.(fieldname)(roii,1) = ...
                      eval(sprintf(['%s%s(lCS.cdata(lrdata==catROI{si}.(rinfo.dataname).ids(roii))) + ' ...
                                    '%s%s(rCS.cdata(rrdata==catROI{si}.(rinfo.dataname).ids(roii)))'],nanfunc,FN{ai},nanfunc,FN{ai}));
                  otherwise, catROI{si}.(rinfo.dataname).data.(fieldname)(roii,1) = nan; 
                end
              end
              
              % write xml data
              [roidir,sdir] = fileparts( fileparts( job.cdata{ti}{si}) ); 
              roidir = fullfile(roidir,strrep(sdir,'surf','label'));
              if ~exist(roidir,'dir'), mkdir(roidir); end
              xmlname{si} = fullfile(roidir,['catROIs_' sinfo.name '.xml']);
              cat_io_xml(xmlname{si},catROI{si},'write+'); 
              
              % delete temporarily resampled files
              if exist(char(cat_surf_rename(sinfo,'dataname',[sinfo.dataname '.resampledBySurf2roi'],'ee','')),'file')
                delete(char(cat_surf_rename(sinfo,'dataname',[sinfo.dataname '.resampledBySurf2roi'],'ee','')));
              end
              if exist(char(cat_surf_rename(sinfo,'dataname',[sinfo.dataname '.resampledBySurf2roi'],'ee','','side','rh')),'file');
                delete(char(cat_surf_rename(sinfo,'dataname',[sinfo.dataname '.resampledBySurf2roi'],'ee','','side','rh')));
              end
            end
          end          
        end
      end
    end
  end

  if nargout==1, varargout{1}.xmlname = xmlname; end
  
end

function resamp = get_resampled_values(P,debug,type)
  if ~exist('type','var'), type = '164k'; end
  switch type
    case '164k', fsavgDir = fullfile(fileparts(mfilename('fullpath')),'templates_surfaces');
    case '32k',  fsavgDir = fullfile(fileparts(mfilename('fullpath')),'templates_surfaces_32k');
  end   
  P = deblank(char(P));
 
  [pp,ff,ex]   = spm_fileparts(P);

  name = [ff ex];
  name = strrep(name,'.gii',''); % remove .gii extension
  hemi = ff(1:2);

  k = strfind(name,'.');
  pname = ff(k(1)+1:k(2)-1);
  Pcentral   = [strrep(name,pname,'central') '.gii'];
  Pspherereg = fullfile(pp,strrep(Pcentral,'central','sphere.reg'));
  Presamp    = fullfile(pp,strrep(Pcentral,'central',[pname '.resampledBySurf2roi.resampled']));
  Pvalue     = fullfile(pp,strrep(Pcentral,'central',[pname '.resampledBySurf2roi']));
  Pvalue     = strrep(Pvalue,'.gii',''); % remove .gii extension
  Pcentral   = fullfile(pp,Pcentral);
  Pfsavg     = fullfile(fsavgDir,[hemi '.sphere.freesurfer.gii']);
  Pmask      = fullfile(fsavgDir,[hemi '.mask']);

  % fallback for non-standard filenames and gzipped inputs
  sinfo = cat_surf_info(P,0);
  if ~exist(Pcentral,'file') && isfield(sinfo,'Pmesh') && exist(sinfo.Pmesh,'file')
    Pcentral = sinfo.Pmesh;
  end
  if ~exist(Pcentral,'file')
    try
      Pcentral_alt = char(cat_surf_rename(sinfo,'dataname','central','ee','.gii'));
      if exist(Pcentral_alt,'file'), Pcentral = Pcentral_alt; end
    catch %#ok<CTCH>
    end
  end
  if ~exist(Pspherereg,'file')
    [ppc,ffc,exc] = spm_fileparts(Pcentral);
    Pspherereg = fullfile(ppc,strrep([ffc exc],'.central.','.sphere.reg.'));
  end
  if ~exist(P,'file') && exist([P '.gz'],'file')
    gunzip([P '.gz']);
  end

  
  % check whether temporary resampled file already exists
  if ~exist(Pvalue,'file')
        
    % resample values using warped sphere 
    cmd = sprintf('CAT_SurfResample "%s" "%s" "%s" "%s" "%s" "%s"',Pcentral,Pspherereg,Pfsavg,Presamp,P,Pvalue);
    err = cat_system(cmd,debug,0);
    if exist(Presamp,'file'), delete(Presamp); end

  end

  % if resampling failed try gii output or return NaNs
  if ~exist(Pvalue,'file') && ~exist([Pvalue '.gii'],'file') && ~exist([Pvalue '.gii.gz'],'file')
    try
      Sfsavg = gifti(Pfsavg);
      resamp.cdata = nan(size(Sfsavg.vertices,1),1);
    catch
      resamp.cdata = nan(0,1);
    end
    return
  end

  % get surface values
  %resamp.cdata = gifti(Pvalue);
  if exist(Pvalue,'file')
    resamp.cdata = cat_io_FreeSurfer('read_surf_data',Pvalue);
  else
    Pgii = [Pvalue '.gii'];
    if ~exist(Pgii,'file') && exist([Pgii '.gz'],'file')
      Pgii = [Pgii '.gz'];
    end
    g = gifti(Pgii);
    resamp.cdata = g.cdata;
  end

end

%=======================================================================
function roidir = get_surface_roi_dir(surfdir,surffolder,labelfolder)
% Derive output label directory for surface ROI xml files.

  roidir = surfdir;

  % Fix accidental nested structure ".../mri/derivatives/..."
  roidir = strrep(roidir,[filesep 'mri' filesep 'derivatives' filesep],...
                         [filesep 'derivatives' filesep]);

  % Use only absolute surface path transformation to avoid duplicated
  % "derivatives/CAT.../derivatives/CAT..." insertions.
  if numel(roidir) >= 5 && strcmp(roidir(end-4:end),[filesep 'surf'])
    roidir = [roidir(1:end-4) 'label'];
  else
    roidir = strrep(roidir,[filesep 'surf' filesep],[filesep 'label' filesep]);
  end

  % keep arguments for backward compatibility
  %#ok<NASGU>
  surffolder = surffolder;
  labelfolder = labelfolder;
end
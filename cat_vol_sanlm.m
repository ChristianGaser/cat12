function out = cat_vol_sanlm(varargin)
% Spatial Adaptive Non Local Means (SANLM) Denoising Filter
%_______________________________________________________________________
% Filter a set of images and add the prefix 'sanlm_'.
% Missing input (data) will call GUI or/and use defaults. 
%
% Examples:
%   cat_vol_sanlm(struct('data','','prefix','n','rician',0));
%   cat_vol_sanlm(struct('data','','NCstr',[-1:0.5:1,inf,-inf));
%
% Input:
%  job - harvested job data structure (see matlabbatch help)
% 
% Output:
%  out - computation results, usually a struct variable.
%
%  cat_vol_sanlm(job)
%
%  job
%   .data             .. set of images 
%   .prefix           .. prefix for filtered images (default = 'sanlm_') 
%   .suffix           .. suffix for filtered images (default = '')
%                        'NCstr' will add the used parameter 
%   .verb             .. verbose processing (default = 1)
%   .spm_type         .. file datatype (default single = 16);
%   .replaceNANandINF .. replace NAN by 0, -INF by minimum and INF by maximum
%   .rician           .. noise distribution
%   .intlim           .. intensity limitation (default = 0.9999)
%   .addnoise         .. add noise to noiseless regions
%     Add minimal amount of noise in regions without any noise to avoid
%     problems of image segmentation routines. The value defines the 
%     strength of the noise by the percentage of the mean signal intensity. 
%   .NCstr            .. strength of noise correction (default = -inf) 
%     A value of 1 used the full correction by the SANLM filter. Values 
%     between 0 and 1 mix the original and the filtered images, whereas
%     INF estimated a global value depending on the changes of the SANLM
%     filter that reduce to strong filtering in high quality data.
%     Negative values work on a local rather than a global level. 
%     A value of -INF is recommend, but you define a set of values (see
%     example) for further changes depending on your data. 
%     
%      0                  .. no denoising 
%      1                  .. full denoising (original sanlm)
%      2                  .. "light":   NCstr=-0.5, red=0, fred=0; iterm=0 
%      3 | -inf           .. "medium":  NCstr=-1.0, red=1, fred=0; iterm=0
%      4                  .. "strong":  NCstr= 1.0, red=1, fred=1; iterm=1
%      0 < job.NCstr < 1  .. automatic global correction with user weighting
%     -9 < job.NCstr < 0  .. automatic local correction with user weighting
%      inf                .. global automatic correction
%     -inf                .. local automatic correction
%
%   .returnOnlyFilename   .. just to get the resulting filenames for SPM 
%                            batch mode (default = 0)
%   .resolutionDependency .. resolution depending filter strength 
%     Use the .resolutionDependencyRange Parameter (default = 1)
%   .resolutionDependencyRange .. [full-correction no-correction]
%     Limit the filter size depending on the general brain size, where 
%     filtering of images with 2.5 mm voxel size and higher will remove 
%     important anatomical information (default = [1 2.5]).    
%   .red                  .. low resolution filtering (if high-res data)
%   .fred                 .. force resolution reduction 
%   .iter                 .. additional iterations on the reduced resolution
%                            (default = 0)
%   .iterm                .. additional main iterations of the full filter
%                            (default = 0)
%
% Some MR images were interpolated or use a limited frequency spectrum to 
% support higher spatial resolution with acceptable scan-times 
% (eg. 0.5x0.5x1.5 mm on a 1.5 Tesla scanner). However, this can result in
% "low-frequency" noise that can not be handled by the standard NLM filter.
% Hence, an additional filtering step is used on a reduces resolution that
% uses an internal call of this routine with direct image in- an output.
% 
%   src = cat_vol_sanlm(job,V,i,src)
%
% As far as filtering of low resolution data will also remove anatomical
% information the filter uses by default maximal one reduction with a  
% resolution limit of 1.6 mm. I.e. a 0.5x0.5x1.5 mm image is reduced 
% to 1.0x1.0x1.5 mm, whereas a 0.8x0.8x0.4 mm images is reduced to 
% 0.8x0.8x0.8 mm and a 1x1x1 mm dataset is not reduced at all. 
%
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

    % this function adds noise to the data to stabilize processing and we
    % have to define a specific random pattern to get the same results each time
    if exist('rng','file') == 2, rng('default'); rng(0); else, rand('state',0); randn('state',0); end
    
    if nargin == 0 
        varargin{1}.data = cellstr(spm_select([1 Inf],'image','select images to filter'));
        if isempty(char(varargin{1}.data)); return; end
    end
    
    % default optoins
    def.verb                        = 2;         % be verbose
    def.prefix                      = 'sanlm_';  % prefix
    def.suffix                      = '';        % suffix
    def.replaceNANandINF            = 1;         % replace NAN and INF
    def.spm_type                    = 16;        % file datatype (default single)
    def.NCstr                       = -Inf;      % 0 - no denoising, eps - light denoising, 
                                                 % 1 - maximum denoising, inf = auto; 
    def.rician                      = 0;         % use inf for GUI
    def.intlim                      = [0.9999 0.9999];    % general intensity limitation to remove strong outlier
    def.resolutionDependency        = 1;         % resolution depending filter strength
    def.resolutionDependencyRange   = [1 2.5];   % [full-correction no-correction]
    def.relativeIntensityAdaption   = 1;         % use intensity to limit relative corrections (0 - none, 1 - full)
    def.relativeIntensityAdaptionTH = 1;         % larger values for continuous filter strength
    def.relativeFilterStengthLimit  = 1;         % limit the noise correction by the relative changes 
                                                 % to avoid over-filtering in low intensity regions
    def.outlier                     = 0;         % threshold to define outlier voxel to filter them with full strength
    def.addnoise                    = 0;         % option to add a minimal amount of noise in regions without noise
    def.returnOnlyFilename          = 0;         % just to get the resulting filenames for SPM batch mode
    def.red                         = 0;         % number of reductions (be careful using values greater 1!)
    def.fred                        = 0;         % force reduce
    def.iter                        = 0;         % additional inner iterations on the reduced resolution
    def.iterm                       = 0;         % additional main iterations of the full filter
    def.lazy                        = 0;         % avoid reprocessing if file exist 
    job = varargin; 
    if isfield(job{1},'nlmfilter')
      subfield = fieldnames(job{1}.nlmfilter); 
      FN = fieldnames(job{1}.nlmfilter.(subfield{1})); 
      for fni = 1:numel(FN)
        job{1}.(FN{fni}) = job{1}.nlmfilter.(subfield{1}).(FN{fni}); 
      end
    end
    job{1} = cat_io_checkinopt(job{1},def);
    
    % special cases of the CAT GUI
    if isfield(job{1},'nlmfilter') 
      if isfield(job{1}.nlmfilter,'optimized')
        job{1} = cat_io_checkinopt(job{1}.nlmfilter.optimized,job{1});
      elseif isfield(job{1}.nlmfilter,'expert')
        job{1} = cat_io_checkinopt(job{1}.nlmfilter.expert,job{1});
      elseif isfield(job{1}.nlmfilter,'classic')
        job{1}.resolutionDependency       = 0;
        job{1}.relativeIntensityAdaption  = 0; 
        job{1}.relativeFilterStengthLimit = 0; 
      end
    end
    
    % general settings
    if nargin > 0 && isstruct(job{1}) && isfield(job{1},'nlmfilter') && isfield(job{1}.nlmfilter,'optimized') && isfield(job{1}.nlmfilter,'NCstr') 
      job{1}.NCstr = job{1}.nlmfilter.optimized.NCstr; 
    end
    if nargin > 0 && isstruct(job{1}) && isfield(job{1},'NCstr') && ...
      ( isfield(job{1},'nlmfilter') && ~isfield(job{1}.nlmfilter,'classic') )
        switch job{1}.NCstr
          case 2,        job{1}.NCstr =  -0.5; job{1}.red = 0; job{1}.fred = 0; job{1}.iterm = 0; name = 'light';
          case {3,-inf}, job{1}.NCstr =  -1.0; job{1}.red = 1; job{1}.fred = 0; job{1}.iterm = 0; name = 'medium';
          case 4,        job{1}.NCstr =   1.0; job{1}.red = 1; job{1}.fred = 1; job{1}.iterm = 0; job{1}.iter = 0; name = 'strong';
          case 5,        job{1}.NCstr =   1.0; job{1}.red = 1; job{1}.fred = 1; job{1}.iterm = 1; job{1}.iter = 1; name = 'heavy';
          case 12,       job{1}.NCstr =  -0.5; job{1}.red = 0; job{1}.fred = 0; job{1}.iterm = 0; name = 'lightavg';
                         job{1}.addnoise = 0;  job{1}.outlier = 0; 
          case 14,       job{1}.NCstr =  -1.0; job{1}.red = 1; job{1}.fred = 1; job{1}.iterm = 0; job{1}.iter = 0; name = 'strongavg';
                         job{1}.addnoise = 0;  job{1}.outlier = 0; 
          otherwise,     name = num2str(abs(job{1}.NCstr));
        end 
        job{1}.nlmfilter.optimized.NCstr = job{1}.NCstr; 
      if ~isempty(strfind(job{1}.prefix,'PARA'))
        job{1}.prefix = strrep(job{1}.prefix,'PARA',['optimized-' name '_']); 
      end
      if ~isempty(strfind(job{1}.suffix,'PARA'))
        job{1}.suffix = strrep(job{1}.suffix,'PARA',['_optimized-' name]); 
      end
      job{1}.filtername = ['optimized-' name]; 
    elseif isfield(job{1},'nlmfilter') && isfield(job{1}.nlmfilter,'classic')
      if ~isempty(strfind(job{1}.prefix,'PARA'))
        job{1}.prefix = strrep(job{1}.prefix,'PARA','classic_'); 
      end
      if ~isempty(strfind(job{1}.suffix,'PARA'))
        job{1}.suffix = strrep(job{1}.suffix,'PARA','_classic'); 
      end
      job{1}.filtername = 'classic';
    elseif nargin > 0 && isstruct(job{1})
      job{1}.filtername = 'manual';
    else
      job{1}.filtername = '';
    end
    
    if nargin <= 1 && isstruct(varargin{1}) % job structure input
        out.files = cat_vol_sanlm_file(job{1});
    else % image input
        out = cat_vol_sanlm_filter(job{:});
    end

end

%_______________________________________________________________________
function varargout = cat_vol_sanlm_file(job)
    
    if ~isfield(job,'data') || isempty(job.data)
     job.data = cellstr(spm_select([1 Inf],'image','select images to filter'));
    else
       job.data = cellstr(job.data);
    end
    if isempty(char(job.data)); if nargout>0, varargout{1} = {{''}}; end; return; end


    % map GUI data
    if isfield(job,'nlmfilter') 
        if isfield(job.nlmfilter,'classic') 
            job.NCstr = 1; 
        elseif isfield(job.nlmfilter,'optimized') 
            FN = fieldnames(job.nlmfilter.optimized); 
            for fni=1:numel(FN)
                if isfield(job.nlmfilter.optimized,FN{fni})
                    job.(FN{fni}) = job.nlmfilter.optimized.(FN{fni}); 
                end
            end
        end
    end

    % parameter limitations
    if ~isinf(job.NCstr), job.NCstr = max(-9.99,min(1,job.NCstr)); end        % guarantee values from -9.99 to 1 or inf
    job.resolutionDependency        = max(0,min(9.99,job.resolutionDependency));
    job.relativeIntensityAdaption   = max(0,min(9.99,job.relativeIntensityAdaption));
    job.relativeIntensityAdaptionTH = max(0,min(9.99,job.relativeIntensityAdaptionTH));
    job.relativeFilterStengthLimit  = max(0,min(9.99,job.relativeFilterStengthLimit));
    job.outlier                     = max(0,min(9.99,job.outlier));
    job.addnoise                    = max(0,min(9.99,job.addnoise));

    % create automatic filenames by the parameter
    if ~isempty(strfind(job.prefix,'PARA'))
        nprefix = strrep(job.prefix,'PARA',''); 
        if numel(nprefix)>0 && ~(strcmp(nprefix(end),'_') || strcmp(nprefix(end),'-')), nprefix = [nprefix '_']; end
        if job.NCstr>=0
            job.prefix = sprintf('%sNC%0.2f_',nprefix,job.NCstr); 
        elseif isinf(job.NCstr) && sign(job.NCstr)==-1
            job.prefix = sprintf('%sNC%0.2f_',nprefix,3); 
        else
            job.prefix = sprintf('%sNC%-0.2f_RN%d_RD%d_RIA%0.2f_RR%d_FR%d_RNI%d_OL%0.2f_PN%0.1f_iterm%d_iter%d',...
                nprefix, job.NCstr , job.rician , job.resolutionDependency , job.red , job.fred , job.relativeIntensityAdaption , ...
                job.replaceNANandINF , job.outlier , job.addnoise , job.iterm , job.iter); 
        end
    elseif ~isempty(strfind(job.suffix,'PARA'))
        if isscalar(job.NCstr) && job.NCstr>=0 
            job.suffix = sprintf('_NC%0.2f',job.NCstr); 
        elseif isinf(job.NCstr) && sign(job.NCstr)==-1
            job.prefix = sprintf('_NC%0.2f',3); 
        else
            job.suffix = sprintf('_NC%-0.2f_RN%d_RD%d_RIA%0.2f_RR%d_FR%d_RNI%d_OL%0.2f_PN%0.1f_iterm%d_iter%d',...
                job.NCstr , job.rician , job.resolutionDependency , job.red , job.fred , job.relativeIntensityAdaption , ...
                job.replaceNANandINF , job.outlier , job.addnoise , job.iterm , job.iter); 
        end
    end
    % just to get the resulting filenames for SPM batch mode
    for i = 1:numel(job.data)
            [pth,nm,xt,vr]  = spm_fileparts(deblank(job.data{i})); 
            varargout{1}{i,1} = fullfile(pth,[job.prefix nm job.suffix xt vr]);
    end
    if job.returnOnlyFilename
        return
    end

    
    % == prepare filtering of higher dimensions == 
    % To filter higher dimentions, we just filter every 3D subvolume within the file.
    [data1,id] = unique(spm_file(job.data,'number',''));
    rerun1     = repmat( ~job.lazy, size(data1)) | cat_io_rerun( varargout{1}, job.data  );
    iszipped   = cellfun( @(x) strcmp(x,'gz') , spm_file( data1, 'ext' ) );
    varargout1{1} = varargout{1}(id);
    
    % gunzip
    for fi = numel(data1):-1:1
      if iszipped(fi) && rerun1(fi) 
        fprintf('  Gunzip %s', data1{fi}); 
        try 
          if ~exist(spm_file(data1{fi},'ext',''),'file'), gunzip( data1{fi} ); end
          data1{fi} = spm_file(data1{fi},'ext',''); 
          fprintf('\n'); 
        catch
%          data1{fi} = []; 
          cat_io_cprintf('err',' failed! \n'); 
        end
      end
    end

    % prepare new image list for filtering
    dimlim   = inf; % just for quick tests! 
    data2    = {}; 
    rerun2   = [];
    data2nd  = [];
    data1nd  = ones(size(data1)); 
    for fi = 1:numel(data1)
      Vfi    = spm_vol( data1{fi} ); % read full image
      data1nd(fi) = min( dimlim, max( [  Vfi(:).n ] )); % size of the last dimention beyond the 3D case 
      data2nd = [ data2nd ;  repmat( data1nd(fi) , data1nd(fi) , 1) ]; %#ok<AGROW>
      rerun2  = [ rerun2 ; repmat( rerun1(fi) , data1nd(fi) , 1) ]; %#ok<AGROW>
      data2   = [ data2 ; strcat( ...
        repmat( data1(fi) , data1nd(fi), 1 ), ...
        repmat( ','       , data1nd(fi), 1 ), ...
        num2str( (1:data1nd(fi))' ) ) ]; %#ok<AGROW>
    end
    job.data0    = job.data; 
    job.data     = data2; 
    job.data1sz4 = data2nd; 

    % load header 
    V  = spm_vol(char(job.data));

    % new banner
    if isfield(job,'process_index') && job.verb, spm('FnBanner',mfilename); end
    spm_clf('Interactive'); 
    spm_progress_bar('Init',numel(job.data),'SANLM-Filtering','Volumes Complete');

    for fi = 1:numel(job.data)
      if rerun2(fi)
        cat_vol_sanlm_filter(job,V,fi);
      end
    end

    %% zip
    for fi = 1:numel(job.data0)
      if iszipped(fi) && rerun1(fi)
        fprintf('  Zip %s', data1{fi}); 
        % remove the unzipped version if the zipped version exist
        if exist( data1{fi} ,'file') && exist( [data1{fi} '.gz'] ,'file'), delete( data1{fi}  ); end
        % gzip the ouput if the input was zipped
        gzip( spm_file( varargout1{1}{fi} ,'ext','') ); 
        delete( spm_file( varargout1{1}{fi} ,'ext','') ); 
        fprintf('\n'); 
      end
    end
      
    if isfield(job,'process_index') && job.verb, fprintf('Done\n'); end
    spm_progress_bar('Clear');
end

%_______________________________________________________________________
function [src2,NCstr] = cat_vol_sanlm_filter(job,V,i,src)
    Vo = V;

    QMC   = cat_io_colormaps('marks+',17);
    color = @(m) QMC(max(1,min(size(QMC,1),round(((m-1)*3)+1))),:);

    % if there is a breakpoint in this file set debug=1 and do not clear temporary variables 
    dbs   = dbstatus; debug = 0; for dbsi=1:numel(dbs), if strcmp(dbs(dbsi).name,mfilename); debug = 1; break; end; end


    [pth,nm,xt,vr] = spm_fileparts(deblank(V(i).fname)); %#ok<ASGLU>
 
    stime = clock; stimef = clock;
    vx_vol  = sqrt(sum(V(i).mat(1:3,1:3).^2));

    if nargin<4
      % read plane-wise as single (spm_read_vols returns double, same values)
      src = zeros(V(i).dim(1:3),'single');
      for p = 1:V(i).dim(3)
        src(:,:,p) = single(spm_slice_vol(V(i),spm_matrix([0 0 p]),V(i).dim(1:2),0));
      end
    else
      src = single(src);
    end

    % get zero areas before filtering to consider skull-stripped data
    ind_zero = src == 0;
        
    % in case of 2D input extend it temporary
    isimg = 0; 
    if ismatrix(src)
      isimg = 1; 
      src = repmat(src,[1,1,3]);
    end 

    for im=1:1+job.iterm  
      % prevent NaN and INF
      if job.replaceNANandINF
        src(isnan(src)) = 0;
        src(isinf(src) & src<0) = min(src(:));
        src(isinf(src) & src>0) = max(src(:));
      else
        if sum(isnan(src(:))>0), nanmsk = isnan(src); end
        if sum(isinf(src(:))>0), infmsk = int8( isinf(src) .* sign(src) ); end
      end
      
      % histogram limit
      [src,srcth] = cat_stat_histth(src,job.intlim); 
       
      % use intensity normalisation because cat_sanlm did not filter values below ~0.01 
      th  = max( cat_stat_nanmean( src(src(:)>cat_stat_nanmean(src(src(:)>0))) ) , ...
                 abs(cat_stat_nanmean( src(src(:)<abs(cat_stat_nanmean(src(src(:)<0)))))) );
        
               
               
      % low resolution filtering
      % -------------------------------------------------------------------
      if job.red>0 && (any(vx_vol<0.8) || job.fred )
        [srcr,resr]   = cat_vol_resize( src ,'reduceV',vx_vol,min(2.2*(job.fred+1),min(vx_vol)*2.3),32,'median');
        
        jobr            = job;
        jobr.red        = job.red - 1;
        jobr.iterm      = 0; 
        jobr.addnoise   = 0;                        % no additional noise on lower resolution 
        jobr.resolutionDependency      = 1;         % resolution depending filter strength
        jobr.resolutionDependencyRange = [1 1.6];   % [full-correction no-correction]
        jobr.outlier    = 0; 
        if 0 % RD20220302: deactivated ... this was even not used before and rewritten by the next if-block 
          jobr.NCstr    = -prod(3-resr.vx_red)*2 .* ...                 
                          min(1,1 - (mean(resr.vx_volr) - jobr.resolutionDependencyRange(1) )) / ...
                          diff(jobr.resolutionDependencyRange); 
        end
        if 0 % RD20220302: deactivated
          % larger var => more information
          Ygr   = cat_vol_grad(srcr/th,resr.vx_volr,0); 
          grsd  = std(Ygr(Ygr(:)>0)); 
          grrel = numel(Ygr(Ygr(:)>grsd))/numel(Ygr(Ygr(:)>0)); 
          jobr.NCstr =  jobr.NCstr .* jobr.NCstr * grrel*10; 
        end
        srco = src;
        if any(resr.vx_red>1) && any( resr.vx_volr < jobr.resolutionDependencyRange(2)*(job.fred+1) ) && jobr.NCstr~=0
          % first block
          Vr = V(i); Vmat = spm_imatrix(Vr.mat); Vmat(7:9) = Vmat(7:9).*resr.vx_red; Vr.mat = spm_matrix(Vmat);
          srcR  = cat_vol_resize(srcr,'dereduceV',resr,'cubic');
          for iter=1:1+job.iter
            [srcr,NCstrr1(iter)]  = cat_vol_sanlm_filter(jobr,Vr,1,srcr);
          end
          srcRS = cat_vol_resize(srcr,'dereduceV',resr,'cubic');
          src   = (src - srcR) + srcRS; 
          clear srcRS srcr srcR;
  
          % second block
          if 1 % the second displaced filtering helps to deduce low frequency noise a little bit more 
            [srcr,resr] = cat_vol_resize( src(2:end,2:end,2:end) ,'reduceV',...
              vx_vol,min(2.2*(job.fred+1),min(vx_vol)*2.3),32,'median');
            srcRr = cat_vol_resize(srcr,'dereduceV',resr,'cubic');
            srcR  = src; srcR(2:end,2:end,2:end) = srcRr; 
            for iter=1:1+job.iter
              [srcr,NCstrr2(iter)]  = cat_vol_sanlm_filter(jobr,Vr,1,srcr);
            end
            srcRr = cat_vol_resize(srcr,'dereduceV',resr,'cubic');
            srcRS = src; srcRS(2:end,2:end,2:end) = srcRr; 
            src   = src + (src - srcR) + srcRS; 
            clear srcRS srcr srcR;
            src = src / 2;
          end
        else
          NCstrr1 = 0; NCstrr2 = 0; 
        end
        
        NCstrr = mean([NCstrr1 NCstrr2]); % or sum() / 2 ;
        %NCstrr = 15 * abs(cat_stat_nanmean(abs(src(:)/th - srco(:)/th))); 
      else
        NCstrr = 0; 
      end
      if job.verb>1 && (nargin>3 || NCstrr>0) 
        cat_io_cprintf('g5',sprintf('R%1d) %0.2fx%0.2fx%0.2f mm:  ',job.red,vx_vol)); stime = clock; 
      end
      
      
      % the real noise filter
      if im==1, srco = src; end
      src = (src / th) * 100; 
      src = (src - srcth(1)); % avoid negative values!
      cat_sanlm(src,3,1,job.rician);
      src = src + srcth(1);  % restore original intensity range 
      src = (src / 100) * th; 
      if job.verb>1 && (nargin>3 || NCstrr>0) && im<1+job.iterm
        if job.verb>1 && (nargin>3 || NCstrr>0), cat_io_cprintf('g5',sprintf('  %5.0fs\n',etime(clock,stime))); end
      end
    end
      
    % measures changes
    % (step-wise to limit full-size temporaries, same element operations)
    NCrate = src / th; NCrate = NCrate - srco / th; NCrate = abs(NCrate); 
    NCrate = cat_stat_nanmean(NCrate(:)); 
    
    % set actual filter rate - limit later!
    % the factor 15 was estimated on the BWP 
    NCstr                         = job.NCstr; 
    NCstr(isinf(NCstr) & NCstr>0) = 15 * NCrate;   
    NCstr(isinf(NCstr) & NCstr<0) = -1;   
   
   
    for NCstri = 1:numel(NCstr)
       
        if NCstr(NCstri)<0
        % adaptive local denoising 

            %% prepare local map
            % use less filtering for low-res data to avoid anatomical blurring ???
            NCs   = src - srco; NCs = abs(NCs); NCs = NCs / th; NCs = max(eps,NCs); 
            
            % preserve anatomical details by describing the average changes
            % and not the strongest - this reduce the ability of artifact
            % correction!
            stdNC = std(NCs(NCs(:)~=0)); 
            NCsm  = cat_vol_median3(NCs,NCs>stdNC,true(size(NCs))); % replace outlier
            [NCsr,resT2] = cat_vol_resize(NCsm,'reduceV',vx_vol,2,32,'meanm'); clear NCsm; 
            NCsr  = cat_vol_localstat(NCsr,true(size(NCs)),1,1);
            NCsr  = cat_vol_smooth3X(NCsr,1/mean(resT2.vx_volr));
            NCsr  = cat_vol_resize(NCsr,'dereduceV',resT2); 
            NCso  = NCs;  
            
            % no correction of local abnormal high values (anatomy)
            % (= NCsr + msk .* (-NCsr) for finite NCsr without full-size temporaries)
            NCs = NCso>stdNC & NCso<=stdNC*4 & NCso>NCsr*2 & NCso<NCsr*16; 
            NCsr(NCs) = 0; NCs = NCsr; 
            if ~debug, clear NCsr; end
            if ~(job.outlier>0) && ~debug, clear NCso; end % only used for outliers
            NCs = cat_vol_smooth3X(NCs,2/mean(resT2.vx_vol));  
            % weighting
            NCs = NCs ./ mean(NCs(:)); NCs = max(0,min(1,NCs * (15*NCrate) * abs(NCstr(NCstri)))); 
            
            
            
            % Volume dependency with lower filtering in images with lower resolution. 
            % Even low noise correction in structural images with low resolution
            % can remove important anatomical details. Hence, filter strength is 
            % here linear adapted by the average voxel resolution.
            % For volumeDependencyRange = [1 2.5]  images with 1 mm or better are fully filtered, 
            % whereas images with 2.5 mm or lower resolution are not filtered
            if job.resolutionDependency
              NCs = NCs .* max( 0 , min( 1 , 1 - ...
                ( mean(vx_vol) - job.resolutionDependencyRange(2) ) / ...
                diff(job.resolutionDependencyRange) ) ); 
            end

            
                    
            %% relative changes
            %  The SANLM filter is often very successful in the background
            %  and removed nearly all noise. However, routines such as the
            %  SPM Unified Segmentation expect Gaussian distribution in all
            %  regions and is troubled by regions with too low variance. 
            %  Hence, a relative limitation of SANLM correction is added 
            %  here that is based on the bias reduced image intensity. 
            %
            %  NCi defines the normalized intensity to estimate the relative change rate.
            %  The log10 function is used to reduce bias effects.
            %  A small resolution dependent (anatomical) blurring is used to avoid artifacts
            %  but large values would be counterproductive (job.relativeIntensityAdaption). 
            %  The average change rate in signal region is estimated (mNCs) and used as limit
            %  for corrections (job.relativeFilterStengthLimit), where higher values allow 
            %  stronger filtering. 
            if job.outlier>0
              [NCi,range]  = cat_stat_histth(src,job.intlim); % lower values > more similar filtering
              NCi  = max(eps,log10( 1 + (NCi + range(1)) / diff(range) * 7 + 3 )); % bias corr + intensity normalization 
              NCi  = cat_vol_smooth3X( NCi , job.relativeIntensityAdaption / mean(vx_vol)); % smoothing
              if job.relativeIntensityAdaption>0 && ...
                 job.relativeFilterStengthLimit && ~isinf(job.relativeFilterStengthLimit)
                  NCsi = NCs ./ max(eps,NCi); 
                  mNCs = cat_stat_nanmean( NCsi(src(:)>th/2 & NCsi(:)>0 )) * ...
                            job.relativeFilterStengthLimit * ...
                            max(1,min(4,4 - job.relativeIntensityAdaption*2)); % lower boundary for strong adaptation
                  NCsi = min( NCsi , mNCs ) .* NCi; 

                  % Finally, both images were mixed
                  NCs  = NCs  * (1 - job.relativeIntensityAdaption) + ... % linear average model to contoll filter strength
                         NCsi *      job.relativeIntensityAdaption; 
                  if ~debug, clear NCsi; end
              end  
            

            
              % heavy outlier / artifacts
              NCi = min(1,max(0,NCi .* (NCso - ( (stdNC*2) / job.outlier ) ) ./ ((stdNC*2) / job.outlier ))); 
              NCs = max(NCs, NCi); 
              if ~debug, clear NCi; end
              if ~debug, clear NCso; end
            end  
            
            
            
            if debug, src2 = srco.*(1-NCs) + src.*NCs; end
            % ds('d2','',vx_vol,src/th,srco/th,srco2/th, NCs,160)

            
            
            % mix original and noise corrected image
            % (step-wise to limit full-size temporaries, same element operations)
            src2 = 1 - NCs; src2 = srco .* src2; src2 = src2 + src .* NCs; 
            NCstr(NCstri) = -cat_stat_nanmean(NCs(:)); 
            if ~debug, clear NCs; end
            
        elseif NCstr(NCstri)==1
        % no adaptation (original filter)
            src2   = src; 
        
        elseif NCstr(NCstri)>0
        % simple global denoising

            NCstr(NCstri) = min(1,max(0,NCstr(NCstri)));
            
            % mix original and noise corrected image
            src2   = srco*(1-NCstr(NCstri)) + src*NCstr(NCstri); 
            
        else
        % no denoising ... nothing to do
            src2 = src; 
            
        end

        
        %% add noise
        if job.addnoise && NCstrr==0 % only add noise on original resolution 
          % Small adaptation for inhomogeneity to avoid too much noise in
          % regions with low signal intensity.
          sth  = cat_vol_smooth3X(log10(2 + 8*src/th),4/mean(vx_vol)) * th; 
          
          % Correction only of regions with less noise and with (src~=0) to 
          % avoid adding of noise in skull-stripped data. This may lead to
          % problems with the skull-stripping detection in cat_run_job!
          % Also important in case of ADNI.
          src2 = src2 + max( 0 , min(1 , cat_vol_smooth3X( ...
                 ( job.addnoise.*sth/100 ) - abs(srco - src) , 4/mean(vx_vol) ) ./ ( job.addnoise.*sth/100 ) )) .* ...
                 ( src~=0 ) .* ... save skull-stripping / defacing regions
                 (randn(size(src)) * job.addnoise.*sth/100);
          if ~debug, clear sth; end
        end
        if isscalar(NCstr) && ~debug, clear src srco; end
        
        % rescue zero-values (i.e. for skull-stripped data)
        src2(ind_zero) = 0;  
        
        
        %% restore NAN and INF
        if exist('nanmsk','var'), src2(nanmsk) = nan; end
        if exist('infmsk','var'), src2(infmsk==-1) = -inf; src2(infmsk==1) = inf; end
        if job.verb>1 && (nargin>3 || NCstrr>0), cat_io_cprintf('g5',sprintf('  %5.0fs\n',etime(clock,stime))); end
        if isimg, src2 = src2(:,:,2); end
          
        if nargin==4
          return; 
        end
        
        %% use only float precision
        Vo(i).fname   = fullfile(pth,[job.prefix nm job.suffix '.nii']);
        Vo(i).descrip = sprintf('%s SANLM filtered (NCstr=%-4.2f > %0.2f)',...
          V(i).descrip,job.NCstr(NCstri),abs(NCstr(NCstri)) + NCstrr);
        % don't change datatype high-dimensional data
        if ~isfield(job,'data1sz4') || job.data1sz4(i)==1, Vo(i).dt(1) = 16; end % default - changes later if required 
        if exist(Vo(i).fname,'file') && all(Vo(i).n==[1 1]); delete(Vo(i).fname); end
        spm_write_vol(Vo(i), src2);
        spm_progress_bar('Set',i);
        
        
        
        %% if single should be not used, the image has to be converted ... 
        if job.spm_type~=16
          ctype.data   = Vo(i).fname; 
          
          if job.spm_type
            ctype.ctype  = job.spm_type; 
          else
            ctype.ctype  = V(i).dt(1); 
          end
          ctype.range  = 99.99;
          ctype.prefix = ''; 
          cat_io_volctype(ctype);
        end
        
        
        
        %% display result and link images for comparison
        if job.verb
            % I am not sure if this is intuitive. Maybe someone will think
            % that red means failed filtering ...
            %   green > low filtering 
            %   red   > strong filtering
            if cat_get_defaults('extopts.expertgui') % NCstr(NCstri)<0 || isinf(NCstr(NCstri))
                fprintf('  NCstr = '); 
                cat_io_cprintf( color( ( ( abs(NCstr(NCstri)) ) * 6 )) , ...
                  sprintf('%- 5.2f > %4.2f', job.NCstr(NCstri) , abs(NCstr(NCstri)) ));
                if NCstrr
                  cat_io_cprintf( color( ( ( abs(NCstrr) ) * 6 )) , ...
                      sprintf(' (R0: %4.2f)', abs(NCstrr) ));
                end
                cat_io_cprintf( [0 0 0] , ', '); % restore default color! 
            end
            
            % create some further parameter output for experts
            FNs = {'filtername'};
            FNf = {'NCstr'};
            if cat_get_defaults('extopts.expertgui')
              FNi = {'rician','intlim','outlier','addnoise','red','fred','iter','iterm'};
            else
              FNi = {};
            end
            parastr = ['''name = ' job.prefix '*' job.suffix ''';' ];
            for fni = 1:numel(FNs) 
              parastr = [parastr sprintf('''%s = %s''; ', FNs{fni}, job.(FNs{fni}))];  %#ok<AGROW>
            end
            for fni = 1:numel(FNf) 
              parastr = [parastr sprintf('''%s = %0.2f''; ', FNf{fni}, job.(FNf{fni}))];  %#ok<AGROW>
            end
            for fni = 1:numel(FNi) 
              parastr = [parastr sprintf('''%s = %d''; ', FNi{fni}, job.(FNi{fni}))];  %#ok<AGROW>
            end
            
            %% spm_orthview preview
            %  This is a long string but it loads the original and the filtered
            %  image for comparison (with  parameter settings)
            fprintf('%5.0fs, Output %s\n',etime(clock,stimef),...
              spm_file( [Vo(i).fname , sprintf(',%d',max(Vo(i).n)) ] ,'link',sprintf(...
              ['spm_figure(''Clear'',spm_figure(''GetWin'',''Graphics'')); ' ...
               'spm_orthviews(''Reset''); ' ... remove old settings
               'ax = axes; set(ax,''Position'',[0 0 1 1]); axis off; hd = text(ax,0.01,0.99,''File: ' job.data{i} '''); ' ...
               'ho = spm_orthviews(''Image'',''%s'' ,[0 0.51 1 0.49]); ',... top image
               'hf = spm_orthviews(''Image'',''%%s'',[0 0.01 1 0.49]);', ... bottom image
               'spm_orthviews(''Caption'', ho, ''original''); ', ... caption top image
               'spm_orthviews(''Caption'', hf, {{''filtered'';'' '';' , ... caption bottom image
               parastr '}}); ', ... % the parameters
               'spm_orthviews(''AddContext'',ho); spm_orthviews(''AddContext'',hf); ', ... % add menu
               'spm_orthviews(''Zoom'',40);', ... % zoom in
              ],[V(i).fname , sprintf(',%d',max(V(i).n)) ] )));
        end
        
        
    end
end


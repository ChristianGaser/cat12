function cat_main_reportfig2(Ym,Yp0,Yl1,Psurf,job,qa,res,str)
% ______________________________________________________________________
%
% CAT report (low-memory version without OpenGL and Java requirements).
% Same layout as cat_main_reportfig (report.type 2), but all panels are
% created as RGB images by own CPU functions:
%  * slices of the original image and of the segmentation are sampled
%    in the affine display space (no spm_orthviews, no global variables)
%  * surfaces are rasterized by a simple z-buffer renderer (no OpenGL)
%  * the page is written directly as JPG (own bitmap font of Helvetica,
%    cat_main_reportfig2_font.mat) and as small PDF (vector text in
%    Helvetica, JPEG images), i.e. no figure, OpenGL, or Java is used
% Longitudinal reports (res.long) still use cat_main_reportfig.
% Selected by cat.extopts.report.renderer = 3 (see cat_defaults).
%
%   cat_main_reportfig2(Ym,Yp0,Yl1,Psurf,job,qa,res,str)
%   cat_main_reportfig2('error',job,qa,subj,S)  % error report (cat_io_report)
%
%   Ym, Yp0, Yl1 .. intensity normalized image, label map, atlas map
%   Psurf        .. surface structure (Pcentral, Pthick)
%   job, qa, res .. CAT structures
%   str          .. text structure of cat_main_reportstr
%   subj         .. subject index (error report)
%   S            .. structure of cat_io_report with the original image VT0,
%                   the parameter (str) and image text (str2), and the
%                   errors of the report creation (errtxt)
%
%   See also cat_main_reportfig, cat_main_reportstr.
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

  if ischar(Ym) && strcmp(Ym,'error'), errorreport(Yp0,Yl1,Psurf,job); return; end
  if isfield(res,'long') || isempty(Yp0) || ~isfield(res,'image0') || isempty(fieldnames(res.image0(1)))
    cat_main_reportfig(Ym,Yp0,Yl1,Psurf,job,qa,res,str);
    return
  end

  % settings
  def.extopts.report.color  = cat_get_defaults('extopts.report.color');
  def.extopts.expertgui     = cat_get_defaults('extopts.expertgui');
  def.extopts.WMHC          = cat_get_defaults('extopts.WMHC');
  def.extopts.LAB           = cat_get_defaults('extopts.LAB');
  def.extopts.gcutstr       = cat_get_defaults('extopts.gcutstr');
  def.extopts.species       = 'human';
  def.extopts.inv_weighting = 0;
  def.extopts.print         = 2;
  job = cat_io_checkinopt(job,def);

  bg = job.extopts.report.color;
  if isempty(bg), bg = [1 1 1]; elseif isscalar(bg), bg = bg * [1 1 1]; end
  if     any(bg < 0.4 ), fc = [1 1 1]; cm = 'BCGWHn';
  elseif any(bg < 0.95), fc = [0 0 0]; cm = 'BCGWHg';
  else,                  fc = [0 0 0]; cm = 'BCGWHw';
  end
  fs   = 6.5;                     % base font size (pt)
  cmap3 = jet(128);               % thickness colormap
  E    = struct('type',{},'pos',{},'data',{},'fs',{},'bold',{},'col',{},'ha',{},'tex',{}); % page elements

  % output files (as cat_main_reportfig)
  VT0 = res.image0(1);
  [pth,nam,ee] = spm_fileparts(VT0.fname);
  nam = [nam cat_io_strrep(ee,{'.nii.gz','.nii'},'')];
  if isfield(res,'spmpp'), nam = ['c1' nam]; end
  if isfield(job,'BIDS') && isfield(job,'subj'), reportdir = job.BIDS(job.subj).reportdir; else, reportdir = pth; end
  Ppdf = spm_file(fullfile(reportdir,[nam,ee]),'prefix','catreport_' ,'ext','pdf');
  Pjpg = spm_file(fullfile(reportdir,[nam,ee]),'prefix','catreportj_','ext','jpg');
  if ~exist(reportdir,'dir'), mkdir(reportdir); end


  %% text block (positions of the old axes [0.01 0.75 0.98 0.24])
  tp = @(x,y) [0.01 + 0.98*x, 0.75 + 0.24*y];
  if isfield(res,'spmpp') && res.spmpp, hstr = '\color[rgb]{0 0 1}SPM-'; else, hstr = 'CAT-'; end
  hstr = sprintf('%sSegmentation: \\color[rgb]{%g %g %g}%s',hstr,fc,...
    strrep(strrep(spm_str_manip(VT0.fname,'k80d'),'\','\\'),'_','\_'));
  E = addtxt(E,tp(0,0.99),hstr,fs+1.5,1,fc,'left',1);
  if mean(fc) > 0.5, str = brighttex(str); end
  for i = 1:numel(str{1})
    E = addtxt(E,tp(0.01,0.98-0.05*i),str{1}(i).name ,fs,0,fc,'left',0);
    E = addtxt(E,tp(0.51,0.98-0.05*i),str{1}(i).value,fs,0,fc,'left',1);
  end
  for j = 2:3
    for i = 1:numel(str{j})
      E = addtxt(E,tp(0.01 + 0.50*(j==3),0.50-0.05*i),str{j}(i).name ,fs,0,fc,'left',1);
      E = addtxt(E,tp(0.33 + 0.37*(j==3),0.50-0.05*i),str{j}(i).value,fs,0,fc,'left',1);
    end
  end


  %% volume panels: original image (left) and segmentation (right)
  if isfield(res,'Affine'), dispmat = res.Affine; else, dispmat = eye(4); end
  vw = slicegrid([-100 -138 -112; 100 102 118],[-25 0 0],0.5);  % display box (mm), cursor (mm), resolution (mm)
  VT = res.image(1);

  % original image (from file, otherwise the internal image)
  try, Vo = spm_vol(VT0.fname); Vo = Vo(1); So = slicesample(Vo,Vo.mat,dispmat,vw,1);
  catch, So = slicesample(Ym,VT.mat,dispmat,vw,1);
  end
  Sp = slicesample(Yp0,VT.mat,dispmat,vw,1);
  so = [So{1}(:); So{2}(:); So{3}(:)];
  sp = [Sp{1}(:); Sp{2}(:); Sp{3}(:)];
  if job.extopts.inv_weighting
    Tth  = [cat_stat_kmeans(so(sp>0.5 & sp<1.5),2,0), cat_stat_kmeans(so(sp>1.5 & sp<2.5),5,0), ...
            cat_stat_kmeans(so(sp>2.5 & sp<3.5),2,0)];
    WMth = min(max(Tth),median(Tth)*2); wstr = 'PD/T2';
  else
    WMth = cat_stat_kmeans(so(sp>2.8 & sp<3.2),2,0); wstr = 'T1';
  end
  WMth = max(WMth); if isnan(WMth) || WMth<=0, WMth = max(so)/2; end
  clear so sp Sp;
  cmapo = cat_io_colormaps([cm 'ov'],60);
  for vi = 1:3, So{vi} = ind2rgb8( 1 + round( 59 * max(0,min(1,So{vi} / (WMth*2))) ), cmapo); end

  % segmentation (label index volume, only in a thin slab around each slice)
  st   = max(1,ceil( (numel(Yp0)/2.5e5)^(1/3) )); % subsampling (kmeans is memory intensive)
  Ys   = Ym(1:st:end,1:st:end,1:st:end); Ys = Ys(Yp0(1:st:end,1:st:end,1:st:end)==0);
  BGth = cat_stat_kmeans(Ys,5); clear Ys;
  for vi = 1:3
    bx = slabbox(vw(vi),VT.mat,dispmat,size(Yp0),4);
    if any(cellfun('isempty',bx)), Sp{vi} = ones(vw(vi).sz); continue; end
    if isempty(Yl1), Yl1s = []; else, Yl1s = Yl1(bx{:}); end
    [Vp,cmapp0,ytp0,ylp0] = p0overlay(Ym(bx{:}),Yp0(bx{:}),Yl1s,job,qa,BGth);
    Sp(vi) = slicesample(Vp,VT.mat * spm_matrix([bx{1}(1) bx{2}(1) bx{3}(1)] - 1),dispmat,vw(vi),0);
  end
  clear Vp Yl1s;
  for vi = 1:3, Sp{vi} = ind2rgb8( max(1,Sp{vi}), cmapp0); end
  for vi = 1:3, So{vi} = cursor(So{vi},vw(vi)); Sp{vi} = cursor(Sp{vi},vw(vi)); end

  % contours: TPM hull (original only) and white/pial surfaces (both)
  ov_hull = 0;
  try
    Phull = cat_surf_create_TPM_hull_surface(res.tpm, job.extopts.species, ...
      max(0,min( job.extopts.gcutstr , ~isfield(res,'spmpp') && ~(isfield(res,'spmpp') && res.spmpp) )>0 ));
    H = gifti(Phull); H = struct('V',double(H.vertices),'F',double(H.faces)); % hull is in display (TPM) space
    if strcmp(cm,'gray'), hc = [1 0 0]; elseif any(bg < 0.4), hc = [1 1 1]; else, hc = [0 0 1]; end
    for vi = 1:3, So{vi} = drawcut(So{vi},H.V,H.F,vw(vi),hc,1); end
    ov_hull = 1;
  end
  CS = readsurfs(Psurf);
  for si = 1:numel(CS)
    for wp = [-0.5 0.5] % white and pial surface by the central surface and thickness
      V = CS(si).V + wp * CS(si).N .* CS(si).T;
      V = [V ones(size(V,1),1)] * dispmat(1:3,:)';
      for vi = 1:3
        So{vi} = drawcut(So{vi},V,CS(si).F,vw(vi),[0 0 0],0);
        Sp{vi} = drawcut(Sp{vi},V,CS(si).F,vw(vi),[0 0 0],0);
      end
    end
  end
  clear V;

  % page positions, colorbars and legends
  cmapo = flipud(cmapo); cmapp0 = flipud(cmapp0);
  panel = {[0.008 0.375 0.486 0.35], So, cmapo  , [1 30 60]/60, {'BG','~WM','Vessels/Head'}, ['*.nii (Original ' wstr ')'];
           [0.506 0.375 0.486 0.35], Sp, cmapp0, ytp0/60     , ylp0                         , 'p0*.nii (Segmentation)'};
  for p = 1:2
    vpos = panelpos(panel{p,1},vw);
    for vi = 1:3, E = addimg(E,vpos{vi},panel{p,2}{vi},1); end
    x = vpos{2}(1); y = vpos{3}(2);
    E = addtxt(E,[vpos{2}(1)+vpos{2}(3)/2, vpos{2}(2)-0.012],panel{p,6},fs,1,fc,'center',0);
    E = addimg(E,[x y 0.01 0.12],ind2rgb8(repmat((1:size(panel{p,3},1))',1,2),panel{p,3}),1);
    for li = 1:numel(panel{p,5})
      E = addtxt(E,[x + 0.013, y + 0.12*panel{p,4}(li)],panel{p,5}{li},fs-1,0,fc,'left',1);
    end
    ly = vpos{2}(2) - 0.030;
    if p==1 && ov_hull
      E = addimg(E,[x ly-0.002 0.017 0.004],legline(hc,bg,1),0);
      E = addtxt(E,[x + 0.02, ly],'Brain/skull TPM overlay',fs-1,0,fc,'left',0); ly = ly - 0.012;
    end
    if ~isempty(CS)
      E = addimg(E,[x ly-0.002 0.017 0.004],legline([0 0 0],bg,0),0);
      E = addtxt(E,[x + 0.02, ly],'white/pial',fs-1,0,fc,'left',0);
    end
  end
  clear So Sp;


  %% surfaces: thickness on the central surfaces (as report.type 2)
  if job.extopts.print > 1 && numel(CS) == 2
    imat  = spm_imatrix(dispmat);
    Rigid = spm_matrix([imat(1:6) ones(1,3)*mean(imat(7:9)) 0 0 0]);
    for si = 1:2
      CS(si).V = [CS(si).V ones(size(CS(si).V,1),1)] * Rigid(1:3,:)';
      CS(si).N = CS(si).N * Rigid(1:3,1:3)'; CS(si).N = CS(si).N ./ max(eps,sqrt(sum(CS(si).N.^2,2)));
    end
    B   = struct('V',[CS(1).V; CS(2).V],'F',[CS(1).F; CS(2).F + size(CS(1).V,1)],'N',[CS(1).N; CS(2).N],'T',[CS(1).T; CS(2).T],'D',[CS(1).D; CS(2).D]);
    sv  = { B, 't', [0.34 0.07 0.32 0.27]; CS(1), 'l', [0.02 0.18 0.30 0.17]; CS(2), 'r', [0.68 0.18 0.30 0.17];
            CS(1), 'r', [0.02 0.01 0.30 0.17]; CS(2), 'l', [0.68 0.01 0.30 0.17]};
    for i = 1:size(sv,1)
      boxpx = round(sv{i,3}(3:4) .* [210 297] / 25.4 * 300); % 300 dpi
      I     = rendersurf(sv{i,1},sv{i,2},boxpx,bg,[0 6],cmap3);
      E     = addimg(E,fitbox(sv{i,3},size(I)),I,0);
    end
    clear I sv;

    % thickness histogram, colorbar and boxplot
    T = B.T(isfinite(B.T)); clear B;
    if isempty(T), T = 0; end
    [Ih,Ic] = thickhist(T,[0 6],cmap3,fc,bg,round([0.28*210 0.030*297; 0.28*210 0.007*297] / 25.4 * 300));
    E = addimg(E,[0.36 0.0245 0.28 0.030],Ih,0);
    E = addimg(E,[0.36 0.0180 0.28 0.007],Ic,1);
    for ti = 0:6
      E = addtxt(E,[0.36 + 0.28*ti/6 + 0.006*(ti==6), 0.011],[num2str(ti) repmat(' mm',1,ti==6)],fs-1,0,fc,'center',0);
    end
  end
  clear CS;


  %% write page (JPG by the own canvas, PDF with vector text and JPEG images; no figure/Java required)
  writepage(E,bg,Ppdf,Pjpg);

  % show the report in the SPM graphics window (interactive use only)
  fg = spm_figure('FindWin','Graphics');
  if ~isempty(fg) && strcmp(get(fg,'Visible'),'on')
    try
      spm_figure('Clear',fg);
      ax = axes('Parent',fg,'Position',[0 0 1 1]); image(ax,imread(Pjpg)); axis(ax,'image','off');
    end
  end
  fprintf('  %s\n',Ppdf);
end
%==========================================================================
function errorreport(job,qa,subj,S)
%errorreport. CAT error report (called by cat_io_report): parameters, error
%  messages, image parameters, the original image in world space (with the
%  TPM hull by the Affine), the segmented or partially processed image,
%  intensity histograms, and the thickness (if available) of the last 10 h.
  global cat_err_res
  bg  = [1 1 1]; fc = [0 0 0]; fs = 6.5; red = [0.8 0 0]; cmap3 = jet(128);
  E   = struct('type',{},'pos',{},'data',{},'fs',{},'bold',{},'col',{},'ha',{},'tex',{});
  BP  = @(d,pre,ext) cat_io_BIDS(job.data{subj},job,d,'prefix',pre,'ext',ext);
  rec = @(P) exist(P,'file') && (now - getfield(dir(P),'datenum')) * 24 < 10; %#ok<GFLD> (outputs of this run)
  VT0 = S.VT0;
  Affine = eye(4);
  if isfield(cat_err_res,'obj') && isfield(cat_err_res.obj,'Affine'), Affine = cat_err_res.obj.Affine;
  elseif isfield(cat_err_res,'res') && isfield(cat_err_res.res,'Affine'), Affine = cat_err_res.res.Affine; end

  % text: parameters, errors (red), and image parameters
  tp = @(x,y) [0.01 + 0.98*x, 0.75 + 0.24*y];
  E  = addtxt(E,tp(0,0.99),sprintf('\\color[rgb]{0.8 0 0}CAT-Segmentation error: \\color[rgb]{0 0 0}%s',...
    strrep(strrep(spm_str_manip(VT0.fname,'k80d'),'\','\\'),'_','\_')),fs+1.5,1,fc,'left',1);
  for i = 1:numel(S.str)
    E = addtxt(E,tp(0.01,0.98-0.05*i),strtrim(S.str(i).name) ,fs,0,fc,'left',0);
    E = addtxt(E,tp(0.51,0.98-0.05*i),strtrim(S.str(i).value),fs,0,fc,'left',1);
  end
  E  = addtxt(E,tp(0.01,0.50-0.042),'\bfCAT preprocessing error:',fs,0,fc,'left',1);
  el = strtrim(strsplit(strjoin(cellstr(qa.error(:))',''),newline))'; el(cellfun('isempty',el)) = [];
  if ~isempty(S.errtxt), el = [el; strcat('cat_io_report: ',S.errtxt(:,2))]; end
  if numel(el) > 11, el = [el(1:10); {'...'}]; end
  for i = 1:numel(el)
    if numel(el{i}) > 95, el{i} = [el{i}(1:92) '...']; end
    E = addtxt(E,tp(0.01,0.50-0.042*(i+1)),el{i},fs-0.5,0,red,'left',0);
  end
  for i = 1:numel(S.str2)
    E = addtxt(E,tp(0.51,0.50-0.042*i),strtrim(S.str2(i).name) ,fs-0.5,0,fc,'left',1);
    E = addtxt(E,tp(0.75,0.50-0.042*i),strtrim(S.str2(i).value),fs-0.5,0,fc,'left',1);
  end

  % slices in world space (field of view of the original image)
  [i,j,k] = ndgrid([1 VT0.dim(1)],[1 VT0.dim(2)],[1 VT0.dim(3)]);
  X  = VT0.mat * [i(:) j(:) k(:) ones(8,1)]'; bb = [min(X(1:3,:),[],2) max(X(1:3,:),[],2)]';
  vw = slicegrid(bb,min(max([0 0 0],bb(1,:)),bb(2,:)),max(0.5,max(diff(bb))/450));
  So = slicesample(VT0,VT0.mat,eye(4),vw,1);

  % segmentation or partially processed image of this run
  Pp0 = BP('mridir','p0','.nii'); Pm = BP('mridir','m','.nii'); Pn = BP('mridir','n','.nii'); Sp = {};
  if rec(Pp0)
    V = spm_vol(Pp0); Sp = slicesample(V,V.mat,eye(4),vw,1); ptxt = 'p0*.nii (Segmentation)';
  elseif isfield(cat_err_res,'init') && isfield(cat_err_res.init,'Yp0') && exist(Pn,'file')
    V = spm_vol(Pn); Yp0 = single(cat_vol_resize(cat_err_res.init.Yp0,'dereduceBrain',cat_err_res.init.BB));
    % uint8 versions: cat_main* stores (cls1*2+cls2*3+cls3)/5 (WM = 153), the AMAP and
    % SPM-update functions Yp0/3*255 (WM = 255)
    if isa(cat_err_res.init.Yp0,'uint8'), Yp0 = Yp0 / 255 * (3 + 2*(max(cat_err_res.init.Yp0(:)) < 230)); end
    Sp = slicesample(Yp0,V.mat,eye(4),vw,1); clear Yp0; ptxt = 'p0 (initial segmentation)';
  else
    for P = {Pm,Pn}
      if rec(P{1}), V = spm_vol(P{1}); Sp = slicesample(V,V.mat,eye(4),vw,1); [~,ff] = spm_fileparts(P{1}); ptxt = [ff(1) '*.nii (part. processed)']; break; end
    end
  end
  isp0 = ~isempty(Sp) && ptxt(1) == 'p';

  % intensity windows (WM by the segmentation if available)
  q  = @(x,p) x(max(1,min(numel(x),round(p*numel(x)))));
  so = sort([So{1}(:); So{2}(:); So{3}(:)]); lo = q(so,0.02); WM = q(so,0.95);
  if isp0
    sp = [Sp{1}(:); Sp{2}(:); Sp{3}(:)]; so = [So{1}(:); So{2}(:); So{3}(:)];
    if sum(sp > 2.8 & sp < 3.2) > 100, WM = median(so(sp > 2.8 & sp < 3.2)); end
  end
  if WM <= lo, WM = lo + 1; end
  cmapo = cat_io_colormaps('BCGWHwov',60); win{1} = [lo lo + 2*(WM-lo)];
  for vi = 1:3, So{vi} = ind2rgb8(1 + round(59 * max(0,min(1,(So{vi} - win{1}(1)) / diff(win{1})))),cmapo); end
  if ~isempty(Sp)
    if isp0, cmapp = gray(60); win{2} = [0 4];
    else, sp = sort([Sp{1}(:); Sp{2}(:); Sp{3}(:)]); cmapp = cmapo; win{2} = [q(sp,0.02), q(sp,0.02) + 2*(q(sp,0.95) - q(sp,0.02))];
    end
    for vi = 1:3, Sp{vi} = ind2rgb8(1 + round(59 * max(0,min(1,(Sp{vi} - win{2}(1)) / diff(win{2})))),cmapp); end
  end

  % TPM hull by the Affine (shows registration problems)
  ov_hull = 0;
  try
    H = gifti(cat_surf_create_TPM_hull_surface(job.opts.tpm));
    V = [double(H.vertices) ones(size(H.vertices,1),1)] / Affine'; % TPM to world space
    for vi = 1:3, So{vi} = drawcut(So{vi},V(:,1:3),double(H.faces),vw(vi),[0 0 1],1); end
    ov_hull = 1;
  end
  for vi = 1:3, So{vi} = cursor(So{vi},vw(vi)); if ~isempty(Sp), Sp{vi} = cursor(Sp{vi},vw(vi)); end; end

  % page elements of the volumes
  panel = {[0.008 0.375 0.486 0.35], So, flipud(cmapo), [1 30 60]/60, {'BG','~WM','Vessels/Head'}, '*.nii (Original, world space)'};
  if ~isempty(Sp)
    if isp0, panel(2,:) = {[0.506 0.375 0.486 0.35], Sp, flipud(cmapp), [0 1 2 3]/4, {'BG','CSF','GM','WM'}, ptxt};
    else,    panel(2,:) = {[0.506 0.375 0.486 0.35], Sp, flipud(cmapp), [1 30 60]/60, {'BG','~WM',''}, ptxt};
    end
  end
  for p = 1:size(panel,1)
    vpos = panelpos(panel{p,1},vw);
    for vi = 1:3, E = addimg(E,vpos{vi},panel{p,2}{vi},1); end
    x = vpos{2}(1); y = vpos{3}(2);
    E = addtxt(E,[vpos{2}(1)+vpos{2}(3)/2, vpos{2}(2)-0.012],panel{p,6},fs,1,fc,'center',0);
    E = addimg(E,[x y 0.01 0.12],ind2rgb8(repmat((1:size(panel{p,3},1))',1,2),panel{p,3}),1);
    for li = 1:numel(panel{p,5})
      E = addtxt(E,[x + 0.013, y + 0.12*panel{p,4}(li)],panel{p,5}{li},fs-1,0,fc,'left',0);
    end
    if p == 1 && ov_hull
      E = addimg(E,[x vpos{2}(2)-0.032 0.017 0.004],legline([0 0 1],bg,1),0);
      E = addtxt(E,[x + 0.02, vpos{2}(2)-0.030],'Brain/skull TPM overlay (Affine)',fs-1,0,fc,'left',0);
    end
  end

  % intensity histograms (with the colors of the slices)
  Y = single(VT0.private.dat(1:2:end,1:2:end,1:2:end,1)); hs = round([0.40*210 0.10*297] / 25.4 * 300);
  E = addimg(E,[0.05 0.19 0.40 0.10],histimg(Y(:),win{1},cmapo,fc,bg,hs),0); clear Y;
  E = addtxt(E,[0.25 0.30],'Intensity histogram (original)',fs,1,fc,'center',0);
  E = addtxt(E,[0.05 0.182],sprintf('%0.4g',win{1}(1)),fs-1,0,fc,'center',0);
  E = addtxt(E,[0.25 0.182],sprintf('%0.4g (~WM)',WM),fs-1,0,fc,'center',0);
  E = addtxt(E,[0.45 0.182],sprintf('%0.4g',win{1}(2)),fs-1,0,fc,'center',0);
  if ~isempty(Sp) && ~(isp0 && ~rec(Pp0))
    if isp0, V = spm_vol(Pp0); else, V = spm_vol(BP('mridir',lower(ptxt(1)),'.nii')); end
    Y = single(V.private.dat(1:2:end,1:2:end,1:2:end,1));
    E = addimg(E,[0.55 0.19 0.40 0.10],histimg(Y(:),win{2},cmapp,fc,bg,hs),0); clear Y;
    E = addtxt(E,[0.75 0.30],['Histogram (' strtok(ptxt) ')'],fs,1,fc,'center',0);
    if isp0
      lab = {'BG','CSF','GM','WM'};
      for ti = 0:3, E = addtxt(E,[0.55 + 0.10*ti, 0.182],lab{ti+1},fs-1,0,fc,'center',0); end
    else
      E = addtxt(E,[0.55 0.182],sprintf('%0.4g',win{2}(1)),fs-1,0,fc,'center',0);
      E = addtxt(E,[0.95 0.182],sprintf('%0.4g',win{2}(2)),fs-1,0,fc,'center',0);
    end
  end

  % cortical thickness (top view, if surfaces of this run exist)
  Ps = struct('Pcentral',{BP('surfdir','lh.central.','.gii'),BP('surfdir','rh.central.','.gii')}, ...
              'Pthick',{BP('surfdir','lh.thickness.',''),BP('surfdir','rh.thickness.','')});
  if all(cellfun(rec,[{Ps.Pcentral} {Ps.Pthick}]))
    CS = readsurfs(Ps);
    if numel(CS) == 2
      imat = spm_imatrix(Affine); Rigid = spm_matrix([imat(1:6) 1 1 1 0 0 0]);
      B = struct('V',[CS(1).V; CS(2).V],'F',[CS(1).F; CS(2).F + size(CS(1).V,1)],'N',[CS(1).N; CS(2).N],'T',[CS(1).T; CS(2).T],'D',[CS(1).D; CS(2).D]);
      B.V = [B.V ones(size(B.V,1),1)] * Rigid(1:3,:)'; B.N = B.N * Rigid(1:3,1:3)'; clear CS;
      I = rendersurf(B,'t',round([0.30 0.15] .* [210 297] / 25.4 * 300),bg,[0 6],cmap3);
      E = addimg(E,fitbox([0.35 0.025 0.30 0.15],size(I)),I,0);
      [~,Ic] = thickhist(B.T(isfinite(B.T)),[0 6],cmap3,fc,bg,round([0.28*210 0.03*297; 0.28*210 0.005*297] / 25.4 * 300));
      E = addimg(E,[0.36 0.015 0.28 0.005],Ic,1);
      for ti = 0:6, E = addtxt(E,[0.36 + 0.28*ti/6 + 0.006*(ti==6), 0.008],[num2str(ti) repmat(' mm',1,ti==6)],fs-1,0,fc,'center',0); end
    end
  end

  Ppdf = BP('reportdir','catreport_','pdf'); Pjpg = BP('reportdir','catreport_','jpg');
  writepage(E,bg,Ppdf,Pjpg);
  fprintf('Print error report to: \n  %s\n',Ppdf);
end
%==========================================================================
function I = histimg(v,xl,cmap,fc,bg,sz)
%histimg. Histogram image of the values v in the range xl with the bars
%  colored by cmap (scaled by the bins above 10% of the range, i.e. without
%  the background peak).
  nb = 120; v = v(isfinite(v)); b = floor((v - xl(1)) / diff(xl) * nb) + 1; b = b(b >= 1 & b <= nb);
  d  = accumarray(b(:),1,[nb 1])'; d = min(1,d / max([eps d(round(nb*0.1):end)]) * 0.75);
  W  = sz(1); H = sz(2); I = repmat(reshape(bg,1,1,3),H,W);
  for bi = 1:nb
    c = max(1,round((bi-1)*W/nb)+1):round(bi*W/nb); r = max(1,round(H*(1-d(bi)))):H;
    if d(bi) < 0.003, continue; end
    for k = 1:3, I(r,c,k) = cmap(max(1,round(bi*size(cmap,1)/nb)),k); I(r(1),c,k) = fc(k); end
  end
  for k = 1:3, I(H,:,k) = fc(k); end
  I = uint8(255 * I);
end
%==========================================================================
function writepage(E,bg,Ppdf,Pjpg)
%writepage. Write the page elements as JPG (canvas) and PDF.
  F = load(fullfile(fileparts(mfilename('fullpath')),'cat_main_reportfig2_font.mat')); F = F.font;
  imwrite(canvas(E,bg,300,F),Pjpg,'Quality',90);
  writepdf(E,bg,F,Ppdf);
end
%==========================================================================
function E = addtxt(E,xy,s,fs,bold,col,ha,tex)
  E(end+1) = struct('type','txt','pos',xy,'data',s,'fs',fs,'bold',bold,'col',col,'ha',ha,'tex',tex);
end
%==========================================================================
function E = addimg(E,pos,I,box)
  E(end+1) = struct('type','img','pos',pos,'data',I,'fs',0,'bold',box,'col',[],'ha','','tex',0);
end
%==========================================================================
function I = ind2rgb8(X,cmap)
%ind2rgb8. Indexed image to uint8 RGB image.
  X = max(1,min(size(cmap,1),round(double(X))));
  I = reshape(uint8(255 * cmap(X(:),:)),[size(X) 3]);
end
%==========================================================================
function str = brighttex(str)
%brighttex. Brighter (blue) and white (black) tex colors for dark backgrounds.
  for j = 1:numel(str)
    for i = 1:numel(str{j})
      s = str{j}(i).value;
      [tok,b,e] = regexp(s,'\\color\[rgb\]\{([^}]*)\}','tokens','start','end');
      for ci = numel(b):-1:1
        c = sscanf(tok{ci}{1},'%f')';
        if numel(c)~=3, continue; end
        if all(c <= [0.1 0.5 1]) && c(3)>0, r = sprintf('\\bf\\color[rgb]{%0.2f %0.2f %0.2f}',min(1,[0.1 0.7 1] + c));
        elseif mean(c) < 0.1,                r = '\color[rgb]{1 1 1}';
        else,                                continue
        end
        s = [s(1:b(ci)-1) r s(e(ci)+1:end)];
      end
      str{j}(i).value = s;
    end
  end
end
%==========================================================================
function vw = slicegrid(bb,c0,vx)
%slicegrid. Coronal, sagittal, and axial slice definition in display space.
%  u/v .. image column/row dimension, s .. direction, o .. origin, cut ..
%  slice dimension (SPM orthviews orientation: left is left, anterior is
%  left in the sagittal view)
  def = [1 3 2 1 -1; 2 3 1 -1 -1; 1 2 3 1 -1]; % [u v cut su sv]
  for vi = 1:3
    d  = def(vi,:);
    vw(vi).u   = d(1); vw(vi).v = d(2); vw(vi).cut = d(3); vw(vi).s = d(4:5);
    vw(vi).o   = [bb(1 + (d(4)<0),d(1)), bb(1 + (d(5)<0),d(2))];
    vw(vi).val = c0(d(3)); vw(vi).c0 = c0; vw(vi).vx = vx;
    vw(vi).sz  = round(abs(diff(bb(:,d([2 1])))) / vx) + 1; % rows x cols
    vw(vi).mm  = abs(diff(bb(:,d([1 2]))));
  end
end
%==========================================================================
function bx = slabbox(vw,M,dispmat,sz,mg)
%slabbox. Voxel box of the volume (matrix M, size sz) around the slice of
%  view vw with a margin of mg voxels.
  r = mg * max(sqrt(sum(M(1:3,1:3).^2)));
  [u,v,c] = ndgrid([0 1],[0 1],[-1 1]);
  X = ones(4,8);
  X(vw.u,:)   = vw.o(1) + vw.s(1) * u(:)' * vw.mm(1);
  X(vw.v,:)   = vw.o(2) + vw.s(2) * v(:)' * vw.mm(2);
  X(vw.cut,:) = vw.val + c(:)' * r;
  X  = M \ (dispmat \ X);
  bx = cell(1,3);
  for d = 1:3, bx{d} = max(1,floor(min(X(d,:)))-mg) : min(sz(d),ceil(max(X(d,:)))+mg); end
end
%==========================================================================
function S = slicesample(Y,M,dispmat,vw,hold)
%slicesample. Sample volume Y (array or spm_vol) with voxel-to-world
%  matrix M on the display slices (hold 0 = nearest neighbor of arrays).
  S = cell(1,numel(vw));
  for vi = 1:numel(vw)
    [c,r] = meshgrid(1:vw(vi).sz(2),1:vw(vi).sz(1));
    X = zeros(4,numel(c)); X(4,:) = 1;
    X(vw(vi).u,:)   = vw(vi).o(1) + vw(vi).s(1) * (c(:)' - 1) * vw(vi).vx;
    X(vw(vi).v,:)   = vw(vi).o(2) + vw(vi).s(2) * (r(:)' - 1) * vw(vi).vx;
    X(vw(vi).cut,:) = vw(vi).val;
    X = M \ (dispmat \ X);
    if hold == 0 && isnumeric(Y)
      X = round(X(1:3,:)); sz = size(Y);
      ok = all(X >= 1,1) & X(1,:)<=sz(1) & X(2,:)<=sz(2) & X(3,:)<=sz(3);
      s  = zeros(1,size(X,2),'like',Y);
      s(ok) = Y( X(1,ok) + (X(2,ok)-1)*sz(1) + (X(3,ok)-1)*sz(1)*sz(2) );
    else
      s = spm_sample_vol(Y,X(1,:),X(2,:),X(3,:),hold);
    end
    S{vi} = double(reshape(s,vw(vi).sz));
  end
end
%==========================================================================
function [Vp,cmap,ytick,ylabel] = p0overlay(Ym,Yp0,Yl1,job,qa,BGth)
%p0overlay. Label index volume of the segmentation panel with head (blue),
%  brain tissues (gray), WMHs, ventricles, vessels, and local tissue
%  changes (red) as useoverlay = 2 in cat_main_reportfig.
  BCGWH = [0 0 0; 0.03 0.12 0.25; 0.05 0.18 0.40; cat_io_colormaps('blue',12)]; fx = 3;
  g29   = gray(39); g29([1:7 end-3:end],:) = [];
  if isfield(qa,'subjectmeasures') && isfield(qa.subjectmeasures,'vol_rel_WMH'), WMH = qa.subjectmeasures.vol_rel_WMH; else, WMH = 0; end
  if job.extopts.WMHC == 1
    if WMH > 0, wmhc9 = cat_io_colormaps('magentadk',9); else, wmhc9 = flipud(gray(20)); wmhc9 = wmhc9(2:10,:); end
  else
    wmhc9 = cat_io_colormaps('orange',9);
  end
  if job.extopts.expertgui > 1, vent3 = [0.3 0.3 0.5] .* [1;2;3]; else, vent3 = repmat([0.8 0 0],3,1); end
  if job.extopts.inv_weighting, bv3 = [0.4 0.4 0.4; 0.5 0.5 0.5; 0.6 0.6 0.6]; else, bv3 = [0.4 0.2 0.2; 0.6 0.2 0.2; 1 0 0]; end
  cmap = min(1,[BCGWH; g29; wmhc9; vent3; bv3]);
  v2i  = @(v) uint8( 1 + round( max(0,min(2,v)) / 2 * (size(cmap,1) - 1) ) );

  % head and brain tissues
  Vp   = zeros(size(Yp0),'uint8');
  for z = 1:size(Yp0,3) % slice-wise (memory)
    Yhd = Yp0(:,:,z) < 0.5;
    Vp(:,:,z) = v2i( min(0.49, (Ym(:,:,z) - BGth(1)) / (1 - BGth(1)) / fx) .* Yhd + (Yp0(:,:,z)/3 + 0.5) .* ~Yhd );
  end
  clear Yhd;

  % local tissue changes, WMHs, ventricles, and vessels (in the brain box)
  if ~isempty(Yl1)
    LAB = job.extopts.LAB; NS = @(Ys,s) Ys==s | Ys==s+1;
    Yb  = Yp0 > 0.5;
    bx  = cell(1,3);
    for d = 1:3, i = find( any(any( permute(Yb,[d setdiff(1:3,d)]) ,2),3) ); bx{d} = max(1,min(i)-3):min(size(Yb,d),max(i)+3); end
    clear Yb;
    Yp0c = Yp0(bx{:}); Ymc = Ym(bx{:}); Yl1c = Yl1(bx{:}); Vc = Vp(bx{:});
    D    = Ymc*3 - Yp0c; if job.extopts.inv_weighting, D = -D; end
    Ych  = (D > 0.4) & Yp0c < 1.25 & Yp0c > 0.5 & ~NS(Yl1c,LAB.VT);
    Ych  = smooth3( single( Ych & cat_vol_morph(abs(D) > 0.5,'d',2) ) ) > 0.5; clear D;
    Vc(Ych & Ymc <= 1.33/3) = v2i(58/30);
    Vc(Ych & Ymc >  1.33/3) = v2i(59/30);
    Vc(Ych & Ymc >  1.66/3) = v2i(60/30); clear Ych Ymc;
    if job.extopts.WMHC > 1 || WMH > 0, Vc(NS(Yl1c,LAB.HI)) = v2i(52/30); end
    if job.extopts.expertgui > 1
      Yv = NS(Yl1c,LAB.VT);
      Vc(Yv & Yp0c<1.5) = v2i(55/30); Vc(Yv & Yp0c>1.5) = v2i(56/30); Vc(Yv & Yp0c>2.5) = v2i(57/30);
    end
    Vc(NS(Yl1c,LAB.BV)) = v2i(60/30);
    Vp(bx{:}) = Vc;
  end

  % colorbar labels
  ytick  = [1 13.5 17.5 30 45 52 56 60];
  ylabel = {'BG','HD','CSF','GM','WM','WMHs','','Vessels/Dura->CSF'};
  if job.extopts.expertgui > 1, ylabel{7} = 'Ventricle'; end
  bigWMH = WMH > 0.01 || ( isfield(qa,'subjectmeasures') && isfield(qa.subjectmeasures,'vol_abs_WMH') && ...
           qa.subjectmeasures.vol_abs_WMH / qa.subjectmeasures.vol_abs_CGW(3) > 0.02 );
  if job.extopts.WMHC < 2,      wmhs = {'uncorrected WMHs=GM!','no/small WMHs'};
  elseif job.extopts.WMHC == 2, wmhs = {'WMHs->WM','no/small WMHs->WM'};
  else,                         wmhs = {'WMHs','no/small WMHs'};
  end
  if bigWMH, ylabel{6} = ['\color[rgb]{1,0,1}' wmhs{1}]; else, ylabel{6} = wmhs{2}; end
end
%==========================================================================
function I = drawcut(I,V,F,vw,col,dash)
%drawcut. Draw the intersection of the surface (V,F in display space) and
%  the slice plane of view vw into the RGB image I (incl. cursor lines).
  s  = V(:,vw.cut) - vw.val;
  sf = s(F);
  F  = F( any(sf<0,2) & any(sf>=0,2) ,:);  % faces crossing the plane
  if ~isempty(F)
    P = zeros(size(F,1),3,3); C = false(size(F,1),3); ed = [1 2; 2 3; 3 1];
    for k = 1:3
      a = F(:,ed(k,1)); b = F(:,ed(k,2));
      C(:,k)   = (s(a)<0) ~= (s(b)<0);
      t        = s(a) ./ (s(a) - s(b) + eps);
      P(:,:,k) = V(a,:) + (V(b,:) - V(a,:)) .* t;
    end
    i  = (1:size(F,1))';
    [~,k1] = max(C,[],2); C(sub2ind(size(C),i,k1)) = false; [~,k2] = max(C,[],2); % the two crossing edges
    A  = [P(sub2ind(size(P),i,repmat(vw.u,size(i)),k1)), P(sub2ind(size(P),i,repmat(vw.v,size(i)),k1))];
    B  = [P(sub2ind(size(P),i,repmat(vw.u,size(i)),k2)), P(sub2ind(size(P),i,repmat(vw.v,size(i)),k2))];
    % to pixel coordinates
    A  = [(A(:,1) - vw.o(1)) * vw.s(1), (A(:,2) - vw.o(2)) * vw.s(2)] / vw.vx + 1;
    B  = [(B(:,1) - vw.o(1)) * vw.s(1), (B(:,2) - vw.o(2)) * vw.s(2)] / vw.vx + 1;
    if dash, m = mod(floor( (A(:,1) + A(:,2)) / 6 ),2)==0; A = A(m,:); B = B(m,:); end
    I  = drawlines(I,A,B,col);
  end
end
%==========================================================================
function I = drawlines(I,A,B,col)
%drawlines. Draw line segments A-B (pixel coordinates [col row]) into I.
  n = max(1,ceil(max( sqrt(sum((B - A).^2,2)) )) * 2);
  t = reshape(linspace(0,1,n+1),1,[]);
  c = round(A(:,1) + (B(:,1) - A(:,1)) * t);
  r = round(A(:,2) + (B(:,2) - A(:,2)) * t);
  ok = c>=1 & r>=1 & c<=size(I,2) & r<=size(I,1);
  ix = unique( r(ok) + (c(ok)-1) * size(I,1) );
  for d = 1:3, I(ix + (d-1)*size(I,1)*size(I,2)) = uint8(255 * col(d)); end
end
%==========================================================================
function I = cursor(I,vw)
%cursor. Blue cursor lines of the slice position in the RGB view image.
  c = round( (vw.c0(vw.u) - vw.o(1)) * vw.s(1) / vw.vx + 1 );
  r = round( (vw.c0(vw.v) - vw.o(2)) * vw.s(2) / vw.vx + 1 );
  col = uint8([0 0 200]);
  for d = 1:3
    if c>=1 && c<=size(I,2), I(:,c,d) = col(d); end
    if r>=1 && r<=size(I,1), I(r,:,d) = col(d); end
  end
end
%==========================================================================
function vpos = panelpos(p,vw)
%panelpos. Figure positions of the coronal, sagittal, and axial view in
%  panel p (A4 page, views in mm-proportions, horizontally centered).
  g  = 5; W = vw(1).mm(1) + g + vw(2).mm(1); H = vw(1).mm(2) + g + vw(3).mm(2);
  s  = min( p(3)*210 / W , p(4)*297 / H );
  x0 = p(1) + (p(3) - W*s/210)/2; yt = p(2) + p(4);
  vpos{1} = [x0                            , yt - vw(1).mm(2)*s/297    , vw(1).mm(1)*s/210, vw(1).mm(2)*s/297];
  vpos{2} = [x0 + (vw(1).mm(1) + g)*s/210  , yt - vw(2).mm(2)*s/297    , vw(2).mm(1)*s/210, vw(2).mm(2)*s/297];
  vpos{3} = [x0                            , yt - H*s/297              , vw(3).mm(1)*s/210, vw(3).mm(2)*s/297];
end
%==========================================================================
function I = legline(col,bg,dash)
%legline. Small legend image of a (dashed) line.
  I = repmat(reshape(uint8(255*bg),1,1,3),9,60);
  m = true(1,60); if dash, m = mod(floor((0:59)/10),2)==0; end
  for d = 1:3, I(4:6,m,d) = uint8(255*col(d)); end
end
%==========================================================================
function CS = readsurfs(Psurf)
%readsurfs. Read left and right central surfaces with thickness and normals.
  CS = struct('V',{},'F',{},'N',{},'T',{},'D',{});
  if isempty(Psurf) || ~isfield(Psurf,'Pcentral'), return; end
  sides = {'lh.','rh.'};
  try
    for si = 1:2
      id = find( cat_io_contains({Psurf(:).Pcentral},sides{si}) ,1, 'first');
      S  = gifti(Psurf(id).Pcentral);
      CS(si).V = double(S.vertices); CS(si).F = double(S.faces);
      CS(si).T = double(cat_io_FreeSurfer('read_surf_data',Psurf(id).Pthick));
      % vertex normals (area weighted, outwards)
      FN = cross(CS(si).V(CS(si).F(:,2),:) - CS(si).V(CS(si).F(:,1),:), CS(si).V(CS(si).F(:,3),:) - CS(si).V(CS(si).F(:,1),:), 2);
      N  = zeros(size(CS(si).V));
      for d = 1:3, N(:,d) = accumarray(CS(si).F(:),repmat(FN(:,d),3,1),[size(N,1) 1]); end
      N  = N ./ max(eps,sqrt(sum(N.^2,2)));
      if sum(sum(N .* (CS(si).V - mean(CS(si).V)),2)) < 0, N = -N; CS(si).F = CS(si).F(:,[1 3 2]); end
      CS(si).N = N;
      CS(si).D = hulldepth(CS(si).V);
    end
  catch e
    cat_io_cprintf('warn','WARNING: Cannot read surfaces for the report (%s).\n',e.message);
    CS = struct('V',{},'F',{},'N',{},'T',{},'D',{});
  end
end
%==========================================================================
function d = hulldepth(V)
%hulldepth. Sulcal depth of the vertices V as distance to the convex hull
%  (minimal distance to the planes of the hull facets, as in
%  cat_io_dcm2bids_pp_surf).
  K = convhulln(V); p = V(K(:,1),:);
  n = cross(V(K(:,2),:) - p,V(K(:,3),:) - p,2); n = n ./ max(eps,sqrt(sum(n.^2,2)));
  n = n .* sign(sum(n .* (p - mean(V,1)),2)); b = sum(n .* p,2);
  d = zeros(size(V,1),1);
  for k = 1:2000:size(V,1)
    i = k:min(size(V,1),k + 1999); d(i) = max(0,min(b' - V(i,:) * n',[],2));
  end
end
%==========================================================================
function pos = fitbox(box,sz)
%fitbox. Largest centered position in box (A4) with the aspect of size sz.
  s   = min( box(3)*210 / sz(2) , box(4)*297 / sz(1) );
  w   = sz(2)*s/210; h = sz(1)*s/297;
  pos = [box(1) + (box(3)-w)/2, box(2) + (box(4)-h)/2, w, h];
end
%==========================================================================
function I = rendersurf(S,view,boxpx,bg,clim,cmap)
%rendersurf. CPU rendering of surface S (V,F,N,T,D) with thickness colors.
%  Filled triangles with Gouraud shading (light from the front/top left), sulci
%  darkened by the sulcal depth D (up to 70% at 20 mm), z-buffer, and 2x2
%  supersampling. View 't' (top), 'l' (from left), 'r' (from right).
  switch view
    case 't', R = [1 0 0; 0 1 0; 0 0 1];
    case 'l', R = [0 -1 0; 0 0 1; -1 0 0];
    case 'r', R = [0 1 0; 0 0 1; 1 0 0];
  end
  ss = 2;
  U  = S.V * R'; N = S.N * R';
  mn = min(U,[],1); mx = max(U,[],1);
  sc = min( boxpx(1) / (mx(1)-mn(1)) , boxpx(2) / (mx(2)-mn(2)) ) * ss;
  w  = ss * ceil( ((mx(1)-mn(1)) * sc + 2) / ss ); h = ss * ceil( ((mx(2)-mn(2)) * sc + 2) / ss );
  px = (U(:,1) - mn(1)) * sc + 1.5; py = (mx(2) - U(:,2)) * sc + 1.5;

  % culling of back faces (the normals point outwards)
  F  = S.F;
  fn = (px(F(:,2)) - px(F(:,1))) .* (py(F(:,3)) - py(F(:,1))) - (py(F(:,2)) - py(F(:,1))) .* (px(F(:,3)) - px(F(:,1)));
  F  = F(fn < 0,:); % counter-clockwise in view (image rows are flipped)
  [fb,b1,b2] = raster(px,py,U(:,3),F,h,w);

  % shading of the vertices and interpolation
  L   = [-0.15 0.25 1]; L = L / norm(L);             % light from the front, slightly from the top left
  Hl  = L + [0 0 1]; Hl = Hl / norm(Hl);
  dif = max(0,N * L'); spc = max(0,N * Hl').^20;      % diffuse and (dull) specular light
  dsh = 1 - 0.70 * min(1,S.D / 20);                    % sulcal depth shadow
  ci  = 1 + round( (size(cmap,1)-1) * max(0,min(1,(S.T - clim(1)) / diff(clim))) );
  C   = cmap(ci,:); C(isnan(S.T),:) = 0.5;
  A   = single(C .* dsh .* (0.30 + 0.75*dif) + 0.05*spc);
  m   = fb > 0; f = F(fb(m),:);
  b1  = b1(m); b2 = b2(m); b3 = 1 - b1 - b2;
  I   = zeros(h,w,3,'single');
  for d = 1:3
    Id = repmat(single(bg(d)),h,w);
    Id(m) = A(f(:,1),d) .* b1 + A(f(:,2),d) .* b2 + A(f(:,3),d) .* b3;
    I(:,:,d) = Id;
  end
  clear Id f b1 b2 b3 m;
  % downsampling (anti-aliasing)
  I = reshape( mean( reshape( I, ss, [] ), 1), h/ss, w, 3);
  I = permute( reshape( mean( reshape( permute(I,[2 1 3]), ss, [] ), 1), w/ss, h/ss, 3), [2 1 3]);
  I = uint8( 255 * max(0,min(1,I)) );
end
%==========================================================================
function [fb,b1,b2] = raster(px,py,pz,F,h,w)
%raster. Z-buffer rasterization of the triangles F (vertex pixel coordinates
%  px,py and depth pz, larger = nearer). Returns the face index and the
%  barycentric coordinates of each pixel. Loops over the pixel offsets of
%  the triangle bounding boxes (small triangles = few loops).
  zb = -inf(h,w,'single'); fb = zeros(h,w,'uint32'); b1 = zeros(h,w,'single'); b2 = b1;
  X  = px(F); Y = py(F); Z = pz(F);
  if size(F,1) == 1, X = X(:)'; Y = Y(:)'; Z = Z(:)'; end
  x0 = max(1,ceil(min(X,[],2))); x1 = min(w,floor(max(X,[],2)));
  y0 = max(1,ceil(min(Y,[],2))); y1 = min(h,floor(max(Y,[],2)));
  dn = (Y(:,2) - Y(:,3)) .* (X(:,1) - X(:,3)) + (X(:,3) - X(:,2)) .* (Y(:,1) - Y(:,3));
  fi = find( x1 >= x0 & y1 >= y0 & abs(dn) > eps );
  bw = x1(fi) - x0(fi) + 1; bh = y1(fi) - y0(fi) + 1;
  for dx = 0:max([0;bw])-1
    sx = fi(bw > dx); sh = bh(bw > dx);
    for dy = 0:max([0;sh])-1
      s  = sx(sh > dy);
      cx = x0(s) + dx; cy = y0(s) + dy;
      l1 = ((Y(s,2) - Y(s,3)) .* (cx - X(s,3)) + (X(s,3) - X(s,2)) .* (cy - Y(s,3))) ./ dn(s);
      l2 = ((Y(s,3) - Y(s,1)) .* (cx - X(s,3)) + (X(s,1) - X(s,3)) .* (cy - Y(s,3))) ./ dn(s);
      in = l1 >= -1e-6 & l2 >= -1e-6 & (1 - l1 - l2) >= -1e-6;
      if ~any(in), continue; end
      s  = s(in); l1 = l1(in); l2 = l2(in);
      z  = l1 .* Z(s,1) + l2 .* Z(s,2) + (1 - l1 - l2) .* Z(s,3);
      ix = cy(in) + (cx(in) - 1) * h;
      [z,o]  = sort(z,'descend');
      [ix,u] = unique(ix(o),'stable'); z = z(u); o = o(u);  % nearest per pixel
      up = z > zb(ix); ix = ix(up); o = o(up);
      zb(ix) = z(up); fb(ix) = s(o); b1(ix) = l1(o); b2(ix) = l2(o);
    end
  end
end
%==========================================================================
function [Ih,Ic] = thickhist(T,srange,cmap,fc,bg,sz)
%thickhist. Thickness histogram (bars + smoothed line, outliers in red) and
%  colorbar with boxplot (whiskers, IQR box, mean black, median red).
  bw = diff(srange)/120;
  h  = srange(1)+bw/2 : bw : srange(2)-bw/2;
  Ts = T(T > srange(1) & T < srange(2));
  d  = hist(Ts,h); dmax = max(d) * 1.4; d = d / dmax;
  hl = srange(1)+bw/2 : bw/10 : srange(2)-bw/2;
  dl = hist(Ts,hl); dl = conv(dl,ones(1,3)/3,'same') / (dmax/10);
  q0 = median(T); q1 = median(T(T<q0)); q2 = median(T(T>q0));
  out = @(x) x < q0 - 3*(q0-q1) | x > q0 + 3*(q2-q0);

  % histogram
  H = sz(1,2); W = sz(1,1);
  Ih = repmat(reshape(bg,1,1,3),H,W);
  for bi = 1:numel(d)
    c0 = max(1,round((bi-1)*W/numel(d))+1); c1 = round(bi*W/numel(d)); r0 = max(1,round(H*(1-d(bi))));
    if d(bi) < 0.005, continue; end
    if out(h(bi)) && d(bi) > 0.01, ec = [1 0 0]; else, ec = fc; end
    for k = 1:3
      Ih(r0:H,c0:c1,k) = cmap(min(size(cmap,1),round(bi*size(cmap,1)/numel(d))),k);
      Ih(r0:H,[c0 c1],k) = ec(k); Ih(r0,c0:c1,k) = ec(k);
    end
  end
  xl = round((hl - srange(1)) / diff(srange) * (W-1)) + 1;
  yl = max(1,round(H * (1 - min(1,dl))));
  Ih = uint8(255 * Ih);
  Ih = drawlines(Ih,[xl(1:end-1)' yl(1:end-1)'],[xl(2:end)' yl(2:end)'], mean([fc;0.9 0.3 0.3]));
  o  = out(hl); o = o(1:end-1) & o(2:end);
  if any(o), Ih = drawlines(Ih,[xl([o false])' yl([o false])'],[xl([false o])' yl([false o])'],[1 0 0]); end

  % colorbar with boxplot
  H = sz(2,2); W = sz(2,1);
  Ic = repmat(reshape(cmap(round(linspace(1,size(cmap,1),W)),:),1,W,3),H,1);
  x  = @(v) max(1,min(W,round((v - srange(1)) / diff(srange) * (W-1)) + 1));
  rm = round(H/2); rb = max(1,round(H*0.3)):min(H,round(H*0.7));
  for k = 1:3
    Ic(rm,x(q0-1.5*(q0-q1)):x(q1),k) = 0; Ic(rm,x(q2):x(q0+1.5*(q2-q0)),k) = 0;
    Ic(rb,x(q1):x(q2),k) = 0.3 * Ic(rb,x(q1):x(q2),k) + 0.7;
    Ic(rb([1 end]),x(q1):x(q2),k) = 0; Ic(rb,[x(q1) x(q2)],k) = 0;
    Ic(round(H*0.1):round(H*0.9),x(mean(T)),k) = 0;
    Ic(round(H*0.1):round(H*0.9),x(q0)+(-1:1),k) = (k==1);
  end
  Ic = uint8(255 * Ic);
end
%==========================================================================
function C = canvas(E,bg,dpi,F)
%canvas. Page elements as RGB image with the bitmap font F.
  W  = round(210/25.4*dpi); H = round(297/25.4*dpi);
  C  = repmat(reshape(uint8(255*bg),1,1,3),H,W);
  px = @(p) [round(p(1)*W)+1, round((1-p(2)-p(4))*H)+1, max(1,round(p(3)*W)), max(1,round(p(4)*H))]; % [c r w h]
  for e = E(strcmp({E.type},'img'))
    p = px(e.pos); I = imresize8(e.data,p(4),p(3));
    if e.bold, I([1 end],:,:) = 0; I(:,[1 end],:) = 0; end
    r = p(2):p(2)+p(4)-1; c = p(1):p(1)+p(3)-1; okr = r>=1 & r<=H; okc = c>=1 & c<=W;
    C(r(okr),c(okc),:) = I(okr,okc,:);
  end
  cache = containers.Map;
  for e = E(strcmp({E.type},'txt'))
    [C,cache] = drawtext(C,F,cache,e,dpi);
  end
end
%==========================================================================
function J = imresize8(I,h,w)
%imresize8. Resize an uint8 (RGB) image by box prefiltering and linear
%  interpolation (without image processing toolbox).
  f = max(1,floor(size(I,1)/h));
  J = zeros(h,w,size(I,3),'uint8');
  [X,Y] = meshgrid(linspace(1,size(I,2),w),linspace(1,size(I,1),h));
  for d = 1:size(I,3)
    Id = single(I(:,:,d));
    if f > 1, Id = conv2(Id,ones(f)/f^2,'same'); end
    J(:,:,d) = uint8(interp2(Id,X,Y,'linear'));
  end
end
%==========================================================================
function [C,cache] = drawtext(C,F,cache,e,dpi)
%drawtext. Draw (simple tex) text element e by the bitmap font F into C.
  [ch,col,bold] = texparse(e.data,e.col,e.bold,e.tex);
  if isempty(ch), return; end
  sc  = e.fs / 72 * dpi / F.em;
  gi  = glyphidx(F,ch);
  adv = F.w(sub2ind(size(F.w),bold+1,gi)) / 1000 * F.em * sc;
  x   = e.pos(1) * size(C,2) - sum(adv) * strcmp(e.ha,'center')/2 - sum(adv) * strcmp(e.ha,'right') - F.ox * sc;
  gh  = size(F.glyph{1,1},1) * sc;
  y   = round((1 - e.pos(2)) * size(C,1) - gh/2);
  for i = 1:numel(ch)
    key = sprintf('%0.2f_%d_%d',sc,bold(i),gi(i));
    if isKey(cache,key), g = cache(key);
    else
      g0 = single(F.glyph{bold(i)+1,gi(i)});
      g  = imresize8(uint8(g0),max(1,round(size(g0,1)*sc)),max(1,round(size(g0,2)*sc)));
      cache(key) = g;
    end
    r = y + (1:size(g,1)) - 1; c = round(x) + (1:size(g,2)) - 1;
    okr = r>=1 & r<=size(C,1); okc = c>=1 & c<=size(C,2);
    a = single(g(okr,okc)) / 255;
    for d = 1:3
      C(r(okr),c(okc),d) = uint8( single(C(r(okr),c(okc),d)) .* (1-a) + 255 * col(i,d) * a );
    end
    x = x + adv(i);
  end
end
%==========================================================================
function gi = glyphidx(F,ch)
%glyphidx. Index of the characters ch in the font F ('?' if unknown).
  lut = zeros(1,65536); lut(double(F.chars)+1) = 1:numel(F.chars);
  gi  = lut(min(65535,ch)+1); gi(gi==0) = find(F.chars=='?',1);
end
%==========================================================================
function writepdf(E,bg,F,P)
%writepdf. Minimal one-page A4 PDF of the page elements: images as JPEG
%  (DCTDecode, native resolution), text in Helvetica (WinAnsiEncoding),
%  all colors in calibrated RGB with sRGB primaries (color-managed as the JPG)
%  with the font metrics of F for the alignment.
  W  = 595.28; H = 841.89; ims = E(strcmp({E.type},'img')); o = cell(1,7 + numel(ims));
  cs = sprintf('/CS0 cs %0.3f %0.3f %0.3f sc 0 0 %0.2f %0.2f re f\n',bg,W,H); xo = '';
  for i = 1:numel(ims)
    tmp = [tempname '.jpg']; imwrite(ims(i).data,tmp,'Quality',92);
    fid = fopen(tmp,'r'); jb = fread(fid,inf,'*uint8')'; fclose(fid); delete(tmp);
    o{7+i} = [uint8(sprintf(['<< /Type /XObject /Subtype /Image /Width %d /Height %d /ColorSpace 7 0 R ' ...
      '/BitsPerComponent 8 /Filter /DCTDecode /Interpolate true /Length %d >>\nstream\n'],size(ims(i).data,2),size(ims(i).data,1),numel(jb))), ...
      jb, uint8(sprintf('\nendstream'))];
    p  = ims(i).pos .* [W H W H];
    cs = [cs sprintf('q %0.3f 0 0 %0.3f %0.3f %0.3f cm /Im%d Do Q\n',p(3),p(4),p(1),p(2),i)]; %#ok<AGROW>
    if ims(i).bold, cs = [cs sprintf('0 G 0.4 w %0.3f %0.3f %0.3f %0.3f re S\n',p)]; end %#ok<AGROW>
    xo = [xo sprintf('/Im%d %d 0 R ',i,7+i)]; %#ok<AGROW>
  end
  k = (F.base - size(F.glyph{1,1},1)/2) / F.em; % baseline below the middle (em)
  for e = E(strcmp({E.type},'txt'))
    [ch,col,bold] = texparse(e.data,e.col,e.bold,e.tex);
    if isempty(ch), continue; end
    wd = F.w(sub2ind(size(F.w),bold+1,glyphidx(F,ch))) / 1000 * e.fs;
    x  = e.pos(1)*W - sum(wd) * (strcmp(e.ha,'center')/2 + strcmp(e.ha,'right'));
    cs = [cs sprintf('BT %0.3f %0.3f Td\n',x,e.pos(2)*H - k*e.fs)]; %#ok<AGROW>
    j  = [1, find(any(diff(col,1,1),2)' | diff(bold)~=0) + 1, numel(ch) + 1];
    for r = 1:numel(j)-1
      ii = j(r):j(r+1)-1; c = ch(ii); c(c>255) = '?';
      t  = num2cell(char(c)); q = c < 32 | c > 126; es = ismember(c,[40 41 92]); % (non-ASCII as octal, escaped \ ( ))
      t(q) = arrayfun(@(x) sprintf('\\%03o',x),c(q),'UniformOutput',false);
      t(es) = cellfun(@(x) ['\' x],t(es),'UniformOutput',false); t = [t{:}];
      cs = [cs sprintf('/F%d %0.2f Tf /CS0 cs %0.3f %0.3f %0.3f sc (%s) Tj\n',bold(ii(1))+1,e.fs,col(ii(1),:),t)]; %#ok<AGROW>
    end
    cs = [cs sprintf('ET\n')]; %#ok<AGROW>
  end
  o{1} = '<< /Type /Catalog /Pages 2 0 R >>';
  o{2} = '<< /Type /Pages /Kids [3 0 R] /Count 1 >>';
  o{3} = sprintf('<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %0.2f %0.2f] /Contents 4 0 R /Resources << /Font << /F1 5 0 R /F2 6 0 R >> /ColorSpace << /CS0 7 0 R >> /XObject << %s>> >> >>',W,H,xo);
  o{4} = [uint8(sprintf('<< /Length %d >>\nstream\n',numel(cs))) uint8(cs) uint8(sprintf('\nendstream'))];
  o{5} = '<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>';
  o{6} = '<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>';
  o{7} = ['[/CalRGB << /WhitePoint [0.9505 1 1.089] /Gamma [2.2 2.2 2.2] ' ... % sRGB primaries and D65 (colors as in the JPG)
          '/Matrix [0.4124 0.2126 0.0193 0.3576 0.7152 0.1192 0.1805 0.0722 0.9505] >>]'];
  d = uint8(sprintf('%%PDF-1.4\n')); of = zeros(1,numel(o));
  for i = 1:numel(o)
    of(i) = numel(d); d = [d uint8(sprintf('%d 0 obj\n',i)) uint8(o{i}) uint8(sprintf('\nendobj\n'))]; %#ok<AGROW>
  end
  x = numel(d); d = [d uint8(sprintf('xref\n0 %d\n0000000000 65535 f \n',numel(o)+1)) uint8(sprintf('%010d 00000 n \n',of)) ...
    uint8(sprintf('trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n',numel(o)+1,x))];
  fid = fopen(P,'w'); fwrite(fid,d,'uint8'); fclose(fid);
end
%==========================================================================
function [ch,col,bold] = texparse(s,col0,bold0,tex)
%texparse. Characters, colors, and bold state of a (MATLAB tex) string.
%  Supports \color[rgb]{}, \color{name}, \bf, \rm, {} groups, ^2, ^3, \pm.
  ch = zeros(1,0); col = zeros(0,3); bold = zeros(1,0);
  if ~tex, ch = double(s); col = repmat(col0,numel(s),1); bold = repmat(bold0,1,numel(s)); return; end
  c = col0; b = bold0; stack = {}; i = 1;
  names = struct('red',[1 0 0],'green',[0 0.6 0],'blue',[0 0 1],'black',[0 0 0],'white',[1 1 1],'magenta',[1 0 1],'gray',[0.5 0.5 0.5]);
  while i <= numel(s)
    t = s(i); add = [];
    if t == '\' && i < numel(s)
      m = regexp(s(i:end),'^\\color\[rgb\]\{([^}]*)\}','tokens','once');
      n = regexp(s(i:end),'^\\color\{(\w+)\}','tokens','once');
      w = regexp(s(i+1:end),'^(bf|rm|it|sl|pm|circ|mu)','match','once'); % prefix as in MATLAB (e.g. \bfText)
      if ~isempty(m)
        v = sscanf(strrep(m{1},',',' '),'%f')'; if numel(v)==3, c = v; end
        i = i + numel(m{1}) + 13; continue
      elseif ~isempty(n)
        if isfield(names,n{1}), c = names.(n{1}); end
        i = i + numel(n{1}) + 8; continue
      elseif isempty(w) && isletter(s(i+1)) % unknown command: skip only the backslash
        i = i + 1;
      elseif isempty(w)
        add = s(i+1); i = i + 2;
      else
        switch w
          case 'bf',   b = 1;
          case 'rm',   b = 0;
          case 'pm',   add = char(177);
          case 'circ', add = char(176);
          case 'mu',   add = char(181);
        end
        i = i + 1 + numel(w);
      end
    elseif t == '{', stack{end+1} = {c,b}; i = i + 1;  %#ok<AGROW>
    elseif t == '}'
      if ~isempty(stack), c = stack{end}{1}; b = stack{end}{2}; stack(end) = []; end
      i = i + 1;
    elseif (t == '^' || t == '_') && i < numel(s)
      add = s(i+1);
      if t == '^' && add == '2', add = char(178); elseif t == '^' && add == '3', add = char(179); end
      i = i + 2;
    else
      add = t; i = i + 1;
    end
    if ~isempty(add)
      ch = [ch double(add)]; col = [col; repmat(c,numel(add),1)]; bold = [bold repmat(b,1,numel(add))]; %#ok<AGROW>
    end
  end
end

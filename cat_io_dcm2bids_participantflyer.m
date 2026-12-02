function varargout = cat_io_dcm2bids_participantflyer(action,varargin)
%cat_io_dcm2bids_participantflyer. DZPG flyer of the participant report.
%  A4 sheet (landscape) with letter fold in the DZPG corporate design for
%  standard printers (unprintable margin of 0.5 cm, duplex with flip on the
%  short edge, actual size) of the participant report (layout F, see
%  cat_io_dcm2bids_participantreport), as
%    Flyer-<lang>/<sub>_<ses>_DZPGflyer_<lang>.pdf
%  with the panels (9.7, 10, and 10 cm, the inner flap is 3 mm narrower)
%    outside  [inner1 | back | front]
%      front   DZPG logo, claim, MRI scanner of DZPG shapes with the
%              coronal T1w brain of the participant in its bore, and title
%      back    disclaimer, privacy note, CAT, and footer
%      inner1  greeting, identity, brain, and MRI scanner
%    inside   [inner2 | inner3 | inner4]
%      inner2  images and measures with the slices
%      inner3  surface with its text on top and the note on individuality
%      inner4  values (table and band plots) with the note on image quality
%  and the fold marks at the top and bottom of the folds. The design (house
%  font Sen, colors, shape outlines, logos, and the claim of each language)
%  is defined in DCM2BIDS/studies/DZPG/flyer (flyer.json), the texts in the
%  Flyer section of the language files (DCM2BIDS/participantreport/<lang>.
%  json), whereas all components (slices, surface, values, notes) are those
%  of the participant report. The study information will be added later.
%
%  varargout = cat_io_dcm2bids_participantflyer(action,varargin)
%
%  Actions (see the help of the local functions):
%    Ppdf = cat_io_dcm2bids_participantflyer('writeFlyer',R,I,M,G,L,Ppdf[,append])
%    Ppdf = cat_io_dcm2bids_participantflyer('demo',Pout[,langs])
%
%  See also cat_io_dcm2bids_participantreport.
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

  switch action
    case {'writeFlyer','demo'}
      [varargout{1:nargout}] = feval(action,varargin{:});
    otherwise
      error('cat_io_dcm2bids_participantflyer:unknownAction','Unknown action "%s".',action);
  end
end
% =========================================================================
function Ppdf = writeFlyer(R,I,M,G,L,Ppdf,append)
%writeFlyer. Flyer of the session R with the images I, measures M, design
%  G, and texts L of the participant report (see writeReport of
%  cat_io_dcm2bids_participantreport) as PDF Ppdf (outside and inside
%  page), or appended to Ppdf for append (e.g. the second language).
  if nargin < 7, append = false; end
  H = cat_io_dcm2bids_participantreport('helpers');
  D = design(L.Language);
  F = page(H,D,G,L,R,M,I); outside(F); cat_io_dcm2bids_helper('printPDF',F.fh,Ppdf,append); close(F.fh);
  F = page(H,D,G,L,R,M,I); inside(F);  cat_io_dcm2bids_helper('printPDF',F.fh,Ppdf,true);   close(F.fh);
end
% -------------------------------------------------------------------------
function Ppdf = demo(Pout,langs)
%demo. Flyers of the demo session of the participant report (CAT templates
%  with placeholder identity and values) in the languages langs (default
%  German and English, e.g. {'de-en'} for one PDF) in Pout.
  if nargin < 2 || isempty(langs), langs = {'de','en'}; end
  Ppdf = cat_io_dcm2bids_participantreport('demo',Pout,'F',cellstr(langs));
end
% =========================================================================
% design and page
% =========================================================================
function D = design(lang)
%design. DZPG design of the flyer (flyer.json of DCM2BIDS/studies/DZPG/
%  flyer): colors (0-1), shape outlines, logos, the claim of the language
%  (English for others), and the house font (registered once as Java font
%  of its files, otherwise SansSerif).
  persistent font
  Pd = fullfile(fileparts(mfilename('fullpath')),'DCM2BIDS','studies','DZPG','flyer');
  J  = jsondecode(fileread(fullfile(Pd,'flyer.json')));
  for fn = fieldnames(J.Colors)', D.(fn{1}) = J.Colors.(fn{1})(:)'/255; end
  S  = jsondecode(fileread(fullfile(Pd,'shapes.json'))); D.shapes = S.Shapes;
  D.logo = fullfile(Pd,J.Logo); D.web = fullfile(Pd,J.Web);
  if isfield(J.Claim,lang), D.claim = J.Claim.(lang); else, D.claim = J.Claim.en; end
  if iscell(D.claim), D.claim = [D.claim{:}]; end
  if isempty(font)
    font = 'SansSerif'; ge = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment();
    try
      for fi = 1:numel(J.FontFiles)
        ge.registerFont(java.awt.Font.createFont(java.awt.Font.TRUETYPE_FONT,java.io.File(fullfile(Pd,J.FontFiles{fi}))));
      end
      font = J.Font;
    catch e
      cat_io_cprintf('warn','  Participant flyer: font %s not loaded (%s), SansSerif is used.\n',J.Font,e.message);
    end
  end
  D.font = font;
end
% -------------------------------------------------------------------------
function F = page(H,D,G,L,R,M,I)
%page. Landscape A4 page of the participant report (see newPage of
%  cat_io_dcm2bids_participantreport) with the DZPG design: black text,
%  dark blue headlines, light violet areas, and all texts of the language
%  layer in the house font (Java2D text images), the panels of both sides
%  (folds), the unprintable margin pm, and the padding pad of the panels.
  F = H.newPage(G,L,R,M,I,'L');
  F.fg = [0 0 0]; F.fgl = [0.42 0.42 0.47]; F.acc = D.darkblue; F.bgl = H.mix(F,D.violet,0.15);
  F.img = true; F.jfont = D.font; F.H = H; F.D = D;
  F.fold = {[0 9.7 19.7 29.7],[0 10 20 29.7]};   % outside [inner1 back front], inside [inner2 inner3 inner4]
  F.pm = 0.5; F.pad = 0.6;
end
% -------------------------------------------------------------------------
function [x,w] = column(F,xs)
%column. Text column of the panel xs ([left right] in cm) with the padding
%  to the folds and the unprintable margin at the edges of the sheet.
  xa = xs(1) + F.pad + (xs(1) < 0.01)*F.pm; xb = xs(2) - F.pad - (xs(2) > F.pw - 0.01)*F.pm;
  x  = xa; w = xb - xa;
end
% =========================================================================
% sides
% =========================================================================
function outside(F)
%outside. Outside of the sheet: inner flap (inner1), back, and front.
  x = F.fold{1};
  inner1(F,x(1:2)); back(F,x(2:3)); front(F,x(3:4));
  foldMarks(F,x(2:3));
end
% -------------------------------------------------------------------------
function inside(F)
%inside. Inside of the sheet: images (inner2), surface (inner3), and
%  values (inner4).
  x = F.fold{2};
  inner2(F,x(1:2)); inner3(F,x(2:3)); inner4(F,x(3:4));
  foldMarks(F,x(2:3));
end
% -------------------------------------------------------------------------
function front(F,xs)
%front. Front: corner shapes, DZPG logo (top right), claim, MRI scanner
%  of shapes with the brain of the participant, title, and DZPG.org.
  H = F.H; D = F.D; [x,w] = column(F,xs); xb = x + w;
  ax = clipAxes(F,[xs(1) + 0.15 F.pm xs(2) - F.pm - xs(1) - 0.15 F.ph - 2*F.pm]);
  shape(ax,D,4,[xb + 0.2 F.ph - 0.9],[2.4 2.0],-25,D.orange,0.9);
  shape(ax,D,1,[xb - 1.4 F.ph - 0.2],[2.6 1.7],10,D.purple,0.85);
  H.logo(F,D.logo,[xb - 2.3 F.pm + 0.4 2.3 2.6],'right',[1 1 1]);
  y = F.pm + 0.55;
  for k = 1:numel(D.claim)
    c = D.claim(k); if c.Gap, y = y + 0.4; end
    [~,h] = H.ltext(F,x,y,c.Text,17,'fw',pick(c.Bold,'bold','normal'),'col',D.darklila,'maxw',w - 2.6);
    y = y + h;
  end
  scanner(F,[x + w/2 11.6],4.1);
  y = para(F,x,16.4,w,F.L.Title,15,'fw','bold','col',D.darkblue,'gap',0.05);
  para(F,x,y,w,F.L.Subtitle,8.5,'col',F.fgl,'gap',0);
  H.logo(F,D.web,[x F.ph - F.pm - 0.85 2.6 0.42],'left',[1 1 1]);
end
% -------------------------------------------------------------------------
function back(F,xs)
%back. Back: shapes at the top, disclaimer, privacy note, CAT, and the
%  footer of the report.
  H = F.H; D = F.D; L = F.L; [x,w] = column(F,xs);
  ax = clipAxes(F,[xs(1) + 0.15 F.pm xs(2) - xs(1) - 0.3 3.0]);
  shape(ax,D,6,[xs(1) + 2.6 F.pm + 0.1],[3.6 1.5],-6,D.blue,0.85);
  shape(ax,D,3,[xs(1) + 6.2 F.pm - 0.1],[3.2 1.6],8,D.violet,0.85);
  shape(ax,D,2,[xs(1) + 8.9 F.pm + 0.3],[1.9 1.4],-15,D.purple,0.85);
  y = head(F,x,3.0,w,L.Flyer.AboutHead,D.orange);
  y = para(F,x,y,w,L.Intro.Disclaimer,9,'fw','bold','gap',0.12);
  y = para(F,x,y,w,L.Flyer.About,9,'gap',0.4);
  y = box(F,x,y,w,L.Notes.PrivacyHead,L.Notes.Privacy,D.mint) + 0.45;
  y = head(F,x,y,w,L.Flyer.CATHead,D.blue);
  y = para(F,x,y,w,L.Flyer.CAT,9,'gap',0.1);
  y = para(F,x,y,w,L.Flyer.CATWeb,9,'fw','bold','col',D.darkblue,'gap',0.25);
  H.logo(F,F.Pcat,[x y 2.0 0.95],'left',[1 1 1]);
  s  = H.footerText(F); hf = para(F,0,0,w,s,6.5,'gap',0,'draw',false);
  para(F,x,F.ph - F.pm - 0.4 - hf,w,s,6.5,'col',F.fgl,'gap',0);
end
% -------------------------------------------------------------------------
function inner1(F,xs)
%inner1. Inner flap: corner shapes, greeting (with the name of the DICOM
%  header), thanks, identity, brain, and MRI scanner.
  H = F.H; D = F.D; L = F.L; [x,w] = column(F,xs);
  ax = clipAxes(F,[F.pm F.pm xs(2) - F.pm - 0.15 2.2]);
  shape(ax,D,7,[F.pm + 0.9 F.pm - 0.2],[2.6 1.6],-20,D.purple,0.85);
  shape(ax,D,2,[F.pm + 3.2 F.pm - 0.5],[2.4 1.3],10,D.orange,0.85);
  if strcmp(F.id.Name,'n/a'), g = L.Flyer.GreetingAnonymous; else, g = strrep(L.Flyer.Greeting,'{Name}',F.id.Name); end
  y = para(F,x,2.3,w,g,13,'fw','bold','col',D.darkblue,'gap',0.1);
  y = para(F,x,y,w,L.Flyer.Thanks,9,'gap',0.35);
  H.idcard(F,[x y w 1.6]); y = y + 2.0;
  y = H.intro(F,x,y,w,{'brain'});
  H.scannerIcon(F,[x y 0.75*w 0.42*0.75*w]); y = y + 0.42*0.75*w + 0.15;
  y = H.intro(F,x,y,w,{'scanner'});
  k = intersect({'MRI','T1w','DEC','GM','WM','CSF','HC'},H.glossKeys(F,0),'stable');
  if H.glossary(F,x,y,w,k,7,F.bg,false) < F.ph - F.pm - 0.4, H.glossary(F,x,y,w,k,7); end
end
% -------------------------------------------------------------------------
function inner2(F,xs)
%inner2. Images and measures text with the slices (stack of the sagittal
%  over the coronal and axial slice, as large as the height allows) and
%  their caption.
  H = F.H; D = F.D; I = F.L.Intro; [x,w] = column(F,xs);
  y  = head(F,x,F.pm + 0.6,w,I.ImagesHead,D.violet);
  y  = para(F,x,y,w,I.Images,9,'gap',0.35);
  s  = H.sliceCaption(F); hc = para(F,0,0,w,s,8,'gap',0,'draw',false);
  hm = F.ph - F.pm - 0.4 - hc - 0.15 - y;
  ar = [225 190 190]./[175 175 225]; g = 0.25; hs = @(ws) ws/ar(1) + (ws - g)/(ar(2) + ar(3)) + g + 0.5;
  ws = w; while hs(ws) > hm && ws > 4, ws = ws - 0.1; end
  h  = H.slices(F,[x + (w - ws)/2 y ws hm],'stack',false);
  H.fits(F,para(F,x,y + h + 0.15,w,s,8,'gap',0),F.ph - F.pm - 0.4);
end
% -------------------------------------------------------------------------
function inner3(F,xs)
%inner3. Surface with its text on top, the thickness colorbar and mean
%  thickness, and the note on the individuality of the brain at the bottom.
  H = F.H; D = F.D; L = F.L; [x,w] = column(F,xs);
  y  = head(F,x,F.pm + 0.6,w,L.Flyer.SurfaceHead,D.blue);
  y  = para(F,x,y,w,L.Flyer.SurfaceText,9,'gap',0.15);
  y  = para(F,x,y,w,H.surfCaption(F),8,'col',F.fgl,'gap',0.2);
  yb = F.ph - F.pm - 0.4 - box(F,x,0,w,L.Notes.IndividualHead,L.Notes.Individual,D.violet,false);
  box(F,x,yb,w,L.Notes.IndividualHead,L.Notes.Individual,D.violet);
  hv = 0; if F.I.hasct, hv = 1.5; end
  sr = H.surfPanel(F,[x y w yb - y - hv - 0.3]);
  if F.I.hasct
    H.colorbarCT(F,[x + 0.2 sr(2) + sr(4) + 0.35 w - 6.3 0.28]);
    H.bigValue(F,x + w - 3.7,sr(2) + sr(4) + 0.05,3);
  end
end
% -------------------------------------------------------------------------
function inner4(F,xs)
%inner4. Values: table, band plots with their caption, and the note on
%  the image quality with the QC rating at the bottom.
  H = F.H; D = F.D; L = F.L; [x,w] = column(F,xs);
  rectangle(F.ax,'Position',[x F.pm + 0.6 2.4 0.12],'FaceColor',D.orange,'EdgeColor','none');
  y  = H.valuesTable(F,x,F.pm + 0.9,w);
  bw = (w - 3*0.7)/2;
  for i = 1:4, H.bandPlot(F,[x + 0.7 + mod(i-1,2)*(bw + 0.7) y + 0.55 + floor((i-1)/2)*3.0 bw 1.9],i,i > 2); end
  y  = para(F,x,y + 0.55 + 3.0 + 1.9 + 0.75,w,L.Captions.Norms,8,'gap',0.3);
  qc = ~isempty(F.I.qc.grade);
  yb = F.ph - F.pm - 0.4 - box(F,x,0,w,L.Notes.QualityHead,L.Notes.Quality,D.orange,false,0.7*qc);
  k  = intersect({'GMV','WMV','HCV','P'},H.glossKeys(F,1),'stable');
  if H.glossary(F,x,y,w,k,7,F.bg,false) < yb - 0.3, y = H.glossary(F,x,y,w,k,7); end
  H.fits(F,y,yb);
  ye = box(F,x,yb,w,L.Notes.QualityHead,L.Notes.Quality,D.orange,true,0.7*qc);
  if qc, H.qcBadge(F,x + 0.3,ye - 0.85); end
end
% =========================================================================
% components
% =========================================================================
function y = head(F,x,y,w,s,col)
%head. Headline of a panel (bold, dark blue) below a line of the color col
%  (lines of the DZPG design), returns the y below.
  rectangle(F.ax,'Position',[x y 2.4 0.12],'FaceColor',col,'EdgeColor','none');
  y = para(F,x,y + 0.3,w,s,13,'fw','bold','col',F.D.darkblue,'gap',0.15);
end
% -------------------------------------------------------------------------
function y = box(F,x,y,w,head,txt,col,draw,extra)
%box. "Good to know" box: light area of the color col (without outline as
%  the DZPG design) with the head of the notes, the head and the text of
%  the note, and the extra height extra (e.g. for the QC rating), returns
%  the y below (without drawing for draw = false, i.e. for the height).
  if nargin < 8, draw = true; end
  if nargin < 9, extra = 0; end
  bg = F.H.mix(F,col,0.16); p = 0.3; wi = w - 2*p; kc = 0.75*col;
  h  = para(F,0,0,wi,F.L.Notes.Head,7.5,'fw','bold','gap',0.03,'draw',false);
  h  = para(F,0,h,wi,head,9.5,'fw','bold','gap',0.06,'draw',false);
  h  = para(F,0,h,wi,txt,8,'gap',0,'draw',false) + 2*p + extra;
  if ~draw, y = y + h; return; end
  rectangle(F.ax,'Position',[x y w h],'Curvature',min(1,[0.7/w 0.7/h]),'FaceColor',bg,'EdgeColor','none');
  yy = para(F,x + p,y + p,wi,upper(F.L.Notes.Head),7.5,'fw','bold','col',kc,'bg',bg,'gap',0.03);
  yy = para(F,x + p,yy,wi,head,9.5,'fw','bold','col',F.D.darkblue,'bg',bg,'gap',0.06);
  para(F,x + p,yy,wi,txt,8,'bg',bg,'gap',0);
  y  = y + h;
end
% -------------------------------------------------------------------------
function scanner(F,c,rr)
%scanner. MRI scanner of DZPG shapes (front view): gantry of five
%  overlapping shapes of the core colors around the dark bore with the
%  coronal brain of the participant on the table (mint), centered at c
%  with the outer radius rr (cm).
  D = F.D; col = {D.violet,D.blue,D.orange,D.purple,D.darkblue};
  k = [3 7 4 2 6]; ang = [100 172 248 322 32];
  for i = 1:5
    shape(F.ax,D,k(i),c + 0.40*rr*[cosd(ang(i)) -sind(ang(i))],0.66*rr*[1 0.9],ang(i) + 25,col{i},0.88);
  end
  [bx,by] = shapeXY(D,2,c,0.64*rr*[1.02 1],8);
  patch(F.ax,bx,by,D.darklila,'EdgeColor','none');
  % brain on the table: largest image of its aspect within the bore (the
  % image corners and the table below)
  im = brainImage(F,D.darklila); if isempty(im), return; end
  ar = size(im,2)/size(im,1); h = 1.6*rr;
  while h > 0.5
    r  = [c(1) - h*ar/2 c(2) - h/2 - 0.2 h*ar h];
    px = r(1) + [0 r(3) r(3) 0 0.15*r(3) 0.85*r(3)]; py = r(2) + [0 0 r(4) r(4) r(4) + 0.45 r(4) + 0.45];
    if all(inpolygon(px,py,bx,by)), break; end
    h = h - 0.05;
  end
  F.H.placeImage(F,r,im);
  yt = r(2) + r(4) + 0.06; xt = chord(bx,by,yt + 0.15);
  if ~isempty(xt)
    rectangle(F.ax,'Position',[xt(1) + 0.2 yt diff(xt) - 0.4 0.3],'Curvature',[0.15 1],'FaceColor',D.mint,'EdgeColor','none');
  end
end
% -------------------------------------------------------------------------
function im = brainImage(F,bg)
%brainImage. Coronal slice (0.4 mm, head orientation of the rigid MNI
%  registration, y = -12 mm through the hippocampus) of the brain-masked
%  T1w (without skull and face) on the color bg (white matter bright),
%  cropped to the brain, empty without T1w or label map.
  H = F.H; R = F.R; V = H.loadVolumes(R); im = [];
  if isempty(V.T1w.Y) || isempty(V.c0.Y), return; end
  r = 0.4; [Z,X] = ndgrid(85:-r:-60,-80:r:80); sz = size(X);
  Xw = R.Rigid \ [X(:) -12*ones(numel(X),1) Z(:) ones(numel(X),1)]';
  I  = reshape(H.sampleAt(V.T1w,Xw(1:3,:),1),sz); P0 = reshape(H.sampleAt(V.c0,Xw(1:3,:),1),sz);
  wm = median(I(P0 > 2.75)); if ~isfinite(wm) || wm <= 0, wm = max(I(:)); end
  a  = min(1,max(0,(P0 - 0.5)/0.7)) .* min(1,max(0,I/(1.1*wm))).^0.9;
  im = zeros([sz 3]); for ci = 1:3, im(:,:,ci) = bg(ci) + a*(1 - bg(ci)); end
  m  = P0 > 0.5; if ~any(m(:)), im = []; return; end
  ri = find(any(m,2)); ci = find(any(m,1)); b = round(3/r);
  im = im(max(1,ri(1) - b):min(sz(1),ri(end) + b),max(1,ci(1) - b):min(sz(2),ci(end) + b),:);
end
% -------------------------------------------------------------------------
function [x,y] = shapeXY(D,k,c,s,rot,mirror)
%shapeXY. Page coordinates (cm, y down) of the DZPG shape k (see
%  shapes.json) at the center c with the half-extents s, rotated by rot
%  degrees (counterclockwise), and mirrored left-right for mirror.
  if nargin < 6, mirror = false; end
  S = D.shapes(k); u = S.x(:)'*s(1); v = S.y(:)'*s(2); if mirror, u = -u; end
  x = c(1) + cosd(rot)*u - sind(rot)*v; y = c(2) - (sind(rot)*u + cosd(rot)*v);
end
% -------------------------------------------------------------------------
function shape(ax,D,k,c,s,rot,col,alpha,mirror)
%shape. DZPG shape k (see shapeXY) filled with the color col and the
%  opacity alpha (no outline as the DZPG design).
  if nargin < 9, mirror = false; end
  [x,y] = shapeXY(D,k,c,s,rot,mirror);
  patch(ax,x,y,col,'EdgeColor','none','FaceAlpha',alpha);
end
% -------------------------------------------------------------------------
function xt = chord(x,y,yt)
%chord. Left and right crossing of the closed polygon x,y with the line
%  y = yt (empty without crossing).
  x = [x(:); x(1)]; y = [y(:); y(1)]; xt = [];
  for i = 1:numel(x) - 1
    if (y(i) - yt)*(y(i+1) - yt) <= 0 && y(i) ~= y(i+1)
      xt(end+1) = x(i) + (yt - y(i))*(x(i+1) - x(i))/(y(i+1) - y(i)); %#ok<AGROW>
    end
  end
  if numel(xt) >= 2, xt = [min(xt) max(xt)]; else, xt = []; end
end
% -------------------------------------------------------------------------
function ax = clipAxes(F,r)
%clipAxes. Transparent axes of the rectangle r (cm, top-left, page
%  coordinates) that clips its shapes, e.g. at the unprintable margin and
%  the folds.
  ax = F.H.rax(F,r);
  set(ax,'XLim',r(1) + [0 r(3)],'YLim',r(2) + [0 r(4)],'YDir','reverse','Visible','off','Clipping','on');
end
% -------------------------------------------------------------------------
function foldMarks(F,xf)
%foldMarks. Fold marks at the folds xf (4 mm at the top and bottom of the
%  printable area).
  for x = xf
    plot(F.ax,[x x],[F.pm F.pm + 0.4],'-','Color',[0.55 0.55 0.55],'LineWidth',0.5);
    plot(F.ax,[x x],F.ph - F.pm - [0.4 0],'-','Color',[0.55 0.55 0.55],'LineWidth',0.5);
  end
end
% -------------------------------------------------------------------------
function y = para(F,x,y,w,s,sz,varargin)
%para. Paragraph of the participant report (see para of
%  cat_io_dcm2bids_participantreport).
  y = F.H.para(F,x,y,w,s,sz,varargin{:});
end
% -------------------------------------------------------------------------
function v = pick(c,a,b)
%pick. a if c else b.
  if c, v = a; else, v = b; end
end

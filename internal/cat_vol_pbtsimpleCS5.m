function [Ygmt,Ypp,Yp0] = cat_vol_pbtsimpleCS5(Yp0,vx_vol,opt)
%cat_vol_pbtsimpleCS5. Simple cortical thickness/position estimation.
% Estimation of voxel-based distances and projection-based thickness (PBT)
% and surface position based on a label map. Requires isotropic input.
% Revised and simplified version of cat_vol_pbtsimpleCS4 (see changes).
%
%   [Ygmt, Ypp, Yp0] = cat_vol_pbtsimpleCS5( Yp0 , vx_vol, opt )
%
%   Ygmt    .. GM thickness map
%   Ypp     .. percentage position map
%   Yp0     .. tissue label map (1-CSF, 2-GM, 3-WM)
%   vx_vol  .. voxel-size (in mm, default=1)
%   opt     .. parameter structure
%
%    .levels (integer; default=1)
%      Number of dual distance estimations to reduce sampling effects
%      (scaled by the voxel size, i.e., 2 at 0.5 mm, 3 at 0.8 mm, 4 at 1 mm;
%      more levels gave no improvement).
%
%    .range (real value <=0.45; default=0.45)
%      Offset range of the multiple distance levels (PVE limits of the
%      boundaries, smaller in blurred data).
%
%    .rangeE (real value <=0.45; default=0.45)
%      Range where the thickness is estimated and corrected.
%
%    .NBVC (0-no, 1-yes; default=1)
%      Blood vessel and skull-stripping correction based on WM region growing.
%
%    .gyrusrecon (0-no, 1-yes; default=1)
%      Reconstruction of blurred gyri besides blurred sulci (tuned down in
%      noisy, blurred or low resolution data to avoid topology defects).
%
%    .medfs ([processingResolution filterSize] default [1 2])
%      Median filter of the thickness map at the given resolution (mm) with
%      filterSize iterations (0 - no filtering).
%
%    .eidist (0-Euclidean, 1-quasi-eikonal distance; default=1)
%      The quasi-eikonal distance (cat_vbdist3) aligns asymmetric structures.
%
%    .wmnoise (real positive value; default=0)
%      Noise level of the data, controls the ORNLM filtering of the distance
%      and thickness maps and the gyrus reconstruction.
%
%    .verb (0-no, 1-yes)
%
%  Changes to cat_vol_pbtsimpleCS4 (RD/Claude 20261129, tested on Rusak
%  GT and CAT-SPM-PVM label maps, 0/0.05/0.1/0.5/1.0 mm atrophy):
%   * integer number of distance levels (CS4 used 5.12 levels at 0.8 mm,
%     i.e., only 98% of the distance weights => thickness underestimation)
%     and less levels (2-4, about 20% faster without accuracy loss)
%   * thickness: mean of the WM- and CSF-based PBT maps where they agree,
%     minimum only in blurred sulci/gyri (CS4: always minimum => bias)
%   * position: distance ratio where the distances fit to the thickness
%     (CS4: central surface shifted ~0.3 mm towards the WM)
%   * median filter at medfs(1) mm with medfs(2) iterations as documented
%     (CS4 used medfs(2) mm, i.e., 2 mm) with a fast median reduction
%     (cat_vol_resize 'median' is very slow)
%   * NaN-safe ORNLM filtering (independent of the cat_ornlm NaN handling)
%   * Euclidean distances for the endpoint correction (quasi-eikonal
%     without speed map), removed dead code and no-op lines
%
%   See also cat_vol_pbtsimpleCS4, cat_vol_pbt, cat_surf_createCS4.
% ______________________________________________________________________
%
% Christian Gaser, Robert Dahnke
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% ______________________________________________________________________
% $Id$

  if ~exist('opt','var'), opt = struct(); end

  % Final tests with the following subjects are important :
  %  Collins, HR075, 4397, OASIS031 (WMHs), BUSS02 (Child), BWPT (Phantom),
  %  NISALS_UTR (PVEs), ADHD200NYC (LowQuality/Motion), Rusak (atrophy)
  def.levels     = 1;      % number of dual distance estimates (scaled by voxel size)
  def.range      = .45;    % range extension for the *first* boundary (0.2-0.45)
  def.rangeE     = .45;    % range extension for the *second* boundary (0.2-0.45)
  def.NBVC       = 1;      % blood vessel correction
  def.gyrusrecon = 1;      % use PBT also to reconstruct gyri
  def.medfs      = [1 2];  % [processingResolution filterSize] of the thickness median filter
  def.verb       = 0;      % be verbose
  def.eidist     = 1;      % quasi-eikonal distance
  def.wmnoise    = 0;      % noise level
  opt = cat_io_checkinopt(opt,def);

  vxs        = mean(vx_vol);
  opt.vxs    = vxs;
  opt.levels = max(2,min(8,round(opt.levels * (2*vxs)^2)));

  % partial volume effect size in voxel to control the PVE correction and
  % the range (avoid thickness overestimation in blurred gyri)
  opt.pvet   = max(0,min(4 / vxs, estimatePVEsize( Yp0 )));
  opt.range  = opt.range  ./ max(1,min(4,opt.pvet-1));
  opt.rangeE = opt.rangeE ./ max(1,min(4,opt.pvet-1));

  % corrections for blood vessels, partial volume effects and skull-stripping
  if opt.NBVC, Yp0 = NBVC(Yp0, vx_vol); end


  %% == Estimation of distance maps ==
  [Ycd0, Ywd0] = cwdist( Yp0 ,opt);
  % set unvisited points as holes/handles
  Yp0(isinf(Ywd0))  = 1; Yp0(isinf(Ycd0))  = 3;
  Ywd0(isinf(Ywd0)) = 0; Ycd0(isinf(Ycd0)) = 0;

  % ORNLM denoising & resharpening of distance maps
  if opt.wmnoise > 0
    Ycd0 = ornlm0( Ycd0, min(1,opt.wmnoise * 3), opt.wmnoise * 5, Ycd0>1 & Yp0>1.5 & Yp0<2.5);
    Ywd0 = ornlm0( Ywd0, min(1,opt.wmnoise * 3), opt.wmnoise * 5, Ywd0>1 & Yp0>1.5 & Yp0<2.5);
  end


  %% == Estimation of thickness maps ==
  %  An artificial ribbon is better than Yp0 (broader range, corrected later).
  Ygmtw0 = cat_vol_pbtp( single(1 + (Yp0>=1.5-opt.rangeE) + (Yp0>2.5+opt.rangeE)) , Ywd0, Ycd0);
  Ygmtc0 = cat_vol_pbtp( single(3 - (Yp0>=1.5-opt.rangeE) - (Yp0>2.5+opt.rangeE)) , Ycd0, Ywd0);
  % set unvisited points as holes/handles and the thickness to zero (avoid extreme outliers)
  Yp0(Ygmtw0>10e10) = 1; Yp0(Ygmtc0>10e10) = 3;
  Ymsk = Ygmtw0>10e10 | Ygmtc0>10e10;
  Ywd0(Ymsk) = 0; Ycd0(Ymsk) = 0; Ygmtw0(Ymsk) = 0; Ygmtc0(Ymsk) = 0;
  % ORNLM denoising of thickness maps
  if opt.wmnoise > 0
    Ymsk   = Ygmtw0>0 | Ygmtc0>0;
    Ygmtw0 = ornlm0( Ygmtw0, opt.wmnoise * 10, 0, Ymsk);
    Ygmtc0 = ornlm0( Ygmtc0, opt.wmnoise * 10, 0, Ymsk);
  end

  %% Extend areas that are too thin for regular quantification (eg. corpus callosum)
  %  Representation is essential for the following filtering steps!
  Ycut   = Ycd0>0 & Ywd0>0 & Ycd0<vxs & Ywd0<vxs & Ygmtw0<vxs & Ygmtc0<vxs;
  Ycut   = Ycut | ( cat_vol_morph(Ycut,'dd',1,vx_vol) & Ygmtw0>0);
  Ycuts  = cat_vol_localstat( min(Ygmtw0,Ygmtc0) , Ycut, max(1,round(1/vxs)) , 2, 1);
  Ycuts  = cat_vol_localstat( Ycuts , Ycut, max(1,round(1/vxs)) , 1, 1);
  Ygmtw0(Ycut) = max(0.05/vxs, Ycuts(Ycut));
  Ygmtc0(Ycut) = max(0.05/vxs, Ycuts(Ycut)); clear Ycuts;
  Ygmtw0 = cat_vol_median3( Ygmtw0, cat_vol_morph(Ycut,'d',1) & Ygmtw0>0, Ygmtw0>0 );
  Ygmtc0 = cat_vol_median3( Ygmtc0, cat_vol_morph(Ycut,'d',1) & Ygmtc0>0, Ygmtc0>0 );


  %% Correct thickness and distance in narrow areas of about a voxel
  %  Below about one voxel the thickness is overestimated by a factor of 2
  %  (bended cortical band adjacent to both sides).
  Ypve = (Ygmtw0>0 & Ywd0<1.5 & Ygmtw0<1.9 & Ygmtw0<Ygmtc0) | Ycut;
  Ypve(smooth3(Ypve)<.5) = 0;
  Ygmtw0  = Ygmtw0.*(1-Ypve) + Ypve.*min(Ygmtw0,max(eps,Ygmtw0*3/4).^2);
  Ywd0    = Ywd0.*(1-Ypve)   + Ypve.*min(2,max(eps,Ywd0 * 2));


  %% minimum thickness map that represents both the sulcus and the gyrus reconstruction
  %  The minimum avoids overestimation in blurred sulci/gyri but underestimates
  %  in regular regions, where we use the mean if both maps agree (<2 voxels).
  Ygmtd = abs(Ygmtw0 - Ygmtc0);
  Ygmt0 = min(Ygmtw0,Ygmtc0) + max(0, 1 - Ygmtd/2) .* Ygmtd/2; clear Ygmtd
  if opt.medfs(2) > 0
    Ygmt0m = medfilter(Ygmt0, Yp0, opt.medfs(1), opt.medfs(2), vxs);
    Ygmt0  = Ygmt0m .* (Ygmt0m>=.25)  +  cat_vol_approx(Ygmt0m,'rec',2) .* (Ygmt0m<.25); clear Ygmt0m
  else
    Ygmt0  = cat_vol_approx(Ygmt0,'rec',2);
  end


  %% CSF/WM blurring/reconstruction maps
  % - blurred sulci are defined by WM closing and overestimated thickness
  %   (PBT thickness sign. smaller as the sum of the WM and CSF distance)
  % - blurred gyri vice versa
  gmt = [cat_stat_nanmedian(Ygmtw0(Ygmtw0(:)>0)) cat_stat_nanstd(Ygmtw0(Ygmtw0(:)>0))];
  % integrate general aspects of data quality to avoid topology defects
  gsr = max(0,min(1,1 - max( [ 0 , opt.wmnoise * 40 , max(0,vxs - 1) , max(0,opt.pvet/2 - 1) ] )));
  if opt.verb, fprintf('\n    gsr=%0.2f (wmnoise=%0.2f, vxs=%0.2f, pve=%0.2f)                   ', gsr, opt.wmnoise, vxs, opt.pvet); end
  if opt.gyrusrecon && gsr>0
    % run on 1 mm should be sufficient
    [Yp0r,resR]              = cat_vol_resize(Yp0,'reduceV',vx_vol,1,16,'meanm');
    [Ygmtw0r,Ygmtc0r,Ygmt0r] = cat_vol_resize({Ygmtw0,Ygmtc0,Ygmt0},'reduceV',vx_vol,1,16,'meanm');

    % define blurred sulci/gyri by closing of WM and CSF
    vxsr = mean( resR.vx_volr );
    Ywm  = Yp0r > 2.75 | (Ygmtw0r > Ygmtc0r-.5 & Yp0r>1.75);
    Ycsf = Yp0r < 1.75 | (Ygmtw0r < Ygmtc0r+.5 & Yp0r<2.25);
    Yscr = single(max(2*Ywm,  cat_vol_morph( Ywm  , 'dc', (2*gmt(1) + 1*gmt(2)) * vxs / vxsr ))); clear Ywm;
    Ygcr = single(max(2*Ycsf, cat_vol_morph( Ycsf , 'dc', (2*gmt(1) + 1*gmt(2)) * vxs / vxsr ))); clear Ycsf

    % avoid thin sulci
    Yscr = Yscr .* (cat_vol_smooth3X(Yscr,4 / vxsr) > 0.7);
    Ygcr = Ygcr .* (cat_vol_smooth3X(Ygcr,4 / vxsr) > 0.7);

    % add outside/inside areas
    Yscr(cat_vol_morph(Yp0r<=1.05,'e')) = 1;
    Ygcr(cat_vol_morph(Yp0r>=2.95,'e')) = 1;
    Yscr(Ygmtw0r < Ygmtc0r - .5  &  Yp0r<2.25  & Yscr==0) = 1;
    Ygcr(Ygmtw0r < Ygmtc0r + .5  &  Yp0r<2.25  & Ygcr==0) = 2;

    % extend these regions to avoid WM/CSF bridges
    [~,I] = cat_vbdist(Yscr);  Yscr = single(Yscr(I)); Ygmt0sr = Ygmt0r(I); clear I; Yscr(Yp0r<=1.1) = 1;
    [~,I] = cat_vbdist(Ygcr);  Ygcr = single(Ygcr(I)); Ygmt0gr = Ygmt0r(I); clear I; Ygcr(Yp0r>=2.9) = 1;

    % the overestimation is more problematic in thick regions
    Ygmth  = min(1,max(0, Ygmt0r - (gmt(1) - gmt(2)) ) ./ (2*gmt(2)) );
    Ygmt1r = Ygmt0r.*(1-Ygmth) + (Ygmth).*min(Ygmt0sr,Ygmt0gr);
    Ymskr  = (Ygmt1r<Ygmt0r | Ygmt1r<Ygmt0sr | Ygmt1r<Ygmt0gr) & Yp0r>1; clear Ygmt0sr Ygmt0gr;
    Ygmt1r = cat_vol_median3(Ygmt1r,Ymskr,Ymskr);
    Ygmt0r = min(Ygmt0r, Ygmt1r) + 10*(1-Ymskr); clear Ygmt1r Ymskr;
    Ygmt0m = min(Ygmt0, cat_vol_resize(Ygmt0r,'dereduceV',resR)); % update main gmt map in mask area
    Ygmt0  = min(Ygmt0, Ygmt0*.5 + 0.5*cat_vol_smooth3X( Ygmt0m ,2)); clear Ygmt0m;

    % gyrus (=1) / sulcus (=0) map
    Ygsr = min(1,max(0,smooth3(1-Ygcr+Yscr))).^2  .*  ...
      cat_vol_smooth3X(1 - (( cat_vol_smooth3X(Yp0r,4)-Yp0r)>-.25)  ) .* ...
      cat_vol_smooth3X(1 - (( cat_vol_smooth3X(Yp0r,2)-Yp0r)>-.125) );
    Ygsr = cat_vol_smooth3X( cat_vol_resize(Ygsr,'dereduceV',resR) );

    % position maps of the gyrus (Yppg) and sulcus (Ypps) reconstruction
    [Ypps,Yppg] = posmaps(Yp0,Ycd0,Ywd0,Ygmt0);

    % refine Ypps map to avoid blurring of small sulci
    Yppx = ((cat_vol_smooth3X( Ypps , 2) - Ypps)*2).^2 .*(Ywd0>1) .* (Ycd0>1);
    Ymsk = Ypps<.66 & Yppx>.33;
    Ypps(Ymsk) = max(0,Ypps(Ymsk) - Yppx(Ymsk));
    Ydiv = cat_vol_div(Ypps);
    Ypps = min(Ypps,smooth3(1-Ydiv*10));
    Ygsr = Ygsr .* smooth3(1-Ymsk).^2 .* max(min(1,1-Ydiv*5),cat_vol_smooth3X(Yp0,2)<2.5) .* gsr;

    % final combination
    Ypp  = Yppg.*Ygsr + (1-Ygsr).*Ypps;
  else
    % only sulcus reconstruction
    Ypp  = posmaps(Yp0,Ycd0,Ywd0,Ygmt0);
  end


  %% cleanup of position map
  Ypp = max(0,min(Yp0-1,max(Yp0-2,Ypp)));
  % PVE correction
  Ymsk = Ypp>0 & Yp0>2.15; Ypp(Ymsk) = max(Ypp(Ymsk),max(0,Yp0(Ymsk) - 2).^.5);
  Ymsk = Ypp<1 & Yp0<1.85; Ypp(Ymsk) = min(Ypp(Ymsk),max(0,Yp0(Ymsk) - 1).^2);
  % light topology correction
  Ypp = min(Ypp,cat_vol_median3(Ypp,smooth3(Ypp)>0 & smooth3(Ypp)<.75, Ypp>-1, .5)); % prefer open
  Ypp = max(Ypp,cat_vol_median3(Ypp,smooth3(Ypp)>0 & Ygmt0>gmt(1), Ypp>-1, .5));     % prefer close
  % filling _deep_ inner holes (eg. thickness phantom ventricular/subcortical parts)
  Ypp( cat_vol_morph( cat_vol_morph( Ypp>.8 , 'lc')     ,'de',1,vx_vol) ) = 1;
  Ypp( cat_vol_morph( cat_vol_morph( Ypp>.9 , 'ldc', 1) ,'de',1,vx_vol) ) = 1;
  % PVE limits
  Ypp = max(Ypp, max(0,min(.5,Yp0-2.0)*2).^2 );
  Ypp = min(Ypp, min(1,max(.0,Yp0-1.5)*2).^2 );

  % final scaling of the thickness map
  Ygmt = Ygmt0 * vxs;
end
% ======================================================================
function [Ypps,Yppg] = posmaps(Yp0,Ycd,Ywd,Ygmt)
%posmaps. Position maps of the sulcus (Ypps, WM anchored) and gyrus (Yppg,
% CSF anchored) reconstruction by the PBT thickness Ygmt. Where the sum of
% the distances fits to the thickness (no blurred sulcus/gyrus) the simple
% distance ratio is used (avoids a shift of the central surface towards the
% WM by thickness underestimation).
  w    = min(1,max(0,((Ycd+Ywd) ./ max(eps,Ygmt) - 1) / .5));
  Ydr  = (Yp0>1.5) .* Ycd ./ max(eps,Ycd+Ywd);
  Ypps = (1-w).*Ydr + w.*(Yp0>1.5) .* min(Ycd,Ygmt-Ywd) ./ max(eps,Ygmt);
  Yppg = (1-w).*Ydr + w.*((Yp0>1.5) - min(Ywd,Ygmt-Ycd) ./ max(eps,Ygmt));
  Ypps = min(1,max(0,max(Yp0>2.5,Ypps)));
  Yppg = min(1,max(0,max(Yp0>2.5,Yppg)));
end
% ======================================================================
function Y = ornlm0(Y,h,sharpen,Ymsk)
%ornlm0. NaN-safe ORNLM filtering of the positive values of a distance or
% thickness map (zero voxels are not used) with optional resharpening and
% rescaling to the median of the original values in Ymsk.
  Ys = Y; Ys(Y<eps) = nan;
  Ys = cat_ornlm(Ys,1,1,h); Ys(isnan(Ys) | Y<eps) = 0;
  if sharpen
    Ys = Ys + sharpen*smooth3(Ys - smooth3(Ys)) + sharpen*smooth3(Ys - cat_vol_smooth3X(Ys,2));
  end
  Ymsk = Ymsk & Ys>0 & (Y ./ max(eps,Ys))>.5 & (Y ./ max(eps,Ys))<2;
  if any(Ymsk(:)), Y = Ys ./ cat_stat_nanmedian( Y(Ymsk) ./ Ys(Ymsk) ); else, Y = Ys; end
end
% ======================================================================
function pvet = estimatePVEsize( Yp0 )
%estimatePVEsize. Partial volume effect size (in voxel) of a label map.
  Ycgd  = cat_vbdist(single(Yp0<1.1), Yp0<1.9); Ycgd(Ycgd>100 | Ycgd<0) = 0;
  Ygcd  = cat_vbdist(single(Yp0>1.9), Yp0>1.1); Ygcd(Ygcd>100 | Ygcd<0) = 0;
  Ygwd  = cat_vbdist(single(Yp0<2.1), Yp0<2.9); Ygwd(Ygwd>100 | Ygwd<0) = 0;
  Ywgd  = cat_vbdist(single(Yp0>2.9), Yp0>2.1); Ywgd(Ywgd>100 | Ywgd<0) = 0;
  Ypvet = max(Ycgd + Ygcd, Ygwd + Ywgd);
  pvet  = max(1,median(Ypvet(Ypvet(:)>0) - 1));
end
% ======================================================================
function Yp0 = NBVC(Yp0,vx_vol)
%NBVC. Blood vessel correction (RD202503) and skull-stripping correction.
% The save WM area is extended by region growing that focuses on lower
% intensities in the label map for GM and CSF.

  F      = min(1,max(0.0,Yp0-2)).^.01; F(Yp0<=1.9) = inf;
  % lab-distopen (even .5 mm) can result in broken gyri!
  Ywm    = cat_vol_morph(cat_vol_morph(Yp0>2.25,'de',1,vx_vol),'l',[1000 .0001]) | cat_vol_morph(Yp0>2.75,'l');
  % add closest voxels
  [~,Yd] = cat_vol_downcut(single(Ywm), F,0.01); Yd(isnan(Yd))=inf;
  Ywm    = Yp0>2.1 & Yd<cat_stat_nanmedian([2.5; Yd(Yp0(:)>=2.25 & Yp0(:)<2.75 & Yd(:)>0)]);

  % regions that we want to correct
  [~,Yd] = cat_vol_downcut(single(Ywm), F,-0.001); Yd(isnan(Yd))=inf;
  Ymsk   = Yd > 20000 * mean(vx_vol) & Yp0>2.25 & ~cat_vol_morph(Ywm,'dd',1);
  Yp0(Ymsk) = 2;
  Ymsk      = cat_vol_morph(Ymsk,'dd',1,vx_vol) & Yp0>1.5;
  Yp0s      = cat_vol_median3(Yp0,Ymsk);
  Yp0(Ymsk) = Yp0s(Ymsk);

  % skull-stripping
  F      = min(1,max(0.0,Yp0-1).^2); F(Yp0<=1.01) = inf;
  [~,Yd] = cat_vol_downcut(single(Ywm), F,0.1); Yd(isnan(Yd))=inf;
  [~,Yd] = cat_vol_downcut(single(Yd<3*cat_stat_nanmedian(Yd(Yp0>1.9 & Yp0<2.25)) & Yp0>1.95), F,-0.01); Yd(isnan(Yd))=inf;
  Ymsk   = smooth3(Yd > cat_stat_nanmedian(Yd(Yp0>1.25 & Yp0<1.75)))>.5;
  % need the core for the insula
  [Ycore,resR] = cat_vol_resize(Yp0>2.5,'reduceV',vx_vol,2,32,'median');
  Ycore = smooth3(cat_vol_morph(Ycore,'dc',4));
  Ycore = cat_vol_resize(Ycore,'dereduceV',resR);
  Ymsk  = cat_vol_morph( Ymsk & Ycore<.5,'e');

  Yp0(Ymsk) = 1;
  Ymsk      = cat_vol_morph(Ymsk,'dd',1,vx_vol) & Yp0>1 & Yp0<2;
  Yp0s      = cat_vol_median3(Yp0,Ymsk);
  Yp0(Ymsk) = Yp0s(Ymsk);
end
% ======================================================================
function [Ycd, Ywd] = cwdist(Yp0,opt)
%cwdist. CSF and WM distance of a label map Yp0 as average of multiple
% (opt.levels) dual distance estimates for boundaries 1.5 +/- offset and
% 2.5 +/- offset with PVE correction and endpoint correction.

  range  = min(.45,opt.range);    % PVE boundary of the AMAP (range of .25 - .75)
  rangeE = min(.45,opt.rangeE);
  YMM    = Yp0 >= 1.5 - rangeE;   % range for WMD
  YMC    = Yp0 <= 2.5 + rangeE;   % range for CSFD
  YM     = single(YMM & YMC) / (2 * opt.levels);  % mask and weight of the 2*levels distances

  if opt.eidist
    % speed/time map for the quasi-eikonal distance
    Fc = smooth3(max(.001,min(1,cat_vol_smooth3X(min(1,max(eps,2 - Yp0)),2).^4))); Fc = max(Fc,(cat_vol_morph(Yp0<1.75,'dd',1.9)));
    Fw = smooth3(max(.001,min(1,cat_vol_smooth3X(min(1,max(eps,Yp0 - 1)),2).^4))); Fw = max(Fw,(cat_vol_morph(Yp0>2.25,'dd',1.9)));
    Fw = min(.9,max(.1,smooth3( Fw/2 + (1-Fc)/2) ));
    Fc = (1 - Fw) .* YMC; Fw = Fw .* YMM;
    dist = @(B,F) cat_vbdist3(B,F);
  else
    Fc = YMC; Fw = YMM;
    dist = @(B,F) cat_vbdist(single(B),F);
  end

  Ycd = zeros(size(Yp0),'single'); Ywd = Ycd; Ycde = Ycd; Ywde = Ycd;
  for offset = reshape( range * (1:opt.levels)/(opt.levels+1) .* [-1; 1] , 1, [])
    % distances with PVE correction (by the intensity of the closest boundary voxel)
    [Yd,I] = dist(Yp0 < 1.5 + offset, Fc);
    Ycd    = Ycd + YM .* (Yd - min(.5,max(0,- (Yp0(I) - (1.5 + offset))*opt.pvet )));
    [Yd,I] = dist(Yp0 > 2.5 + offset, Fw);
    Ywd    = Ywd + YM .* (Yd - min(.5,max(0,  (Yp0(I) - (2.5 + offset))*opt.pvet )));

    % endpoint correction: distance behind the opposite boundary
    Ycde   = Ycde + YM .* max(0, cat_vbdist(single(Yp0 < 2.5 + offset), YMC) - .5);
    Ywde   = Ywde + YM .* max(0, cat_vbdist(single(Yp0 > 1.5 + offset), YMM) - .5);
  end
  Ycd = max(0, max(0,Ycd) - Ycde);
  Ywd = max(0, max(0,Ywd) - Ywde);
end
% ======================================================================
function Ygmt = medfilter( Ygmt , Yp0, res, fs, vxs)
%medfilter. Median filter of the thickness map at lower resolution res
% with fs iterations within the GM.

  % fill-up
  Ymsk = Ygmt>0;
  Ygmt = cat_vol_median3(Ygmt,Ymsk,Ymsk);
  [~,I] = cat_vbdist(single(Ymsk)); Ygmt = Ygmt(I);

  % reduce resolution
  [Ygmtr,resR] = reduceMedian(Ygmt,vxs,res);
  Ymsk         = reduceMedian(Yp0, vxs,res); Ymsk = Ymsk>1 & Ymsk<3;

  % main median filter
  for i = 1:fs, Ygmtr = cat_vol_median3(Ygmtr,Ymsk); end

  % back to full resolution
  Ygmt  = cat_vol_resize(Ygmtr,'dereduceV',resR);
end
% ======================================================================
function [Yr,resR] = reduceMedian(Y,vxs,res)
%reduceMedian. Fast version of cat_vol_resize(Y,'reduceV',vxs,res,16,'median')
% for maps without zeros.
  [Yr,resR] = cat_vol_resize(Y,'reduceV',vxs,res,16,'nearest'); resR.interp = 'median'; % (linear dereduceV)
  ss = resR.vx_red; if all(ss==1), return; end
  % as cat_vol_resize: replicate the last slice of odd dimensions
  i  = arrayfun(@(d) [1:size(Y,d) repmat(size(Y,d),1,mod(size(Y,d),2)==1 && ss(d)>1)],1:3,'UniformOutput',false);
  Y  = Y(i{:});
  n  = floor(size(Y) ./ ss);
  Yr = zeros([n prod(ss)],'single'); k = 0;
  for i = 1:ss(1), for j = 1:ss(2), for l = 1:ss(3) %#ok<ALIGN>
    k = k + 1; Yr(:,:,:,k) = Y(i:ss(1):n(1)*ss(1), j:ss(2):n(2)*ss(2), l:ss(3):n(3)*ss(3));
  end, end, end
  Yr = median(Yr,4);
end
% ======================================================================

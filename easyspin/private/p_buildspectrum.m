% p_buildspectrum  Construct absorption spectrum from resonance data
%
%   spec = p_buildspectrum(Pos,Int,Wid,Template,xAxis,Exp,Opt)
%
%   Sums up the resonance lines of all transitions and orientations. Powder
%   data are first interpolated to a finer orientational grid.
%
%   Input:
%     Pos        line positions, same units as xAxis, one row per transition
%                and one column per orientation (crystals: one column per site
%                and orientation, all sites of the first orientation first);
%                NaN for missing resonances. If Opt.antipodes is true, the
%                second half of the columns is for the opposite directions of
%                the magnetic field, in the same order.
%     Int        line intensities, same size as Pos; [] for equal intensities
%     Wid        line widths (FWHM), same size as Pos; [] for spectra
%                without line broadening
%     Template   integrated line shape used for summation of lines: fields y,
%                x (center), lw (width), see lisum1i; [] for Gaussian
%     xAxis      sweep axis (row vector)
%     Exp        experiment structure, processed by p_gridsetup; uses
%                OriWeights, Ordering
%     Opt        options structure, processed by p_sampletype and p_gridsetup;
%                uses partiallyOrderedSample, R_L2S, nOctants, antipodes,
%                GridSymmetry, GridFrame, GridSize, GridParams, Smoothing,
%                separate, and allowNegIntensities (true if lines can be
%                emissive)
%
%   Output:
%     spec       absorption spectrum, integrated over orientations (phi,theta)
%                and over chi; a single row, unless Opt.separate requests one
%                row per transition (powders only), or one row per orientation
%                or site (crystals only)

function spec = p_buildspectrum(Pos,Int,Wid,Template,xAxis,Exp,Opt)

separateOutput = parseoption(Opt,'separate',{'','components','transitions','orientations','sites'});
separateTransitions = separateOutput==3;
separateOrientations = separateOutput==4;
separateSites = separateOutput==5;

nTransitions = size(Pos,1);
nPoints = numel(xAxis);

if isempty(Int), Int = ones(size(Pos)); end

% Opposite field directions n and -n give lines with the same positions and widths,
% but possibly different intensities. Reduce the data to n. Without ordering, n and -n are
% equally populated, so that only the average intensity matters. With ordering, keep the
% intensities for -n separately.
oppositeInt = Int;
if Opt.antipodes
  oppositeInt = Int(:,end/2+1:end);
  Int = Int(:,1:end/2);
  if ~Opt.partiallyOrderedSample
    Int = (Int + oppositeInt)/2;
  end
  Pos = Pos(:,1:end/2);
  Wid = Wid(:,1:end/2);
  Exp.OriWeights = 2*Exp.OriWeights(1:end/2);
end

% Default template: integrated Gaussian, zero-based with increment 1 (for lisum1i)
if isempty(Template)
  Template.x = 5e4;
  Template.lw = Template.x/2.5;  % <2e-9 at borders
  Template.y = gaussian(0:2*Template.x-1,Template.x,Template.lw,-1);
end

% Crystal or isotropic spectrum: sum of lines
%-------------------------------------------------------------------------------
if Opt.nOctants<0

  nOrientations = numel(Exp.OriWeights);
  nSites = max(size(Pos,2)/nOrientations,1);  % 1 if there are no resonances
  logmsg(1,'  summation of lines: %d orientations, %d sites, %d transitions',...
    nOrientations,nSites,nTransitions);

  if isempty(Wid), Wid = zeros(size(Pos)); end

  % Assign each line to a row of the output
  [iTrans,iSite,iOri] = ndgrid(1:nTransitions,1:nSites,1:nOrientations);
  if separateTransitions
    nRows = nTransitions; row = iTrans;
  elseif separateOrientations
    nRows = nOrientations; row = iOri;
  elseif separateSites
    nRows = nSites; row = iSite;
  else
    nRows = 1; row = ones(size(iTrans));
  end

  % Integral over chi and (phi,theta), for consistency with powder spectra
  weights = 2*pi*Exp.OriWeights(iOri(:))/nSites/nOrientations;
  Int = Int(:).*weights(:);

  spec = zeros(nRows,nPoints);
  for iRow = 1:nRows
    idx = row==iRow;
    spec(iRow,:) = lisum1i(Template.y,Template.x,Template.lw,Pos(idx),Int(idx),Wid(idx),xAxis);
  end
  return

end

% Powder
%-------------------------------------------------------------------------------
axialGrid = Opt.nOctants==0;
useProjection = isempty(Wid);

if separateTransitions
  spec = zeros(nTransitions,nPoints);
else
  spec = zeros(1,nPoints);
end

% Reject negative data, except for very small negative intensities due to
% numerical errors. Interpolation of intensities and widths does not
% introduce new negative values.
if ~Opt.allowNegIntensities && any(Int(:)<-1e-6*max(abs(Int(:))))
  error('Negative intensities encountered! Please report!');
end
if any(Wid(:)<0)
  error('Negative widths encountered! Please report!');
end

% Orientational grid for spectrum construction (phi and theta are in the grid
% frame). Without interpolation (factor 0 or 1), this is the grid of the peak data.
interpFactor = max(Opt.GridSize(2),1);
doInterpolation = interpFactor>1;
nKnots = (Opt.GridSize(1)-1)*interpFactor + 1;
[grid,tri] = sphgrid(Opt.GridSymmetry,nKnots);
phi = grid.phi;
theta = grid.theta;

% Corners and solid angles of grid segments or triangles. Solid angles sum to 4*pi.
if axialGrid
  idxCorners = [1:numel(theta)-1; 2:numel(theta)];
  weights = -diff(cos(theta))*4*pi;
  logmsg(1,'  %d segments, %d transitions',numel(weights),nTransitions);
else
  idxCorners = tri.idx.';
  weights = tri.areas;
  logmsg(1,'  %d triangles (%d orientations), %d transitions',numel(weights),numel(theta),nTransitions);
end

% Populations of n and -n for partially ordered samples. Normalize such that their sum is 1
% on average over the sphere.
if Opt.partiallyOrderedSample
  populations = gridpopulations(grid.vecs,Exp.Ordering,Opt);
  sumPop = sum(populations,1).';
  meanPop = sum(weights(:).'.*mean(sumPop(idxCorners),1))/(4*pi);
  if meanPop==0, error('User-supplied orientation distribution is all-zero.'); end
  populations = populations/meanPop;
end

% Interpolation modes for gridinterp (G global, L local; 1 linear, 3 cubic)
if doInterpolation
  % Set an option for the sparse tridiagonal matrix \ solver in global cubic
  % spline interpolation. This function needs some time, so it was taken
  % out of Matlab's original spline() function, which is called many times.
  spparms('autommd',0);
  if axialGrid, localMode = 'L3'; else, localMode = 'L1'; end
  if any(isnan(Pos(:)))  % global interpolation cannot handle missing resonances
    posMode = localMode;
  else
    posMode = 'G3';
  end
  logmsg(1,'  interpolation (factor %d): positions %s, intensities and widths %s',...
    interpFactor,posMode,localMode);
  interpPos = @(y)gridinterp(y,Opt.GridParams,phi,theta,posMode);
  interpLocal = @(y)gridinterp(y,Opt.GridParams,phi,theta,localMode);
else
  [interpPos,interpLocal] = deal(@(y)y);
  logmsg(1,'  no interpolation');
end

% If line widths are given, sum up broadened lines. Otherwise, project the
% segments or triangles onto the sweep axis, without line broadening.
if useProjection
  logmsg(1,'  triangle/segment projection');
else
  logmsg(1,'  summation of lines');
end

minBroadening = Inf;
sumBroadening = 0;

for iTrans = 1:nTransitions

  thisPos = interpPos(Pos(iTrans,:));
  thisInt = interpLocal(Int(iTrans,:));
  if Opt.partiallyOrderedSample
    thisOppositeInt = interpLocal(oppositeInt(iTrans,:));
    thisInt = populations(1,:).*thisInt + populations(2,:).*thisOppositeInt;
  end

  if ~useProjection
    thisWid = interpLocal(Wid(iTrans,:));
    [linePos,lineInt,lineWid,broadening] = ...
      gridlines(idxCorners,weights,thisPos,thisInt,thisWid,Opt.Smoothing);
    thisspec = lisum1i(Template.y,Template.x,Template.lw,linePos,lineInt,lineWid,xAxis);
    minBroadening = min(minBroadening,min(broadening));
    sumBroadening = sumBroadening + mean(broadening);
  elseif axialGrid
    thisspec = projectzones(thisPos,thisInt,weights,xAxis);
  else
    thisspec = projecttriangles(idxCorners,weights,thisPos,thisInt,xAxis);
  end
  thisspec = thisspec*(2*pi);  % integral over chi

  if separateTransitions
    spec(iTrans,:) = thisspec;
  else
    spec = spec + thisspec;
  end

end

if ~useProjection
  logmsg(1,'  Smoothness: overall %0.4g, worst %0.4g\n   (<0.5: probably bad, 0.5-3: ok, >3: overdone)',...
    sumBroadening/nTransitions,minBroadening);
end

end


%===============================================================================
% Relative populations of the grid directions n and the opposite directions -n in a
% partially ordered sample. Directions that are related by a rotation of the point group
% give the same spectrum. Each grid direction represents all of them, so their populations
% are added up.
%
%   vecs         grid directions n, in the grid frame, one per column
%   Ordering     ordering function, see orifun_M2L
%   populations  first row: n, second row: -n; not normalized
function populations = gridpopulations(vecs,Ordering,Opt)

% Rotations that map the grid region onto one half of the sphere. Together with -n, each
% direction is then covered exactly once. The grid region spans phi from 0 to maxPhi. For
% open phi intervals (see gridparam), maxPhi is the angle of the smallest rotation about z.
% For closed ones, it is half of this angle, and a C2 rotation about y is needed as well.
% Axial grids are a single meridian and only need the rotations about z.
closedPhi = Opt.GridParams(3);
maxPhi = Opt.GridParams(5);
axialGrid = Opt.nOctants==0;
if axialGrid
  nRotations = 72;  % approximates a continuous rotation
else
  nRotations = round((1+~closedPhi)*pi/maxPhi);
end
for k = nRotations:-1:1
  R(:,:,k) = erot(2*pi*k/nRotations,0,0);
end
if closedPhi && ~axialGrid
  C2y = diag([-1 1 -1]);
  R = cat(3,R,pagemtimes(R,C2y));
end

% Transform from grid frame to molecular frame (one page per rotation), and add up the
% populations of equivalent directions
vecsM = pagemtimes(pagemtimes(Opt.GridFrame.',R),vecs);
addpopulations = @(v)sum(reshape(orifun_M2L(Ordering,Opt.R_L2S{1},v),[],size(R,3)),2).';
populations = [addpopulations(vecsM); addpopulations(-vecsM)];

% The full-sphere grid already contains -n
if strcmp(Opt.GridSymmetry,'C1')
  populations(2,:) = 0;
end

end


%===============================================================================
% Represent each grid segment or triangle by a single line at its center. To
% avoid ripples in the spectrum, the line is broadened additionally if its width
% is comparable to or smaller than the spread of positions over the segment or
% triangle.
%
%   idxCorners  orientation indices of corners, one column per segment/triangle
%   weights     solid angles of segments/triangles
%   broadening  ratio of line width to position spread
function [linePos,lineInt,lineWid,broadening] = gridlines(idxCorners,weights,Pos,Int,Wid,Smoothing)

% Use column vectors, since indexing a row vector with a single column of corners
% (grid with only one segment or triangle) would return a row
Pos = Pos(:);
Int = Int(:);
Wid = Wid(:);

cornerPos = Pos(idxCorners);
linePos = mean(cornerPos,1);
lineInt = weights(:).'.*mean(Int(idxCorners),1);
lineWid = mean(Wid(idxCorners),1);
spread = max(cornerPos,[],1) - min(cornerPos,[],1);

% Empirical smoothing parameters
if size(idxCorners,1)==2  % segments
  c1 = 1.57246; c2 = 18.6348;
else  % triangles
  c1 = 2.8269; c2 = 42.6843;
end
broadening = lineWid./spread;
gam = 1./sqrt(c1*broadening.^2 + c2*broadening.^4);
gam(isinf(gam)) = 0;
lineWid = lineWid.*(1 + Smoothing*gam);

end

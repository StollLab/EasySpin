% Symmetry determination and orientational grid
%
% requires
%   Sys (only for automatic determination of the grid symmetry)
%   Exp.SampleFrame (for crystals)
%   Exp.lightBeam (optional)
%   Opt.disorderedSample (required)
%   Opt.partiallyOrderedSample (required)
%   Opt.GridSymmetry (optional)
%   Opt.GridFrame (optional)
%   Opt.GridSize
%
% sets
%   for all samples
%     Exp.OriWeights
%     Opt.nOctants
%     Opt.antipodes
%   for disordered and partially ordered samples:
%     Exp.MolFrame
%     Exp.phi
%     Exp.theta
%     Opt.GridSymmetry
%     Opt.GridFrame
%     Opt.GridParams
%
% The grid covers a region that represents all directions n of the magnetic field in
% the molecular frame, given the symmetry of everything that is fixed in this frame:
% Hamiltonian, line widths, non-equilibrium state, and transition dipole moment. The
% opposite directions -n are left out, since they give the same spectrum, unless the
% non-equilibrium state is not time-even. In this case, Opt.antipodes is true, and the
% fields in Exp list all -n after all n, in the same order. Opt.GridParams describes the
% region of n. If intensities are linear in the state, -n can be avoided by calling this
% function with the time-even part of the state (see timeevenstate).
%
% A user-specified grid is used as given.

function [Exp,Opt,nOrientations] = p_gridsetup(Sys,Exp,Opt)

logmsg(1,'-grid/orientations-------------------------------------');

Opt.antipodes = false;  % true if the grid includes opposite directions


% Crystal sample
%----------------------------------------------------------------------
isCrystalSample = ~Opt.disorderedSample && ~Opt.partiallyOrderedSample;
if isCrystalSample
  % Validate size of Exp.SampleFrame
  [nOrientations,nCols] = size(Exp.SampleFrame);
  if nCols~=3
    error('Exp.SampleFrame must be a Nx3 array, yours is %dx%d.',nOrientations,nCols);
  end
  if isfield(Exp,'SampleRotation') && ~isempty(Exp.SampleRotation)
    nOrientations = nOrientations*numel(Exp.SampleRotation{2});
  end
  
  Opt.nOctants = -2;
  
  Exp.OriWeights = ones(1,nOrientations)*4*pi;
  % for consistency with powder sims (factor from integral over phi and theta)
  
  if nOrientations==1, plural = ''; else, plural = 's'; end
  logmsg(1,'  crystal sample, %d orientation%s',nOrientations,plural);
  return
end


% Disordered or partially ordered sample
%----------------------------------------------------------------------

logmsg(1,'  disordered sample (randomly oriented centers)');

% If GridSymmetry and GridFrame are provided, both need to be given.
userGridSymmetry = ~isempty(Opt.GridSymmetry);
userGridFrame = ~isempty(Opt.GridFrame);
if xor(userGridSymmetry,userGridFrame)
  error('Opt.GridSymmetry and Opt.GridFrame must both be provided together or both be empty.');
end

% Set grid symmetry group
if ~userGridSymmetry
  if Opt.disorderedSample
    [Sys,err] = validatespinsys(Sys);
    error(err);
    % The transition dipole moment affects the spectrum only with photoselection
    if ~isfield(Exp,'lightBeam') || isempty(Exp.lightBeam)
      Sys.tdm = [];
    end
    [Opt.GridSymmetry,Opt.GridFrame] = syssymm(Sys);
    [~,isTimeEven] = timeevenstate(Sys);
    Opt.antipodes = ~isTimeEven;
  else
    % Use Ci grid symmetry for partially ordered samples (since symmetry
    % of ordering function is unknown)
    Opt.GridSymmetry = 'Ci';
    Opt.GridFrame = [0 0 0];
  end
  msg = '  grid: automatically determined grid symmetry and frame';
else
  msg = '  grid: user-specified grid symmetry and frame';
end
logmsg(1,msg);

if Opt.partiallyOrderedSample && ~strcmp(Opt.GridSymmetry,'Ci')
  error('For partially ordered samples, Ci grid symmetry is required.');
end

% Convert Euler angles to rotation matrix
if numel(Opt.GridFrame)==3
  Opt.GridFrame = erot(Opt.GridFrame);
end

% Display grid symmetry group and grid frame orientation
tiltedFrame = ~isequal(Opt.GridFrame,eye(3));   % test for identity matrix
if tiltedFrame, msg = 'tilted'; else, msg = 'non-tilted'; end
logmsg(1,'  grid: symmetry %s, %s frame',Opt.GridSymmetry,msg);
if tiltedFrame
  msg = '  grid: frame orientation in molecular frame (Euler angles, deg):\n    [%s]';
  logmsg(1,msg,sprintf('%0.3f ',eulang(Opt.GridFrame,true)*180/pi));
end

% Get spherical grid
grid = sphgrid(Opt.GridSymmetry,Opt.GridSize(1));
Vecs = grid.vecs;
Opt.nOctants = grid.nOctants;
Opt.GridParams = [size(Vecs,2),Opt.GridSize(1),grid.closedPhi,grid.nOctants,grid.maxPhi];
Exp.OriWeights = grid.weights;

% Append opposite directions
if Opt.antipodes
  Vecs = [Vecs -Vecs];
  Exp.OriWeights = [grid.weights grid.weights]/2;
end

% Transform grid vectors to molecular frame representation, convert to
% polar angles, and store in Exp.MolFrame
[Exp.phi,Exp.theta] = vec2ang(Opt.GridFrame.'*Vecs);
chi = zeros(size(Exp.theta));
Exp.MolFrame = [-chi; -Exp.theta; -Exp.phi].';
nOrientations = numel(Exp.phi);

% Display information about orientational grid
switch grid.nOctants
  case -1, str = 'north pole (single point)';
  case 0, str = 'a quarter of a meridian';
  case 4, str = 'upper hemisphere';
  case 2, str = 'half of upper hemisphere';
  case 8, str = 'full sphere';
  case 1, str = sprintf('%d octant of the upper hemisphere, maxPhi = %g*pi',Opt.nOctants,grid.maxPhi/pi);
  otherwise
    error('Unsupported number %d of grid octants.',Opt.nOctants);
end
if Opt.antipodes, str = [str ', and opposite directions']; end
logmsg(1,'  integration region: %s',str);

if nOrientations==1, plural = ''; else, plural = 's'; end
logmsg(1,'  %d orientation%s (GridSize = %d)',nOrientations,plural,Opt.GridSize(1));

end

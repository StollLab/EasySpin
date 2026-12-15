% Symmetry determination and orientational grid
%
% requires
%   Sys (for hamsymm() call)
%   Sys.initState (optional)
%   Exp.SampleFrame (for crystals)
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
%   for disordered samples:
%     Exp.MolFrame
%     Exp.phi
%     Exp.theta
%     Exp.tri
%     Opt.GridSymmetry
%     Opt.GridFrame
%     Opt.GridParams

function [Exp,Opt,nOrientations] = p_gridsetup(Sys,Exp,Opt)

logmsg(1,'-grid/orientations-------------------------------------');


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
    % Determine grid symmetry from Hamiltonian symmetry
    [Opt.GridSymmetry,Opt.GridFrame] = hamsymm(Sys);
    nonEquiPops = isfield(Sys,'initState') && ~isempty(Sys.initState);
    if nonEquiPops && ~strcmp(Opt.GridSymmetry,'C1')
      % The non-equilibrium state can have lower symmetry than the Hamiltonian
      HamSymmetry = Opt.GridSymmetry;
      Opt.GridSymmetry = reducesymmetry(HamSymmetry,Opt.GridFrame,Sys);
      if ~strcmp(Opt.GridSymmetry,HamSymmetry)
        logmsg(1,'  Hamiltonian symmetry is %s, non-equilibrium state given in Sys.initState\n   -> reducing symmetry to %s.',HamSymmetry,Opt.GridSymmetry);
      end
    end
  else
    % Use Ci grid symmetry for partially ordered samples (since symmetry
    % of ordering function is unknown)
    if isempty(Opt.GridSymmetry)
      Opt.GridSymmetry = 'Ci';
      Opt.GridFrame = [0 0 0];
    end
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
[grid,tri] = sphgrid(Opt.GridSymmetry,Opt.GridSize(1));
Vecs = grid.vecs;
Opt.nOctants = grid.nOctants;
Exp.OriWeights = grid.weights;
Exp.tri = tri;

% Transform grid vectors to molecular frame representation, convert to
% polar angles, and store in Exp.MolFrame
[Exp.phi,Exp.theta] = vec2ang(Opt.GridFrame.'*Vecs);
chi = zeros(size(Exp.theta));
Exp.MolFrame = [-chi; -Exp.theta; -Exp.phi].';
nOrientations = numel(Exp.phi);

Opt.GridParams = [nOrientations,Opt.GridSize(1),grid.closedPhi,Opt.nOctants,grid.maxPhi];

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
logmsg(1,'  integration region: %s',str);

if nOrientations==1, plural = ''; else, plural = 's'; end
logmsg(1,'  %d %s (GridSize = %d)',nOrientations,plural,Opt.GridSize(1));

end


%===============================================================================
% reducesymmetry   Reduce symmetry to account for non-equilibrium state
%
%   symmetry = reducesymmetry(HamSymmetry,R_M2S,Sys)
%
% Returns the point group of the Hamiltonian, HamSymmetry, if the state in
% Sys.initState has this symmetry as well. Otherwise, returns a subgroup that applies
% to both. The rows of R_M2S are the axes of the symmetry frame of the Hamiltonian.

function symmetry = reducesymmetry(HamSymmetry,R_M2S,Sys)

[Sys,err] = validatespinsys(Sys);
error(err);

% Candidate point groups in the same symmetry frame, from high to low symmetry
switch HamSymmetry
  case {'Dinfh','D2h'}  % D2h is always used for axial Hamiltonians
    candidates = {'D2h','C2h','Ci'};
  case {'D4h','D6h','Th','Oh','O3'}
    candidates = {HamSymmetry,'D2h','C2h','Ci'};
  case {'C4h','C6h'}
    candidates = {HamSymmetry,'C2h','Ci'};
  otherwise
    candidates = {HamSymmetry,'Ci'};
end

% States defined via the eigenstates of the Hamiltonian have its full symmetry
if ~strcmp(Sys.initState{2},'uncoupled')
  symmetry = candidates{1};
  return
end

% Density matrix (nuclei are left out if the state is given for the electrons only)
rho = Sys.initState{1};
Spins = Sys.S;
if length(rho)~=prod(2*Spins+1)
  rho = initstate(Sys);
  Spins = Sys.Spins;
elseif isvector(rho)
  rho = diag(rho);
end
isInvariant = @(rho1) norm(rho1-rho,'fro') <= 1e-8*norm(rho,'fro');

% Total angular momentum operators, in molecular frame
[Jx,Jy,Jz] = deal(0);
for iSpin = 1:numel(Spins)
  Jx = Jx + full(sop(Spins,[iSpin,1]));
  Jy = Jy + full(sop(Spins,[iSpin,2]));
  Jz = Jz + full(sop(Spins,[iSpin,3]));
end

% All point groups except C1 include inversion of the magnetic field, which
% corresponds to time reversal of the state. The time reversal operator is Y*K, with
% complex conjugation K.
Y = expm(-1i*pi*Jy);
if ~isInvariant(Y*conj(rho)*Y')
  symmetry = 'C1';
  return
end

% Find first point group for which the state is invariant under all rotations
for c = 1:numel(candidates)
  symmetry = candidates{c};
  rotations = generators(symmetry);
  hasSymmetry = true;
  for r = 1:size(rotations,1)
    n = rotations(r,1:3)*R_M2S;  % rotation axis, in molecular frame
    n = n/norm(n);
    angle = rotations(r,4)*pi/180;  % rad
    U = expm(-1i*angle*(n(1)*Jx+n(2)*Jy+n(3)*Jz));
    hasSymmetry = hasSymmetry && isInvariant(U*rho*U');
  end
  if hasSymmetry, return; end
end

end


%===============================================================================
% Rotations that, together with inversion, generate a point group. Each row contains
% the rotation axis (in the symmetry frame) and the rotation angle (in degrees).

function rotations = generators(pointGroup)

Cn = @(n) [0 0 1 360/n];  % n-fold axis along z
C2x = [1 0 0 180];
C2y = [0 1 0 180];
C3d = [1 1 1 120];

switch pointGroup
  case 'Ci',  rotations = zeros(0,4);
  case 'C2h', rotations = Cn(2);
  case 'D2h', rotations = [Cn(2); C2x];
  case 'C4h', rotations = Cn(4);
  case 'D4h', rotations = [Cn(4); C2x];
  case 'S6',  rotations = Cn(3);
  case 'D3d', rotations = [Cn(3); C2y];
  case 'C6h', rotations = Cn(6);
  case 'D6h', rotations = [Cn(6); C2x];
  case 'Th',  rotations = [Cn(2); C2x; C3d];
  case 'Oh',  rotations = [Cn(4); C2x; C3d];
  case 'O3',  rotations = [0 0 1 50.7; C3d];  % not a multiple of 360/n for small n
end

end

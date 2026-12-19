% orisel  Orientation selection 
%
%   orisel(Sys,Exp)
%   orisel(Sys,Exp,Opt)
%   Weights = ...
%   [Weights,Trans] = ...
%
%   Calculates weights for orientation selectivity.
%
%   Input:
%   - Sys    spin system
%   - Exp    experimental parameters
%      Field         magnetic field [mT]
%      mwFreq        spectrometer frequency [GHz]
%      ExciteWidth   FWHM excitation bandwidth [MHz], combined with Sys.lwAnisoG
%      Orientations  [phi;theta]
%   - Opt    options structure
%      GridSize      grid size
%      GridSymmetry  grid symmetry, e.g. C1, Ci, D2h, or Dinfh
%      GridFrame     grid frame orientation in the molecular frame, as Euler
%                    angles (in radians) or as rotation matrix (as from hamsymm)
%
%   Output:
%   - Weights   vector of selectivity weights, one per orientation
%   - Trans     list of transitions included
%
%   If the function is called with no output arguments,
%   the selectivity weights are plotted.

% Syntax with 2 output arguments is undocumented since 2.2.0

function varargout = orisel(Sys,Exp,Options)

if nargin==0, help(mfilename); return; end

warning(chkmlver);

if nargin<3, Options = struct; end

% Process spin system.
%----------------------------------------------------------------------
[Sys,err] = validatespinsys(Sys);
error(err);

% Process Parameters.
%----------------------------------------------------------------------
DefaultExp.mwFreq = NaN;
DefaultExp.Field = NaN;
DefaultExp.ExciteWidth = Inf;
DefaultExp.Orientations = [];

if ~isfield(Exp,'Field'), error('Exp.Field is missing!'); end
if ~isfield(Exp,'mwFreq'), error('Exp.mwFreq is missing!'); end
if ~isfield(Exp,'ExciteWidth'), error('Exp.ExciteWidth is missing!'); end

Exp = adddefaults(Exp,DefaultExp);

if any(Sys.lwAnisoG+Exp.ExciteWidth<=0)
  error('Sys.lwAnisoG or Exp.ExciteWidth must be positive!');
end

mwFreq = Exp.mwFreq*1e3; % GHz -> MHz

% Process Options
%-----------------------------------------------------------------------
DefaultOptions.GridSize = 46; % same as in salt and nucfrq2d
DefaultOptions.GridSymmetry = '';
DefaultOptions.GridFrame = [];
DefaultOptions.Display = (nargout==0);

DefaultOptions.AveragedIntensity = true;

Options = adddefaults(Options,DefaultOptions);

if ~isempty(Exp.Orientations)
  Orientations = Exp.Orientations;
  phi = Orientations(1,:);
  theta = Orientations(2,:);
else
  if isempty(Options.GridSymmetry)
    if ~isempty(Options.GridFrame)
      error('If Opt.GridFrame is given, Opt.GridSymmetry must be given as well.');
    end
    % Use the same grid as salt, which includes the symmetry of the line widths. The
    % transition dipole moment is not relevant without photoselection.
    SymmSys = Sys;
    SymmSys.tdm = [];
    [Options.GridSymmetry,GridFrame] = syssymm(SymmSys);
  elseif isempty(Options.GridFrame)
    GridFrame = eye(3);
  elseif numel(Options.GridFrame)==3
    GridFrame = erot(Options.GridFrame);
  else
    GridFrame = Options.GridFrame;
  end
  SymmGroup = Options.GridSymmetry;
  if Options.Display
    % no open phi intervals, since triangulation only works for closed ones
    gridopt = 'c'; 
  else
    gridopt = '';
  end
  [grid,tri] = sphgrid(SymmGroup,Options.GridSize,gridopt);
  Vectors = grid.vecs;
  [phi,theta] = vec2ang(GridFrame.'*Vectors);  % transform to molecular frame
  Orientations = [phi; theta];
end

[nAngles,nOrientations] = size(Orientations);
switch nAngles
  case 2
    Orientations(3,end) = 0;
  case 3
    % don't do anything
  otherwise
    error('Orientations array has wrong size, should be 2xn or 3xn.');
end


%-----------------------------------------------------------------------
% Prepare Hamiltonian and get state space dimension
[H0,muxM,muyM,muzM] = ham(Sys);
N = length(H0);

% Transition map and level indices
Transitions = nchoosek(1:N,2);
u = Transitions(:,1);
v = Transitions(:,2);
uv = u+(v-1)*N;
nTransitions = numel(u);

% Pre-calculate
fac = 1/sqrt(2*log(2));

if isfinite(Exp.ExciteWidth)

  Weights = zeros(nOrientations,nTransitions);
  % Pre-calculate width info
  exc2 = Exp.ExciteWidth^2;
  lwAnisoG2 = Sys.lwAnisoG.^2;
  one = ones(1,nOrientations);
  vec = ang2vec(Orientations(1,:),Orientations(2,:)).';
  GammaWidth = fac*sqrt(sum(vec.^2.*lwAnisoG2(one,:),2) + exc2(one,1));
  
  % Calculate weights for all orientations and all transitions
  for iOri = 1:nOrientations
    [xLab,yLab,zLab] = erot(phi(iOri),theta(iOri),0,'rows');
    muxL = xLab(1)*muxM + xLab(2)*muyM + xLab(3)*muzM;
    muyL = yLab(1)*muxM + yLab(2)*muyM + yLab(3)*muzM;
    muzL = zLab(1)*muxM + zLab(2)*muyM + zLab(3)*muzM;
    % Eigenvalues
    [V,E] = eig(H0 - Exp.Field*muzL);
    E = diag(E);
    
    if Options.AveragedIntensity
      TransitionRate = (abs(V'*muxL*V).^2 + abs(V'*muyL*V).^2)/2;
    else
      TransitionRate = abs(V'*muxL*V).^2;
    end

    % Orientation selectivity weights: Gaussian excitation window averaged
    % over the inhomogeneous EPR line, giving the fraction of spin packets
    % excited (ExciteWidth/lw, lw = total FWHM)
    xi = (abs(E(v)-E(u))-mwFreq)/GammaWidth(iOri);
    excitedFraction = fac*Exp.ExciteWidth/GammaWidth(iOri);
    Weights(iOri,:) = (excitedFraction * TransitionRate(uv) .* exp(-2*xi.^2)).';
  end

else
  
  Weights = ones(nOrientations,nTransitions);

end

if Options.Display
  if isempty(Exp.Orientations)
    if strcmp(SymmGroup,'Dinfh')
      plot(theta*180/pi,sum(Weights,2));
      xlabel('theta [deg]');
      ylabel('weights [a.u.]');
    else
      trisurf(tri.idx,vec(:,1),vec(:,2),vec(:,3),sum(Weights,2));
      view([130 40]);
      c = caxis; c(1) = 0; caxis(c); %#ok (caxis was renamed clim in R2022a)
      shading flat
      axis equal
      colorbar;
      xlabel('x_{M}');
      ylabel('y_{M}');
      zlabel('z_{M}');
    end
  else
    disp('Cannot plot orientation selection for a user-supplied set of orientations.');
  end
end

switch nargout
  case 1, varargout = {sum(Weights,2)};
  case 2, varargout = {Weights,Transitions};
end

end

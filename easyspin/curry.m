% curry  Computation of magnetometry data (magnetic moment, susceptibility)
%
%   curry(Sys,Exp)
%   curry(Sys,Exp,Opt)
%   ... = curry(...)
%
%    Calculates the magnetic moment, the molar static magnetic
%    susceptibility and related quantities of a sample for given values of
%    applied magnetic field and temperature.
%
%    Input:
%      Sys    spin system
%        .TIP          temperature-independent molar susceptibility
%                      (in SI units, m^3 mol^-1), not added if Opt.Spins
%                      is given
%
%      Exp    experimental parameter
%        .Field        list of field values (mT)
%        .Temperature  list of temperatures (K)
%
%      Opt    calculation options
%        .Output    string of keywords defining the outputs
%                   'mu'        single-center magnetic moment along field
%                   'mumol'     molar magnetic moment (magnetization) along field
%                   'muBM'      single-center magnetic moment along field,
%                                 as multiple of Bohr magnetons
%                   'mueff'     effective magnetic moment (unitless)
%                   'chi'       single-center magnetic susceptibility,
%                                 component along field
%                   'chimol'    molar magnetic susceptibility,
%                                 component along field
%                   'chimolT'   chimol times temperature
%                   '1/chimol'  inverse of chimol
%                   The default is 'muBM chimol'.
%        .Units     'SI' (for SI units, default) or 'CGS' (for CGS-emu units)
%        .Method    calculation method, 'operator' (default) or
%                   'partitionfunction'
%        .GridSize  grid size for powder average
%        .Spins     electron spin indices, for spin-selective calculation:
%                   the outputs are the contributions of these electron
%                   spins, calculated with the full spin system
%        .deltaB    field step to use to calculate susceptibility (mT)
%
%
%    Output depends on the settings in Opt.Output. If Opt.Output is not given,
%    two outputs are provided:
%      muzBM    magnetic moment along zL axis, as multiple of Bohr magnetons
%                 (value is the same in SI and CGS-emu)
%      chimol   molar susceptibility, zLzL component, in SI units (m^3 mol^-1)
%
%    The size of outputs is nB x nT, where nB is the number of field values in
%    Exp.Field and nT is the number of temperature values in Exp.Temperature.
%
%   If no output argument is given, the computed data are plotted. For a
%   single field and temperature, the values are printed instead.

function varargout = curry(Sys,Exp,Opt)

if nargin==0, help(mfilename); return; end

% Check expiry date
error(eschecker('internal'));

% Check Matlab version
warning(chkmlver);

% Get time for performance report at the end
startTime = tic;

if nargin<2, Exp = struct; end
if nargin<3, Opt = struct; end
if nargin>3
  error('Up to three input arguments are possible. You gave %d.',nargin);
end

if ~isstruct(Opt)
  error('Opt (third input argument) must be a structure or a string.');
end

if ~isfield(Opt,'Verbosity'), Opt.Verbosity = 0; end
logmsg(Opt.Verbosity);

if logmsg>=1, logmsg(1,'=begin=curry======%s=================',char(datetime)); end

doPlot = (nargout==0);

% Spin system
%-------------------------------------------------------------------------------
logmsg(1,'Spin system');
if iscell(Sys)
  error('curry does not support calculations with multiple components.');
end
if ~isfield(Sys,'TIP')
  Sys.TIP = 0;  % in SI units (m^3 mol^-1)
end

% Experimental parameters
%-------------------------------------------------------------------------------
logmsg(1,'Experimental parameters');

% Supply defaults
DefaultExp.SampleFrame = [];
DefaultExp.CrystalSymmetry = [];
DefaultExp.MolFrame = [];
DefaultExp.SampleRotation = [];
DefaultExp.Ordering = [];
Exp = adddefaults(Exp,DefaultExp);

% Check for obsolete fields
if isfield(Exp,'Orientations')
  error('Exp.Orientations is no longer supported, use Exp.SampleFrame instead.');
end
if isfield(Exp,'CrystalOrientation')
  error('Exp.CrystalOrientation is no longer supported, use Exp.SampleFrame instead.');
end

% Photoselection is not supported
if isfield(Exp,'lightBeam') && ~isempty(Exp.lightBeam)
  error('Photoselection (via Exp.lightBeam) is not supported.')
end

% Field
if ~isfield(Exp,'Field')
  Exp.Field = 0;
  disp('Exp.Field is missing, assuming zero field.');
end
B = Exp.Field/1e3;  % magnetic field, T
nFields = numel(B);
logmsg(1,'  number of field values: %d',nFields);

% Temperature
if ~isfield(Exp,'Temperature')
  error('Exp.Temperature is missing.');
end

T = reshape(Exp.Temperature,1,[]);  % temperature, K
nTemperatures = numel(T);
logmsg(1,'  number of temperature values: %d',nTemperatures);

if any(T<0)
  error('Negative temperatures are not possible.')
end

% Detect sample type (disordered, partially ordered, crystal)
[Exp,Opt] = p_sampletype(Exp,Opt);
disorderedSample = Opt.disorderedSample;
crystalSample = Opt.crystalSample;

if Opt.partiallyOrderedSample
  error('Partially ordered samples are not supported in curry().');
end

if disorderedSample
  logmsg(1,'  powder calculation');
else
  logmsg(1,'  crystal calculation');
end


% Options
%-------------------------------------------------------------------------------
logmsg(1,'Options');

% Obsolete options
if isfield(Opt,'nKnots')
  error('Options.nKnots is obsolete. Use Options.GridSize instead, e.g. Options.GridSize = 91.');
end

if ~isfield(Opt,'GridSize')
  Opt.GridSize = 10;
end
logmsg(1,'  grid size: %d',Opt.GridSize);
if ~isfield(Opt,'GridSymmetry')
  Opt.GridSymmetry = [];  % needed for p_gridsetup
end
if ~isfield(Opt,'GridFrame')
  Opt.GridFrame = [];  % needed for p_gridsetup
end
if ~isfield(Opt,'deltaB')
  Opt.deltaB = 1;  % mT
end
dB = Opt.deltaB*1e-3;  % mT -> T

% Parse output quantity list in Opt.Output
if ~isfield(Opt,'Output')
  switch nargout
    case 0
      Opt.Output = '';
    case 1
      Opt.Output = 'muBM';
    case 2
      Opt.Output = 'muBM chimol';
    otherwise
      error('Incorrect number of outputs (1 or 2 expected if Opt.Output is not given.');
  end
end
logmsg(1,'  output: %s',Opt.Output);

calculateMu = nargout==0;
calculateChi = nargout==0 || nargout>1;
calculateMuVec = false;
if ~isempty(Opt.Output)
  keywords = textscan(Opt.Output,'%s');
  keywords = keywords{1};
else
  keywords = {};
end
for k = 1:numel(keywords)
  switch keywords{k}
    case 'mu', calculateMu = true;
    case 'mumol', calculateMu = true;
    case 'muBM', calculateMu = true;
    case 'mueff', calculateChi = true;
    case 'muvec', calculateMu = true; calculateMuVec = true;
    case 'chi', calculateChi = true;
    case 'chimol', calculateChi = true;
    case 'chimolT', calculateChi = true;
    case '1/chimol', calculateChi = true;
    otherwise
      error('''%s'' keyword in Opt.Output is not known.',keywords{k});
  end
end
logmsg(1,'  number of outputs: %d',numel(keywords));

if calculateMuVec && doPlot
  error('Cannot plot results when calculating full magnetic moment vector.');
end

% Parse unit system in Opt.Units
if ~isfield(Opt,'Units')
  Opt.Units = 'SI';
end
switch upper(Opt.Units)
  case 'SI', useCGSunits = false;
  case 'CGS', useCGSunits = true;
  otherwise
    error('Unknown units ''%s'' in Opt.Units. Use either ''SI'' or ''CGS''.',...
      Opt.Units);
end
logmsg(1,' units: %s',upper(Opt.Units));

% Parse calculation method in Opt.Method
if ~isfield(Opt,'Method')
  Opt.Method = 'operator';
end
switch lower(Opt.Method)
  case 'operator'
    useOperatorMethod = true;
  case 'partitionfunction'
    useOperatorMethod = false;
  otherwise
    error('Opt.Method can be ''operator'' or ''partitionfunction''!');
end
logmsg(1,'  calculation method: %s',Opt.Method);

% Spin indices for spin-selective magnetic moment calculation
if ~isfield(Opt,'Spins')
  Opt.Spins = [];
elseif ~isempty(Opt.Spins)
  [fullSys,err] = validatespinsys(Sys);
  error(err);
  nElectrons = fullSys.nElectrons;
  if any(Opt.Spins<1) || any(Opt.Spins>nElectrons) || any(mod(Opt.Spins,1))
    error('Opt.Spins must contain electron spin indices between 1 and %d.',nElectrons);
  end
  if numel(unique(Opt.Spins))<numel(Opt.Spins)
    error('Opt.Spins must not contain duplicate spin indices.');
  end
  if ~useOperatorMethod
    error('To use Opt.Spins, you must use Opt.Method = ''operator''.');    
  end
end


% Set up Hamiltonian and magnetic dipole moment operators
%-------------------------------------------------------------------------------
% zero-field Hamiltonian H0 (MHz)
% magnetic dipole moment operators muOpxM, muOpyM, muOpzM (MHz/mT) of the
%   full spin system, which define the Zeeman Hamiltonian
% observed magnetic dipole moment operators obsOpxM, obsOpyM, obsOpzM (MHz/mT),
%   which are restricted to the electron spins in Opt.Spins if given
%   all are in the molecular frame
logmsg(1,'-Hamiltonian-------------------------------------------')
[H0,muOpxM,muOpyM,muOpzM] = ham(Sys);
if isempty(Opt.Spins)
  obsOpxM = muOpxM;
  obsOpyM = muOpyM;
  obsOpzM = muOpzM;
else
  [obsOpxM,obsOpyM,obsOpzM] = ham_ez(Sys,Opt.Spins);
end

% Zero-field spin Hamiltonian
H0 = H0*1e6*planck; % MHz -> J

% Magnetic-dipole operators, in molecular frame
c = 1e6*1e3*planck;  % conversion factor, MHz/mT -> J/T
muOpxM = muOpxM*c;  % MHz/mT -> J/T
muOpyM = muOpyM*c;  % MHz/mT -> J/T
muOpzM = muOpzM*c;  % MHz/mT -> J/T
obsOpxM = obsOpxM*c;  % MHz/mT -> J/T
obsOpyM = obsOpyM*c;  % MHz/mT -> J/T
obsOpzM = obsOpzM*c;  % MHz/mT -> J/T

% Set up sample orientations
%-------------------------------------------------

[Exp,Opt,~] = p_gridsetup(Sys,Exp,Opt);

% Process crystal orientations, crystal symmetry, and frame transforms
[Orientations,nOrientations,nSites,~] = p_crystalorientations(Exp,Opt);
Exp.OriWeights = Exp.OriWeights/4/pi;

% Initialize output arrays
muz = zeros(nFields,nTemperatures);
if calculateMuVec
  mux = zeros(nFields,nTemperatures);
  muy = zeros(nFields,nTemperatures);
end
if calculateChi
  chizz = zeros(nFields,nTemperatures);
end

% Calculation of magnetic moment and susceptibility
%-------------------------------------------------------------------------------
% All calculations are done in the molecular frame.

% Define utility functions
calcmu = @(Vecs,muOp,pop) real(diag(Vecs'*muOp*Vecs)).'*pop;
getmuproj = @(nM) nM(1)*muOpxM + nM(2)*muOpyM + nM(3)*muOpzM;
getobsproj = @(nM) nM(1)*obsOpxM + nM(2)*obsOpyM + nM(3)*obsOpzM;

% Orientation loop
logmsg(1,'-orientation loop--------------------------------------')
if crystalSample
  logmsg(1,'  looping over %d orientations and %d sites',nOrientations/nSites,nSites);
else
  logmsg(1,'  looping over %d orientations',nOrientations)
end
for iOri = 1:nOrientations
  [xL_M,yL_M,zL_M] = erot(Orientations(iOri,:),'rows');
  
  % Projection of magnetic moment operators onto lab-frame axes
  % (field direction is along z axis of lab frame, zL)
  muOpzL = getmuproj(zL_M);  % J/T, for Zeeman Hamiltonian
  obsOpzL = getobsproj(zL_M);  % J/T, for expectation values
  if calculateMuVec
    obsOpxL = getobsproj(xL_M);  % J/T
    obsOpyL = getobsproj(yL_M);  % J/T
  end
  
  for iB = 1:nFields
    
    if useOperatorMethod
      
      % Calculate mu with magnetic-moment operators, chi as numerical derivative
      %-------------------------------------------------------------------------
      [V,E] = eig(H0 - B(iB)*muOpzL);
      populations = thermalpopulations(diag(E),T);
      
      % Calculate expectation value of zL-component of magnetic moment
      % for each spin state and do population average
      muz_ = calcmu(V,obsOpzL,populations);
      if calculateMuVec
        mux_ = calcmu(V,obsOpxL,populations);
        muy_ = calcmu(V,obsOpyL,populations);
      end
      
      if calculateChi
        
        % Solve eigenproblem at slightly higher field
        B_ = B(iB) + dB;
        [V,E] = eig(H0 - B_*muOpzL);
        populations = thermalpopulations(diag(E),T);
        
        % Calculate population-weighted average.
        muz2_ = calcmu(V,obsOpzL,populations);
        
        % Calculate zz component of susceptibility tensor as numerical
        % derivative of muz.
        chizz_ = (muz2_-muz_)/dB;
        
      end
      
    else
      
      % Calculate mu and chi as derivatives of the free energy F = -kT ln(Z)
      %-------------------------------------------------------------------------
      F1 = freeenergy(eig(H0 - (B(iB)-dB)*muOpzL),T);
      F3 = freeenergy(eig(H0 - (B(iB)+dB)*muOpzL),T);
      if calculateChi
        F2 = freeenergy(eig(H0 - B(iB)*muOpzL),T);
      end
      
      % Calculate mu = -dF/dB via symmetric difference quotient.
      if calculateMu
        muz_ = -(F3-F1)/(2*dB);
      end
      
      % Calculate chi = -d^2F/dB^2 via symmetric second difference quotient.
      if calculateChi
        chizz_ = -(F3-2*F2+F1)/dB^2;
      end
      
    end
    
    % Accumulate
    if crystalSample
      w = 1/nSites;
    else
      w = Exp.OriWeights(iOri);
    end
    if calculateMu
      muz(iB,:) = muz(iB,:) + w*muz_;
    end
    if calculateMuVec
      mux(iB,:) = mux(iB,:) + w*mux_;
      muy(iB,:) = muy(iB,:) + w*muy_;
    end
    if calculateChi
      chizz(iB,:) = chizz(iB,:) + w*chizz_;
    end
    
  end % loop over field values
  
end % loop over orientations


% Unit conversions
%-------------------------------------------------------------------------------
logmsg(1,'  performing unit conversions')
if calculateMu
  muz_SI = muz;  % single-center magnetic moment, SI units
  if useCGSunits
    muz_CGS = muz_SI/1e-3;  % single-center magnetic moment, CGS-emu units
  end
end
if calculateMuVec
  mux_SI = mux;  % single-center magnetic moment, SI units
  muy_SI = muy;  % single-center magnetic moment, SI units
  if useCGSunits
    mux_CGS = mux_SI/1e-3;  % single-center magnetic moment, CGS-emu units
    muy_CGS = muy_SI/1e-3;  % single-center magnetic moment, CGS-emu units
  end
end
if calculateChi
  chizz_SI = chizz*mu0;  % single-center SI
  if isempty(Opt.Spins)
    chizz_SI = chizz_SI + Sys.TIP/avogadro;  % add TIP, not part of spin contributions
  end
  if useCGSunits
    chizz_CGS = chizz_SI/(4*pi*1e-6);  % SI -> CGS-emu unit conversion
  end
end


%-------------------------------------------------------------------------------
% Graphical plotting
%-------------------------------------------------------------------------------
if doPlot

  % Quantities to plot (nFields x nTemperatures), in the selected units
  if useCGSunits
    mumol = muz_CGS*avogadro;
    chimol = chizz_CGS*avogadro;
    unitLabels = {'erg G^{-1} mol^{-1}','cm^3 mol^{-1}','K cm^3 mol^{-1}'};
    unitTexts = {'erg/(G mol)','cm^3/mol','K cm^3/mol'};
  else
    mumol = muz_SI*avogadro;
    chimol = chizz_SI*avogadro;
    unitLabels = {'J T^{-1} mol^{-1}','m^3 mol^{-1}','K m^3 mol^{-1}'};
    unitTexts = {'J/(T mol)','m^3/mol','K m^3/mol'};
  end
  plotData = {muz_SI/bmagn, mumol, chimol, chimol.*T};  % mu/muB is the same in SI and CGS-emu
  plotLabels = {'\mu_z/\mu_B,  \mu_{mol,z}/(N_A\mu_B)', ...
    ['\mu_{mol,z}  (' unitLabels{1} ')'], ...
    ['\chi_{mol,zz}  (' unitLabels{2} ')'], ...
    ['\chi_{mol,zz}T  (' unitLabels{3} ')']};
  fieldmT = Exp.Field(:);  % mT

  if nFields==1 && nTemperatures==1
    % Single field and temperature: print the values
    fprintf('B = %g mT, T = %g K\n',fieldmT,T);
    fprintf('  mu_z/mu_B      %g\n',plotData{1});
    fprintf('  mu_mol,z       %g %s\n',plotData{2},unitTexts{1});
    fprintf('  chi_mol,zz     %g %s\n',plotData{3},unitTexts{2});
    fprintf('  chi_mol,zz*T   %g %s\n',plotData{4},unitTexts{3});

  elseif min(nFields,nTemperatures)<=10
    % Curves along the axis with more values, one curve per value of the other
    sweepField = nFields>=nTemperatures;
    if sweepField
      x = fieldmT;
      xLabel = 'magnetic field (mT)';
      curveLabels = compose('%g K',T);
    else
      x = T;
      xLabel = 'temperature (K)';
      curveLabels = compose('%g mT',fieldmT);
    end
    clf
    for k = 1:4
      subplot(2,2,k);
      if sweepField
        plot(x,plotData{k});
      else
        plot(x,plotData{k}.');
      end
      axis tight
      grid on
      xlabel(xLabel);
      ylabel(plotLabels{k});
      if k==1
        legend(curveLabels,'Location','best');
      end
    end

  else
    % Surfaces over temperature and field
    clf
    for k = 1:4
      subplot(2,2,k);
      surf(T,fieldmT,plotData{k});
      shading flat
      axis tight
      xlabel('temperature (K)');
      ylabel('magnetic field (mT)');
      zlabel(plotLabels{k});
    end

  end
end % if doPlot

%-------------------------------------------------------------------------------
% Calculate and assign outputs
%-------------------------------------------------------------------------------

% Assign unit-ful values
if useCGSunits
  if calculateMu, muz = muz_CGS; end
  if calculateMuVec, mux = mux_CGS; muy = muy_CGS; end
  if calculateChi, chizz = chizz_CGS; end
  muB = bmagn/1e-3;  % Bohr magneton in CGS-emu units (erg/G = abA cm^2)
  kB = boltzm/1e-7;  % Boltzmann constant in CGS units (erg/K)
  c = 3*kB/muB^2;  % conversion factor needed for 'mueff'
else
  if calculateMu, muz = muz_SI; end
  if calculateMuVec, mux = mux_SI; muy = muy_SI; end
  if calculateChi, chizz = chizz_SI; end
  muB = bmagn;  % Bohr magneton in SI units (J/T = A m^2)
  kB = boltzm;  % Boltmann constant in SI units (J/K)
  c = 3*kB/muB^2/mu0;  % conversion factor needed for 'mueff'
end

% Calculate and assign outputs
for n = numel(keywords):-1:1
  
  switch keywords{n}
    case 'mu'
      outval = muz;
    case 'mumol'
      outval = muz*avogadro;
    case 'muBM'
      outval = muz/muB;
    case 'muvec'
      outval = [mux; muy; muz];
    case 'chi'
      outval = chizz;
    case 'chimol'
      outval = chizz*avogadro;
    case 'chimolT'
      outval = chizz*avogadro.*repmat(T,nFields,1);
    case '1/chimol'
      outval = 1./(chizz*avogadro);
    case 'mueff'
      outval = sqrt(chizz.*repmat(T,nFields,1)*c);
    otherwise
      error('Keyword %s in Opt.Output is unknown.',keywords{n});
  end
  
  varargout{n} = outval;
  
end

% Report performance
logmsg(1,'=end=curry========%s=================\n',elapsedtime(toc(startTime)));


%-------------------------------------------------------------------------------
function pops = thermalpopulations(E,T)
% Normalized Boltzmann populations of the states with energies E (J, column)
% at the temperatures T (K, row), one column per temperature. At T = 0, all
% states of the ground level share the population equally, which is the limit
% T -> 0. States closer in energy than the numerical accuracy of the
% eigenvalues count as degenerate.

degenTol = 1e-10*max(abs(E));
E = E - min(E);
pops = exp(-E./(boltzm*T));
zeroT = T==0;
pops(:,zeroT) = repmat(E<=degenTol,1,nnz(zeroT));
pops = pops./sum(pops,1);


%-------------------------------------------------------------------------------
function F = freeenergy(E,T)
% Helmholtz free energy F = -kT ln(Z) (J) of the states with energies E (J,
% column) at the temperatures T (K, row). At T = 0, F is the ground-state
% energy, which is the limit T -> 0.

E0 = min(E);
kT = boltzm*T;
F = E0 - kT.*log(sum(exp(-(E-E0)./kT),1));
F(T==0) = E0;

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
%      Exp    experimental parameters
%        .Field        list of field values (mT)
%        .Temperature  list of temperatures (K)
%
%      Opt    calculation options
%        .Output    string of keywords defining the outputs
%                   'mu'        single-center magnetic moment along field
%                   'mumol'     molar magnetic moment (magnetization) along field
%                   'muBM'      single-center magnetic moment along field,
%                                 as multiple of Bohr magnetons
%                   'muvec'     single-center magnetic moment vector in the lab
%                                 frame, [mux; muy; muz] (mux and muy are zero
%                                 for powders)
%                   'mueff'     effective magnetic moment (unitless)
%                   'chi'       single-center magnetic susceptibility,
%                                 component along field
%                   'chimol'    molar magnetic susceptibility,
%                                 component along field
%                   'chimolT'   chimol times temperature
%                   '1/chimol'  inverse of chimol
%                   The default is 'muBM chimol', or 'muBM' for one output.
%        .Units     'SI' (for SI units, default) or 'CGS' (for CGS-emu units)
%        .GridSize  grid size for powder average
%        .Spins     electron spin indices, for spin-selective calculation:
%                   the outputs are the contributions of these electron
%                   spins, calculated with the full spin system
%        .Verbosity amount of log output (0, 1, 2)
%
%    Output depends on the settings in Opt.Output. If Opt.Output is not given,
%    up to two outputs are provided:
%      muBM     magnetic moment along zL axis, as multiple of Bohr magnetons
%                 (value is the same in SI and CGS-emu)
%      chimol   molar susceptibility, zLzL component, in SI units (m^3 mol^-1)
%
%    The size of outputs is nB x nT, where nB is the number of field values in
%    Exp.Field and nT is the number of temperature values in Exp.Temperature.
%    The size of muvec is 3*nB x nT.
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
if isfield(Opt,'deltaB')
  warning('Opt.deltaB is obsolete and is ignored. curry calculates the susceptibility without numerical derivatives.');
end
if isfield(Opt,'Method')
  warning('Opt.Method is obsolete and is ignored. curry calculates the susceptibility without numerical derivatives.');
end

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
      error('Incorrect number of outputs (1 or 2 expected if Opt.Output is not given).');
  end
end
logmsg(1,'  output: %s',Opt.Output);

keywords = textscan(Opt.Output,'%s');
keywords = keywords{1};
knownKeywords = {'mu','mumol','muBM','muvec','mueff','chi','chimol','chimolT','1/chimol'};
unknownKeywords = setdiff(keywords,knownKeywords);
if ~isempty(unknownKeywords)
  error('''%s'' keyword in Opt.Output is not known.',unknownKeywords{1});
end
calculateMuVec = any(strcmp(keywords,'muvec'));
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
logmsg(1,'  units: %s',upper(Opt.Units));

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

% Projections of the magnetic moment operators onto a direction nM (molecular
% frame), in J/T
c = 1e6*1e3*planck;  % conversion factor, MHz/mT -> J/T
getmuproj = @(nM) c*(nM(1)*muOpxM + nM(2)*muOpyM + nM(3)*muOpzM);
getobsproj = @(nM) c*(nM(1)*obsOpxM + nM(2)*obsOpyM + nM(3)*obsOpzM);

% Set up sample orientations
%-------------------------------------------------

% For spin-selective magnetic moments, label electron spins by how often they contribute
electronLabels = [];
if ~isempty(Opt.Spins)
  electronLabels = sum(Opt.Spins(:)==1:numel(Sys.S),1);
end
[Exp,Opt,~] = p_gridsetup(Sys,Exp,Opt,electronLabels);

% Process crystal orientations, crystal symmetry, and frame transforms
[Orientations,nOrientations,nSites,averageOverChi] = p_crystalorientations(Exp,Opt);

% Orientational weights, normalized to sum to 1
if crystalSample
  weights = ones(1,nOrientations)/nSites;
else
  weights = Exp.OriWeights/(4*pi);
end

% Initialize output arrays
muz = zeros(nFields,nTemperatures);  % J/T
if calculateMuVec
  mux = zeros(nFields,nTemperatures);  % J/T
  muy = zeros(nFields,nTemperatures);  % J/T
end
chiVV = zeros(nFields,nTemperatures);  % Van Vleck part of dmu/dB, J/T^2
chiCT = zeros(nFields,nTemperatures);  % Curie part of dmu/dB times T, J K/T^2

% Calculation of magnetic moment and susceptibility
%-------------------------------------------------------------------------------
% All calculations are done in the molecular frame. The magnetic moment is the
% thermal average of the expectation values of the magnetic moment operator
% along the field. The susceptibility is calculated from its derivative with
% respect to the field, which is obtained analytically from the eigenstates at
% the same field (see magneticresponse below).
% The components of the magnetic moment perpendicular to the field are zero for
% a powder, since they average out over all rotations around the field direction
% (angle chi).
calculatePerp = calculateMuVec && ~averageOverChi;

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
  if calculatePerp
    obsOpxL = getobsproj(xL_M);  % J/T
    obsOpyL = getobsproj(yL_M);  % J/T
  end
  w = weights(iOri);

  for iB = 1:nFields
    
    % Eigenstates, and moment operators in the eigenbasis
    [V,E] = eig(H0 - B(iB)*muOpzL);
    E = diag(E);
    obsOp = V'*obsOpzL*V;
    if isempty(Opt.Spins)
      muOp = obsOp;
    else
      muOp = V'*muOpzL*V;
    end
    
    % Thermal averages of the magnetic moment and its derivative
    [muz_,chiVV_,chiCT_,populations] = magneticresponse(E,obsOp,muOp,T);

    % Accumulate
    muz(iB,:) = muz(iB,:) + w*muz_;
    chiVV(iB,:) = chiVV(iB,:) + w*chiVV_;
    chiCT(iB,:) = chiCT(iB,:) + w*chiCT_;
    if calculatePerp
      mux(iB,:) = mux(iB,:) + w*real(diag(V'*obsOpxL*V)).'*populations;
      muy(iB,:) = muy(iB,:) + w*real(diag(V'*obsOpyL*V)).'*populations;
    end
    
  end % loop over field values
  
end % loop over orientations


% Unit conversions
%-------------------------------------------------------------------------------
logmsg(1,'  performing unit conversions')

% Single-center susceptibility in SI units (m^3), chi = mu0*dmu/dB, from the
% Van Vleck and Curie parts of dmu/dB, and susceptibility times temperature
% (K m^3), which is finite also at T = 0. At T = 0, the Curie part of the
% susceptibility is infinite unless it is zero.
chiC = chiCT./T;
chiC(chiCT==0) = 0;
chizz = mu0*(chiVV + chiC);
chizzT = mu0*(chiVV.*T + chiCT);
if isempty(Opt.Spins)
  % add TIP, which is not part of the spin contributions
  chizz = chizz + Sys.TIP/avogadro;
  chizzT = chizzT + Sys.TIP/avogadro*T;
end

% Quantities that are identical in SI and CGS-emu units
muzBM = muz/bmagn;  % magnetic moment, in Bohr magnetons
mueff = sqrt(3*boltzm*chizzT/(mu0*bmagn^2));  % effective Bohr magneton number

% Conversion to CGS-emu units
if useCGSunits
  muz = muz*1e3;  % J/T -> erg/G
  if calculateMuVec
    mux = mux*1e3;  % J/T -> erg/G
    muy = muy*1e3;  % J/T -> erg/G
  end
  chizz = chizz/(4*pi*1e-6);  % m^3 -> cm^3
  chizzT = chizzT/(4*pi*1e-6);  % K m^3 -> K cm^3
end


%-------------------------------------------------------------------------------
% Graphical plotting
%-------------------------------------------------------------------------------
if doPlot

  % Quantities to plot (nFields x nTemperatures), in the selected units
  if useCGSunits
    unitLabels = {'erg G^{-1} mol^{-1}','cm^3 mol^{-1}','K cm^3 mol^{-1}'};
    unitTexts = {'erg/(G mol)','cm^3/mol','K cm^3/mol'};
  else
    unitLabels = {'J T^{-1} mol^{-1}','m^3 mol^{-1}','K m^3 mol^{-1}'};
    unitTexts = {'J/(T mol)','m^3/mol','K m^3/mol'};
  end
  plotData = {muzBM, muz*avogadro, chizz*avogadro, chizzT*avogadro};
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
% Assign outputs
%-------------------------------------------------------------------------------
for n = numel(keywords):-1:1
  switch keywords{n}
    case 'mu', varargout{n} = muz;
    case 'mumol', varargout{n} = muz*avogadro;
    case 'muBM', varargout{n} = muzBM;
    case 'muvec', varargout{n} = [mux; muy; muz];
    case 'chi', varargout{n} = chizz;
    case 'chimol', varargout{n} = chizz*avogadro;
    case 'chimolT', varargout{n} = chizzT*avogadro;
    case '1/chimol', varargout{n} = 1./(chizz*avogadro);
    case 'mueff', varargout{n} = mueff;
  end
end

% Report performance
logmsg(1,'=end=curry========%s=================\n',elapsedtime(toc(startTime)));

end


%-------------------------------------------------------------------------------
function [mu,chiVV,chiCT,pops] = magneticresponse(E,O,M,T)
% Thermal average mu = <O> of a magnetic moment component O, and its derivative
% chi = d<O>/dB with respect to the field B, for the Hamiltonian H = H0 - B*M.
%
% Input:
%   E      energies of the eigenstates of H (J), column
%   O, M   matrices of the moment operators in the eigenbasis of H (J/T)
%   T      temperatures (K), row
% Output:
%   mu     <O> (J/T), row, one element per temperature
%   chiVV  Van Vleck part of chi (J/T^2), row
%   chiCT  Curie part of chi times T (J K/T^2), row, so that
%          chi = chiVV + chiCT/T
%   pops   normalized Boltzmann populations of the eigenstates, one column per
%          temperature
%
% With the populations p_n = exp(-E_n/kT)/Z, the derivatives of the energies
% dE_n/dB = -M_nn (Hellmann-Feynman theorem), and the first-order change of
% the eigenstates d|n>/dB = sum_m |m> M_mn/(E_m-E_n) (m in other levels than
% n), the derivative of <O> = sum_n p_n O_nn is
%
%   chi = sum_nm Re(O_nm M_mn) K_nm - <O><M>/kT
%
% with K_nm = (p_n-p_m)/(E_m-E_n) for states n and m in different levels, and
% K_nm = p_n/kT for states in the same level (including n = m). For states in
% the same level, the eigenstates are not unique, but these sums do not depend
% on the choice. This expression is the static isothermal susceptibility of
% linear response theory,
%
%   chi = int_0^(1/kT) <exp(lambda*H) O exp(-lambda*H) M> dlambda - <O><M>/kT
%
% (R. Kubo, J. Phys. Soc. Jpn. 12, 570 (1957),
% https://doi.org/10.1143/JPSJ.12.570), written out in the eigenbasis of H.
% It is valid at all fields and for O different from M. At zero field and for
% O = M, it is the Van Vleck equation (J. H. Van Vleck, The Theory of Electric
% and Magnetic Susceptibilities, Oxford University Press, 1932).
%
% The terms within the levels give the Curie part chi_C = chiCT/T, with
%
%   chiCT = 1/k sum_nm p_n Re(O'_nm M'_mn)   (n,m in the same level)
%
% where O' = O - <O> and M' = M - <M> (subtracted on the diagonal), which
% avoids loss of precision. The terms between levels give the Van Vleck part
%
%   chiVV = sum_n p_n sum_m (W_nm+W_mn)/(E_m-E_n)   (m in other levels than n)
%
% with W_nm = Re(O_nm M_mn). This form loses precision for pairs of levels much
% closer than kT, as their two terms nearly cancel. For these pairs, the
% equivalent K_nm = p_n (1-exp(-(E_m-E_n)/kT))/(E_m-E_n) (E_n < E_m) is used.
% With pairs closer than 1e-6 of the highest kT counted as close, the relative
% rounding error of chi stays below about 1e-10.
%
% At T = 0, all states of the ground level are equally populated, which is the
% limit T -> 0. Then chiCT is the Curie constant of the ground level, and the
% Curie part of chi is infinite unless chiCT is zero. States closer in energy
% than the numerical accuracy of the eigenvalues count as degenerate.

degenTol = 1e-10*max(abs(E));
E = E - min(E);
sameLevel = abs(E-E.') <= degenTol;
kT = boltzm*T;

% Boltzmann populations
pops = exp(-E./kT);
zeroT = T==0;
pops(:,zeroT) = repmat(E<=degenTol,1,nnz(zeroT));
pops = pops./sum(pops,1);

% Thermal averages of O and M
Odiag = real(diag(O));
Mdiag = real(diag(M));
mu = Odiag.'*pops;
muM = Mdiag.'*pops;

% Curie part: terms within the levels
W = real(O.*M.');  % Re(O_nm M_mn)
Wsame = W.*(sameLevel & ~eye(numel(E)));  % off-diagonal terms within levels
curieSum = sum(pops.*(Odiag-mu).*(Mdiag-muM),1) + sum(Wsame,2).'*pops;
% At T = 0, remove rounding errors where the ground level has no Curie part
tol = 1e-10*max(abs(O(:)))*max(abs(M(:)));
curieSum(zeroT & abs(curieSum)<tol) = 0;
chiCT = curieSum/boltzm;

% Van Vleck part: terms between levels
Wsym = W + W.';  % W_nm + W_mn
dE = E.' - E;  % E_m - E_n
closePair = ~sameLevel & abs(dE) < 1e-6*max(kT);
terms = Wsym./dE;
terms(sameLevel | closePair) = 0;
chiVV = sum(terms,2).'*pops;
% Pairs of levels close compared to kT, with E_n < E_m
idx = find(closePair & dE>0);
[n,~] = ind2sub(size(dE),idx);
K = pops(n,:).*(-expm1(-dE(idx)./kT))./dE(idx);
chiVV = chiVV + Wsym(idx).'*K;

end

% pepper  Computation of solid-state cw EPR spectra 
%
%   pepper(Sys,Exp)
%   pepper(Sys,Exp,Opt)
%   spec = pepper(...)
%   [x,spec] = pepper(...)
%   [x,spec,info] = pepper(...)
%
%   Calculates field-swept and frequency-swept cw EPR spectra.
%
%   Input:
%    Sys: parameters of the paramagnetic system
%      S, g, Nucs, A, Q, D, ee,
%      gFrame, AFrame, QFrame, DFrame, eeFrame
%      lw, lwpp
%      lwAnisoG
%      StrainPars, StrainFWHM, StrainCorr, StrainModes
%      B2, B4, B6 etc.
%      initState           non-equilibrium state {state,basis}
%      tdm                 transition dipole moment, for photoselection
%    Exp: experimental parameters
%      mwFreq              microwave frequency, in GHz
%                            field sweep: mwFreq (single value)
%                            frequency sweep: [min max] or vector of values
%      Field               magnetic field, in mT
%                            field sweep: [min max] or vector of values,
%                              negative fields are possible (field
%                              along -z(Lab))
%                            frequency sweep: Field (single value)
%                          Omit the swept one for an automatic range.
%      nPoints             number of points
%      Harmonic            detection harmonic: 0, 1 (default), 2
%      ModAmp              peak-to-peak modulation amplitude, in mT (field sweeps only)
%      mwPhase             detection phase (0 = absorption, pi/2 = dispersion)
%      Temperature         temperature, in K
%      SampleRotation      sample rotation {nL,rho} with rotation angle rho and axis nL (lab frame)
%      SampleFrame         3-element array of Euler angles (in radians) for sample/crystal orientations
%      CrystalSymmetry     crystal symmetry (space group etc.)
%      MolFrame            Euler angles (in radians) for molecular frame orientation
%      mwMode              excitation mode: 'perpendicular', 'parallel', {k_tilt alpha_pol}
%      Ordering            coefficient or function for non-isotropic orientational distribution
%      lightBeam           photoexcitation: '', 'perpendicular', 'parallel', 'unpolarized', {k alpha}
%      lightScatter        isotropic fraction of photoexcitation, between 0 and 1
%    Opt: computational options
%      Method              'matrix', 'perturb1', 'perturb2'='perturb', 'hybrid', 'eig'
%      separate            '', 'components', 'transitions', 'sites', 'orientations'
%      Verbosity           0, 1, 2
%      GridSize            grid size;  N1, [N1 Ninterp]
%      Transitions, Threshold
%      GridSymmetry, GridFrame,
%      Intensity, Sites
%
%   Output:
%    x        field axis (in mT) or frequency axis (in GHz)
%    spec     spectrum
%    info     structure with details of the calculation
%
%   If no output argument is given, the simulated spectrum is plotted.

function varargout = pepper(Sys,Exp,Opt)

if nargin==0, help(mfilename); return; end

% Check expiry date
error(eschecker('internal'));

% Check Matlab version
warning(chkmlver);

% Get time for performance report at the end.
startTime = tic;

% Input argument scanning, get display level and prompt
%=======================================================================
% Guard against wrong number of input or output arguments.
if nargin<1, error('Please supply a spin system as first input argument.'); end
if nargin<2, error('Please supply experimental parameters as second input argument.'); end
if nargin>3, error('Too many input arguments, the maximum is three.'); end
if nargout>3, error('Too many output arguments.'); end

% Initialize options structure to zero if not given.
if nargin<3, Opt = struct; end
if isempty(Opt), Opt = struct; end

if ~isstruct(Sys) && ~iscell(Sys)
  error('The first input (Sys) must be a structure or a cell array of structures.');
end
if ~isstruct(Exp)
  error('The second input (Exp) must be a structure.');
end
if ~isstruct(Opt)
  error('The third input (Opt) must be a structure.');
end

% A global variable sets the level of log display. The global variable
% is used in logmsg(), which does the log display.
if ~isfield(Opt,'Verbosity'), Opt.Verbosity = 0; end
logmsg(Opt.Verbosity);

if logmsg>=1, logmsg(1,'=begin=pepper=====%s=================',char(datetime)); end
logmsg(2,'  log level %d',logmsg);
logmsg(1,'-general-----------------------------------------------');


%=======================================================================
% Experiment structure, contains experimental settings
%=======================================================================

% Documented fields and their defaults (mandatory parameters are set to NaN)
DefaultExp.nPoints = 1024;
DefaultExp.Harmonic = [];
DefaultExp.ModAmp = 0;
DefaultExp.mwPhase = 0;
DefaultExp.mwMode = 'perpendicular';
DefaultExp.Temperature = NaN;  % high-temperature limit
DefaultExp.lightBeam = '';  % no photoexcitation
DefaultExp.Ordering = [];
DefaultExp.SampleFrame = [];
DefaultExp.SampleRotation = [];
DefaultExp.MolFrame = [];
DefaultExp.CrystalSymmetry = '';

% Field or frequency sweep, sweep range ([] for automatic range), number of points
% (before adding defaults, since a vector of axis values sets Exp.nPoints)
[SweepAxis,SweepRange,Exp,xValues] = p_sweepaxis(Exp,{'Field','mwFreq'},true);
Exp = adddefaults(Exp,DefaultExp);
FieldSweep = strcmp(SweepAxis,'Field');
Exp.FrequencySweep = ~FieldSweep;
Exp.(SweepAxis) = SweepRange;
SweepAutoRange = isempty(SweepRange);

% Microwave phase
if ~FieldSweep
  % flip dispersion lineshape depending on field or freq sweep
  Exp.mwPhase = -Exp.mwPhase;
end

% Resonator mode
if ischar(Exp.mwMode) && ~isempty(Exp.mwMode)
  if strcmp(Exp.mwMode,'perpendicular')
  elseif strcmp(Exp.mwMode,'parallel')
  else
    error('Exp.mwMode must be either ''perpendicular'' or ''parallel''.');
  end
  logmsg(1,'  resonator mode: %s',Exp.mwMode);
else
  logmsg(1,'  resonator mode: custom');
end

% Temperature (NaN: high-temperature limit)
if ~p_temperature(Exp)
  Exp.Temperature = NaN;
end

% Detect sample type (disordered, partially ordered, crystal)
[Exp,Opt] = p_sampletype(Exp,Opt);
crystalSample = Opt.crystalSample;

%=======================================================================



%=======================================================================
% Options structure
%=======================================================================
% Documented options, resfields (for the defaults, see resfields).
%DefaultOpt.Transitions = []; % resfields
%DefaultOpt.Threshold = 1e-3; % resfields
%DefaultOpt.Intensity = 1; % resfields

% Obsolete fields, pepper
obsoleteOptions = {'Convolution','Width'};
for k = 1:numel(obsoleteOptions)
  if isfield(Opt,obsoleteOptions{k})
    error('Options.%s is obsolete. Please remove from code!',obsoleteOptions{k});
  end
end

if isfield(Opt,'Freq2Field')
  error('Options.Freq2Field is not supported by pepper. To compute line intensities without the 1/g factor, use resfields.');
end
if isfield(Opt,'nKnots')
  error('Options.nKnots is obsolete. Use Options.GridSize instead, e.g. Options.GridSize = 91.');
end
if isfield(Opt,'Symmetry')
  error('Options.Symmetry is obsolete. Use Options.GridSymmetry instead, e.g. Options.GridSymmetry = ''D2h''.');
end
if isfield(Opt,'nSpline')
  error('Options.nSpline is obsolete. Use a second number in Options.GridSize instead, e.g. Options.GridSize = [19 5] for Options.nSpline = 5.');
end
if isfield(Opt,'Perturb')
  error('Options.Perturb is obsolete. Use Opt.Method=''perturb'' or Opt.Method=''hybrid'' instead.');
end
if isfield(Opt,'Output')
  error('Options.Output is obsolete. Use Options.separate instead.');
end

if ~isfield(Opt,'IsoCutoff'), Opt.IsoCutoff = 1e-3; end

% Process Opt.separate
if ~isfield(Opt,'separate'), Opt.separate = ''; end
[separateOutput,err] = parseoption(Opt,'separate',{'','components','transitions','orientations','sites'});
error(err);

summedOutput = separateOutput==1;
separateTransitionSpectra = separateOutput==3;
separateOrientationSpectra = separateOutput==4;
separateSiteSpectra = separateOutput==5;
separateSpectra = ~summedOutput;

% Documented fields, pepper
DefaultOpt.GridSymmetry = '';
DefaultOpt.GridFrame = [];
DefaultOpt.Method = 'matrix'; % 'matrix', 'eig', 'perturb1', 'perturb2'='perturb'

% Undocumented fields, pepper
%DefaultOptions.TPSGridSize = 4;      % resfields
%DefaultOptions.TPSGridSymm = 'D2h';  % resfields
%DefaultOpt.Weak = [];                % resfields
DefaultOpt.Smoothing = 2;
DefaultOpt.GridSizeMinimum = 10;
DefaultOpt.Debug = 0;
DefaultOpt.Intensity = 'on';
DefaultOpt.BruteForce = 0;
DefaultOpt.ImmediateBinning = 0;
DefaultOpt.PaddingMultiplier = 3; % for padding before convolution
DefaultOpt.GridSize = [19 4];

Opt = adddefaults(Opt,DefaultOpt);

% Method, stored as an index in Opt.methodID (+10 for frequency sweeps)
if FieldSweep
  [Method,err] = parseoption(Opt,'Method',{'eig','matrix','perturb','perturb1','perturb2','hybrid'});
  error(err);
else
  [Method,err] = parseoption(Opt,'Method',{'matrix','perturb','perturb1','perturb2','hybrid'});
  error(err);
  Method = Method + 10;
end
Opt.methodID = Method;

usePerturbationTheory = any(Method==[3 4 5 12 13 14]);
if Opt.ImmediateBinning && ~usePerturbationTheory
  error('Opt.ImmediateBinning works only with perturbation theory.');
end

if Opt.GridSize(1)<Opt.GridSizeMinimum
  error('Options.GridSize must not be less than %d.',Opt.GridSizeMinimum);
end
if numel(Opt.GridSize)<2
  Opt.GridSize(2) = DefaultOpt.GridSize(2);
end

% Some compatibility checks for separate spectra output (Opt.separate)
if ~crystalSample
  if separateOrientationSpectra
    error(sprintf('\nCannot return separate orientations for non-crystal spectra (Opt.separate=''orientations'').\nUse other setting for Opt.separate.\n'));
  end
  if separateSiteSpectra
    error(sprintf('\nCannot return separate sites for non-crystal spectra (Opt.separate=''sites'').\nUse other setting for Opt.separate.\n'));
  end
else
  if separateTransitionSpectra
    error(sprintf('\nCannot return separate transitions for crystal spectra (Opt.separate=''transitions'').\n  Use other setting for Opt.separate.\n'));
  end
end
if Opt.ImmediateBinning && ~summedOutput
  error('When using Opt.ImmediateBinning, only Opt.separate='''' is possible');
end

% Parse string options
anisotropicIntensities = parseoption(Opt,'Intensity',{'off','on'}) - 1;
Opt.Intensity = anisotropicIntensities;

%=======================================================================


%==================================================================
% Loop over components and isotopologues
%==================================================================
thirdOutput = nargout>=3;
[xAxis,spec,info] = compisoloop(@pepper_single,Sys,Exp,Opt,SweepAutoRange,thirdOutput,separateSpectra);

% Interpolate onto the axis values given as a vector
if ~isempty(xValues)
  spec = interp1(xAxis,spec.',xValues(:),'spline').';
  xAxis = xValues;
end

% Output and plotting
switch nargout
  case 0
    cwepr_plot(xAxis,spec,Exp);
  case 1
    varargout = {spec};
  case 2
    varargout = {xAxis,spec};
  case 3
    varargout = {xAxis,spec,info};
end

% Report performance
logmsg(1,'=end=pepper=======%s=================\n',elapsedtime(toc(startTime)));

end


%==================================================================
% Single-isotopologue spectrum
%==================================================================
% Exp and Opt have been parsed by pepper(). The swept quantity (Exp.Field
% for field sweeps, Exp.mwFreq for frequency sweeps) holds the sweep range,
% which is empty for automatic range determination.
function [xAxis,spec,info] = pepper_single(Sys,Exp,Opt)

FieldSweep = ~Exp.FrequencySweep;
if FieldSweep
  SweepAutoRange = isempty(Exp.Field);
else
  SweepAutoRange = isempty(Exp.mwFreq);
end
mwPhaseLeft = Exp.mwPhase;
useTemperature = ~isnan(Exp.Temperature);
crystalSample = Opt.crystalSample;
anisotropicIntensities = Opt.Intensity;

Method = Opt.methodID;
useEigenFields = Method==1;
usePerturbationTheory = any(Method==[3 4 5 12 13 14]);

%=======================================================================
% Spin system structure
%=======================================================================

[Sys,err] = validatespinsys(Sys);
error(err);

if any(Sys.n>1)
  error('pepper does not support sets of equivalent nuclei (Sys.n>1).');
end

StrainWidths = any(Sys.lwAnisoG(:)>0) || ~isempty(Sys.StrainData.Q);
ConvolutionBroadening = any(Sys.lw>0);

logmsg(1,'  system with %d spin(s) and %d states',numel(spinvec(Sys)),hsdim(Sys));
if StrainWidths, logmsg(1,'  strain widths given'); end

if ~FieldSweep
  Sys.lw = Sys.lw/1e3;  % MHz -> GHz
end
%=======================================================================


% Automatic field range determination
if FieldSweep && SweepAutoRange
  logmsg(1,'  automatic estimation of sweep range');
  [minB,maxB] = p_resfieldspan(Sys,Exp.mwFreq);
  Center = (maxB+minB)/2; % mT
  Sweep = maxB-minB+3*max(Sys.lw); % mT
  if Sweep==0, Sweep = 5*max(Sys.lw); end
  if Sweep==0, Sweep = 10; end
  Stretch = 1.25;
  Exp.Field = Center + [-1 1]*(Stretch*Sweep)/2;
else
  % Automatic range for frequency sweep is done later.
end

if FieldSweep
  logmsg(1,'  frequency %g GHz, field range [%g %g] mT, %d points',...
    Exp.mwFreq,Exp.Field(1),Exp.Field(2),Exp.nPoints);
else
  if ~SweepAutoRange
    logmsg(1,'  field %g mT, frequency range [%g %g] GHz, %d points',...
      Exp.Field,Exp.mwFreq(1),Exp.mwFreq(2),Exp.nPoints);
  else
    logmsg(1,'  field %g mT, automatic frequency range, %d points',...
      Exp.Field,Exp.nPoints);
  end
end

% Temperature and non-equilibrium populations
nonEquiPops = isfield(Sys,'initState') && ~isempty(Sys.initState);
if nonEquiPops
  msg = '  user-specified non-equilibrium state';
elseif useTemperature
  msg = sprintf('  temperature %g K',Exp.Temperature);
else
  msg = '  no temperature';
end
logmsg(1,msg);

if usePerturbationTheory && nonEquiPops
  error('Perturbation theory not available for systems with non-equilibrium populations.');
end

% Detection harmonic and field modulation amplitude
% (strains are ignored by the eigenfield method, the stick summation and the
% immediate binning)
strainsUsed = StrainWidths && ~useEigenFields && ~Opt.BruteForce && ~Opt.ImmediateBinning;
[Exp,derivsLeft] = p_harmonic(Exp,FieldSweep,strainsUsed||ConvolutionBroadening);

% The time-odd part of a non-equilibrium state, e.g. a net polarization along a molecular
% axis, gives intensities of opposite sign for opposite field directions. These cancel in
% a powder if both directions are equally populated, since intensities are linear in the
% state. Leaving out this part avoids the need for both directions in the grid. With a
% user-specified grid, the full state is used, since the grid can be a single orientation.
if Opt.evenPopulations && isempty(Opt.GridSymmetry)
  Sys = timeevenstate(Sys);
end

% Label nuclei by how their contribution to the spectrum is calculated: 1 perturbation
% theory, 0 matrix diagonalization. If both are used, the spectrum is nucleus-selective.
useHybridMethod = any(Method==[6 15]);
nucLabels = (usePerturbationTheory || useHybridMethod)*ones(1,Sys.nNuclei);
if useHybridMethod && isfield(Opt,'HybridCoreNuclei')
  nucLabels(Opt.HybridCoreNuclei) = 0;
  nucLabels = nucLabels(1:Sys.nNuclei);  % invalid indices are detected later
end
if strcmpi(Opt.separate,'transitions')
  % With perturbation theory, the subspectra depend on the states of individual nuclei
  nucLabels = nucLabels.*(1:Sys.nNuclei);
end

% Set up orientational grid
[Exp,Opt,nOrientations] = p_gridsetup(Sys,Exp,Opt,[],nucLabels);

%=======================================================================
%=======================================================================
%                   PEAK DATA COMPUTATION
%=======================================================================
%=======================================================================

logmsg(1,'-resonances--------------------------------------------');
MethodMsg{1} = 'field sweep, eigenfields (Liouville space)';
MethodMsg{2} = 'field sweep, adaptive segmentation (state space)';
MethodMsg{3} = 'field sweep, second-order perturbation theory';
MethodMsg{4} = 'field sweep, first-order perturbation theory';
MethodMsg{5} = 'field sweep, second-order perturbation theory';
MethodMsg{6} = 'field sweep, hybrid (matrix diagonalization for electron spin, perturbation for nuclei)';
MethodMsg{11} = 'frequency sweep, matrix diagonalization';
MethodMsg{12} = 'frequency sweep, second-order perturbation theory';
MethodMsg{13} = 'frequency sweep, first-order perturbation theory';
MethodMsg{14} = 'frequency sweep, second-order perturbation theory';
MethodMsg{15} = 'frequency sweep, hybrid (matrix diagonalization for electron spin, perturbation for nuclei)';
logmsg(1,'  method: %s',MethodMsg{Method});

% Keep crystal sites as separate columns in the resonance data
Opt.separateSites = false;

if FieldSweep
  % Field sweeps
  %---------------------------------------------------------------------------
  if Method==1
    
    % Eigenfield equation
    %------------------------------------------------------------------------
    anisotropicWidths = false;
    if StrainWidths
      logmsg(-Inf,'WARNING: Options.Method: eigenfields method -> strains are ignored!');
    end
    
    Exp1 = Exp;
    if Exp.Field(1)<0
      Exp1.Field = [-1e8 1e8];
    else
      Exp1.Field = [0 1e8];
    end
    
    logmsg(2,'  -entering resfields_eig----------------------------------');
    [Pdat,Idat] = resfields_eig(Sys,Exp1,Opt);
    logmsg(2,'  -exiting resfields_eig-----------------------------------');
    Wdat = [];
    %Gdat = [];
    Transitions = [];
    
    if nOrientations==1
      Pdat = {Pdat};
      Idat = {Idat};
    end
    nReson = 0;
    for k = 1:nOrientations
      nReson = nReson + numel(Pdat{k});
    end
    logmsg(1,'  %d resonance in total (%g per orientation)',nReson,nReson/nOrientations);
    
  else
    
    % Matrix diagonalization and perturbation methods
    %------------------------------------------------------------------------
    
    if crystalSample
      %if ~isfield(Opt,'Perturb'), Opt.Perturb = 0; end
    end
    
    % Set search range larger than requested field range
    Exp1 = Exp;
    Opt.SearchRange = Exp.Field + 0.2*diff(Exp.Field)*[-1 1];
    if Exp.Field(1)>=0
      Opt.SearchRange(Opt.SearchRange<0) = 0;
    end
    
    Exp1.AccumWeights = Exp.OriWeights;
    
    logmsg(2,'  -entering resfields*----------------------------------');
    switch Method
      case {2,6} % matrix diagonalization, hybrid
        [Pdat,Idat,Wdat,Transitions] = resfields(Sys,Exp1,Opt);
      case {3,5} % 2nd-order perturbation theory
        Opt.PerturbOrder = 2;
        [Pdat,Idat,Wdat,Transitions,spec] = resfields_perturb(Sys,Exp1,Opt);
      case 4 % 1st-order perturbation theory
        Opt.PerturbOrder = 1;
        [Pdat,Idat,Wdat,Transitions,spec] = resfields_perturb(Sys,Exp1,Opt);
    end
    logmsg(2,'  -exiting resfields*-----------------------------------');
    
    if isempty(Wdat)
      anisotropicWidths = false;
    else
      anisotropicWidths = max(Wdat(:))>0;
    end
    
  end
  
else
  
  % Frequency sweeps
  %--------------------------------------------------------------------------------
  % Matrix diagonalization and perturbation methods
  %------------------------------------------------------------------------
  
  if crystalSample
    %if ~isfield(Opt,'Perturb'), Opt.Perturb = 0; end
  end
  
  Exp1 = Exp;
  Exp1.mwFreq = [];  % no frequency window: keep resonances outside the sweep range
  Exp1.AccumWeights = Exp.OriWeights;
  
  logmsg(2,'  -entering resfreqs*----------------------------------');
  switch Method
    case {11,15} % matrix diagonalization, hybrid
      [Pdat,Idat,Wdat,Transitions] = resfreqs_matrix(Sys,Exp1,Opt);
    case {12,14} % 2nd-order perturbation theory
      Opt.PerturbOrder = 2;
      [Pdat,Idat,Wdat,Transitions,spec] = resfreqs_perturb(Sys,Exp1,Opt);
    case 13 % 1st-order perturbation theory
      Opt.PerturbOrder = 1;
      [Pdat,Idat,Wdat,Transitions,spec] = resfreqs_perturb(Sys,Exp1,Opt);
  end
  logmsg(2,'  -exiting resfreqs*-----------------------------------');
  Pdat = Pdat/1e3; % MHz -> GHz
  Wdat = Wdat/1e3; % MHz -> GHz
  
  if isempty(Wdat)
    anisotropicWidths = false;
  else
    anisotropicWidths = max(Wdat(:))>0;
  end
  
end

if ~anisotropicIntensities
  logmsg(1,'  neglecting amplitudes, using equal intensities for all lines');
end

nTransitions = size(Pdat,1);
if crystalSample && ~isempty(Exp.CrystalSymmetry)
  nSites = numel(Pdat)/nTransitions/nOrientations;
else
  nSites = 1;
end

% Automatic range detemination for frequency sweeps
if ~FieldSweep && SweepAutoRange
  % everything in GHz
  minFreq = min(Pdat(:));
  maxFreq = max(Pdat(:));
  padding = (maxFreq-minFreq)/5;
  if padding==0, padding = 0.1; end
  if anisotropicWidths
    padding = max(padding,5*max(Wdat(:)));
  end
  padding = max(padding,5*sum(Sys.lw));
  minRange = max(0,minFreq-padding);
  maxRange = maxFreq + padding;
  Exp.mwFreq = [minRange maxRange]; % GHz
  logmsg(1,'  automatic frequency range [%g %g] GHz',...
    Exp.mwFreq(1),Exp.mwFreq(2));
end

%=======================================================================
%=======================================================================


% Analysis of the resonance data
%------------------------------------------------------------------------
if FieldSweep
  if Method~=6
    % Transitions can appear more than once: looping transitions, and
    % transitions with resonances at both positive and negative fields
    duplicateTransitionsPresent = size(unique(Transitions,'rows'),1)<size(Transitions,1);
    if duplicateTransitionsPresent
      fieldSign = sign(max(Pdat,[],2));
      loopingTransitionsPresent = size(unique([Transitions fieldSign],'rows'),1)<size(Transitions,1);
    else
      loopingTransitionsPresent = false;
    end
    if loopingTransitionsPresent && ~crystalSample
      logmsg(0,'** Looping transitions found. Artifacts at coalescence points possible.');
    end
  else
    % hybrid method: Transitions contains replicas of core sys transitions
    duplicateTransitionsPresent = false;
  end
else
  duplicateTransitionsPresent = false;
end

if FieldSweep
  SweepRange = Exp.Field;
else
  SweepRange = Exp.mwFreq;
end
xAxis = linspace(SweepRange(1),SweepRange(2),Exp.nPoints);
Exp.deltaX = xAxis(2)-xAxis(1);


%=======================================================================
%=======================================================================
%    SPECTRUM CONSTRUCTION
%=======================================================================
%=======================================================================

logmsg(1,'-absorption spectrum construction----------------------');

% Line broadening present before convolution (otherwise stick spectrum)
isBroadened = false;

if Opt.ImmediateBinning

  % Lines have already been binned into the spectral vector on the fly during
  % calculation (without anisotropic widths, which gives a stick spectrum)

elseif ~useEigenFields && ~Opt.BruteForce

  % Lines have individual widths, or all the same width (crystal or isotropic
  % spectrum). Widths narrower than 2 increments are not resolved. They stay in
  % Sys.lw and are handled by p_lineshape as for convolution.
  Template = [];  % Gaussian
  isBroadened = true;
  if anisotropicWidths
    % Individual widths are already in Wdat
  elseif Opt.nOctants<0 && Sys.lw(1)>2*Exp.deltaX
    Wdat = Sys.lw(1)*ones(size(Pdat));
    Sys.lw(1) = 0;
  elseif Opt.nOctants<0 && Sys.lw(2)>2*Exp.deltaX
    % Lorentzian template, includes the phase. With the Gaussian template,
    % p_lineshape applies the phase.
    Wdat = Sys.lw(2)*ones(size(Pdat));
    Sys.lw(2) = 0;
    Template.x = 1e5;
    Template.lw = Template.x/20;  % 0.0025 at borders for the integral and mwPhase==0
    Template.y = lorentzian(0:2*Template.x-1,Template.x,Template.lw,-1,mwPhaseLeft);
    mwPhaseLeft = 0;
  else
    Wdat = [];  % no line broadening
    isBroadened = false;
  end

  if ~anisotropicIntensities, Idat = []; end
  Opt.allowNegIntensities = nonEquiPops;

  spec = p_buildspectrum(Pdat,Idat,Wdat,Template,xAxis,Exp,Opt);

else % stick spectrum
  
  logmsg(1,'  constructing stick spectrum (no interpolation)');
  logmsg(1,'  summation over %d orientations',nOrientations);

  if ~isempty(Opt.separate)
    error('Cannot return separate subspectra when constructing stick spectrum.');
  end

  % Bin orientation by orientation to limit the memory footprint
  spec = zeros(1,Exp.nPoints);
  for iOri = 1:nOrientations
    if iscell(Pdat)
      Positions = Pdat{iOri};
      Amplitudes = Idat{iOri};
    else
      Positions = Pdat(:,iOri);
      Amplitudes = Idat(:,iOri);
    end
    if ~anisotropicIntensities
      Amplitudes = 1;
    end
    [~,thisspec,~] = makespec(SweepRange,Exp.nPoints,Positions,Exp.OriWeights(iOri)*Amplitudes);
    spec = spec + thisspec;
  end

  spec = spec * (2*pi); % integral over chi (0..2*pi)
  
  spec = spec/Exp.deltaX;
  
end
%=======================================================================





%=======================================================================
%                         Final activities
%=======================================================================
logmsg(1,'-final-------------------------------------------------');

% Combine branches of looping transitions and resonances at positive and
% negative fields if separate output
%-----------------------------------------------------------------------
if FieldSweep && ~crystalSample
  if strcmpi(Opt.separate,'transitions') && duplicateTransitionsPresent
    [Transitions,~,idx] = unique(Transitions,'rows');
    nTransitions = size(Transitions,1);
    newspec = zeros(nTransitions,Exp.nPoints);
    for k = 1:length(idx)
      newspec(idx(k),:) = newspec(idx(k),:) + spec(k,:);
    end
    spec = newspec;
    clear newspec;
  end
end


% Convolution with line shape, derivatives, field modulation
%-----------------------------------------------------------------------
if FieldSweep, unitstr = 'mT'; else, unitstr = 'GHz'; end
spec = p_lineshape(xAxis,spec,Sys.lw,derivsLeft,mwPhaseLeft,Exp,unitstr,Opt.PaddingMultiplier,isBroadened);

% Assign output
%-----------------------------------------------------------------------
info.Transitions = Transitions;
info.nSites = nSites;
info.nOrientations = nOrientations;

end

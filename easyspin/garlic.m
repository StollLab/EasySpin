% garlic    Simulates isotropic and fast-motion cw EPR spectra 
%
%   garlic(Sys,Exp)
%   garlic(Sys,Exp,Opt)
%   spec = ...
%   [B,spec] = ...
%   [B,spec,info] = ...
%
%   Computes the solution cw EPR spectrum of systems with
%   an unpaired electron and arbitrary numbers of nuclear spins.
%
%   Sys: spin system structure
%     g            isotropic g factor or 3 principal values of g
%     Nucs         string with comma-separated list of isotopes
%     n            vector of number of equivalent nuclei (default all 1)
%     A            vector of hyperfine couplings (MHz)
%     lw           vector with FWHM line widths (mT)
%                   1 element:  GaussianFWHM
%                   2 elements: [GaussianFWHM LorentzianFWHM]
%     lwpp         peak-to-peak line widths (mT), same format as Sys.lw
%
%     tcorr        rotational correlation time for fast-motion linewidths (s)
%     logtcorr     log10 of the rotational correlation time (s)
%     Diff         rotational diffusion rate (s^-1), Diff = 1/(6*tcorr)
%     logDiff      log10 of the rotational diffusion rate (s^-1)
%                  Give only one of these four. If none is given or tcorr is
%                  zero, the isotropic spectrum is computed.
%
%   Exp:  experimental parameter settings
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
%      Temperature         temperature, in K; if omitted: high-temperature limit
%
%  Opt:  simulation parameters
%      Verbosity    log level (0 none, 1 normal, 2 very verbose)
%      Method       method used to calculate line positions:
%                     'exact' - Breit-Rabi solver
%                     'perturb1','perturb2','perturb3','perturb4','perturb5'
%      AccumMethod  method used to construct spectrum
%                     'binning' - stick spectrum with line shape convolution
%                     'template' - interpolative construction using line shape template
%                     'explicit' - explicit evaluation of line shape for each line
%      IsoCutoff    relative isotopologue abundance cutoff threshold
%                     between 0 and 1, default 1e-6
%      separate     subspectra output, '' (default) or 'components'
%
%   Output
%     B                magnetic field axis (mT)
%     spec             spectrum (arbitrary units)
%     info             structure with details about the calculation
%
%     If no output parameter is specified, the simulated spectrum is plotted.

function varargout = garlic(Sys,Exp,Opt)

varargout = cell(1,nargout);
if nargin==0, help(mfilename); return; end

switch nargin
  case 1, error('Experimental parameters (2nd input) are missing!');
  case 2, Opt = [];
  case 3
  otherwise, error('Wrong number of input parameters!');
end

switch nargout
  case {0,1,2,3}
  otherwise, error('Wrong number of output parameters!');
end

% Check MATLAB version and expiry date
error(eschecker('internal'));
warning(chkmlver);

% Get time for performance report at the end
startTime = tic;

if ~isstruct(Exp)
  error('The second input (Exp) must be a structure.');
end

if ~isfield(Opt,'Verbosity')
  Opt.Verbosity = 0;  % log level
end

logmsg(Opt.Verbosity);

if logmsg>=1, logmsg(1,'=begin=garlic=====%s=================',char(datetime)); end


%-------------------------------------------------------------------------
% Process experiment structure
%-------------------------------------------------------------------------
DefaultExp.nPoints = 1024;
DefaultExp.Harmonic = [];
DefaultExp.ModAmp = 0;
DefaultExp.mwPhase = 0;
DefaultExp.mwMode = 'perpendicular';
DefaultExp.Temperature = NaN;  % high-temperature limit
DefaultExp.lightBeam = '';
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
if ~FieldSweep && Exp.Field==0
  error('Exp.Field cannot be zero.');
end
Exp.FrequencySweep = ~FieldSweep;
Exp.(SweepAxis) = SweepRange;
SweepAutoRange = isempty(SweepRange);

% Microwave phase
if ~FieldSweep
  % flip dispersion lineshape depending on field or freq sweep
  Exp.mwPhase = -Exp.mwPhase;
end

% Resonator mode
if ~ischar(Exp.mwMode) || ~any(strcmp(Exp.mwMode,{'perpendicular','parallel'}))
  error('Exp.mwMode must be either ''perpendicular'' or ''parallel''.');
end
logmsg(1,'  resonator mode: %s',Exp.mwMode);

% Temperature (NaN: high-temperature limit)
if ~p_temperature(Exp)
  Exp.Temperature = NaN;
end

% Photoselection and partial ordering are not supported
if ~isempty(Exp.lightBeam)
  error('Photoselection (via Exp.lightBeam) is not supported.')
end
if ~isempty(Exp.Ordering)
  error('Partial ordering (via Exp.Ordering) is not supported.')
end

% Sample orientation has no effect on isotropic spectra
orientationFields = {'SampleFrame','SampleRotation','MolFrame','CrystalSymmetry'};
for k = 1:numel(orientationFields)
  f = orientationFields{k};
  if ~isempty(Exp.(f))
    logmsg(1,'  Exp.%s has no effect on isotropic spectra, ignoring it',f);
  end
end
%-------------------------------------------------------------------------


%-------------------------------------------------------------------------
% Process simulation options
%-------------------------------------------------------------------------
% Obsolete options
if isfield(Opt,'Output')
  error('Options.Output is obsolete. Use Options.separate instead.');
end

if ~isfield(Opt,'IsoCutoff')
  Opt.IsoCutoff = 1e-6;
else
  if Opt.IsoCutoff<0 || Opt.IsoCutoff>1
    error('Options.IsoCutoff must be between 0 and 1.');
  end
end

% Process Opt.separate
if ~isfield(Opt,'separate'), Opt.separate = ''; end
[separateOutput,err] = parseoption(Opt,'separate',{'','components','transitions','orientations','sites'});
error(err);
separateComponentSpectra = separateOutput==2;
separateTransitionSpectra = separateOutput==3;
separateOrientationSpectra = separateOutput==4;
separateSiteSpectra = separateOutput==5;
if separateTransitionSpectra || separateSiteSpectra || separateOrientationSpectra
  separateComponentSpectra = true;
end

if separateTransitionSpectra
  error('garlic does not support Opt.separate=''transitions''.')
end
if separateSiteSpectra
  error('garlic does not support Opt.separate=''sites''.')
end
if separateOrientationSpectra
  error('garlic does not support Opt.separate=''orientations''.')
end

% Stretch factor for automatically detected field range
if ~isfield(Opt,'Stretch')
  Opt.Stretch = 0.25;
end

% Maximum number of Newton-Raphson or fixed-point iteration steps
if ~isfield(Opt,'MaxIterations')
  Opt.MaxIterations = 15;
end

% Relative tolerance of the iterative resonance field computation (field
% sweeps only): if the relative iteration-to-iteration change of the
% resonance field falls below this value, the computation is stopped.
if isfield(Opt,'Accuracy')
  error('Opt.Accuracy is obsolete. Use Opt.ResFieldTolerance instead.');
end
if ~isfield(Opt,'ResFieldTolerance')
  Opt.ResFieldTolerance = 1e-12;
end

% Method for computation of the resonance fields
if isfield(Opt,'PerturbOrder')
  error('Options.PerturbOrder is obsolete. Use Options.Method = ''perturb2'' etc instead.');
end
if ~isfield(Opt,'Method'), Opt.Method = 'exact'; end
switch Opt.Method
  case 'exact',    Opt.perturbOrder = 0;  % exact calculation, Breit/Rabi
  case 'perturb',  Opt.perturbOrder = 5;
  case 'perturb1', Opt.perturbOrder = 1;
  case 'perturb2', Opt.perturbOrder = 2;
  case 'perturb3', Opt.perturbOrder = 3;
  case 'perturb4', Opt.perturbOrder = 4;
  case 'perturb5', Opt.perturbOrder = 5;
  otherwise
    error('Unknown method ''%s''.',Opt.Method);
end

%-------------------------------------------------------------------------


%==================================================================
% Loop over components and isotopologues
%==================================================================
thirdOutput = nargout>=3;
[xAxis,spec,info] = compisoloop(@garlic_single,Sys,Exp,Opt,SweepAutoRange,thirdOutput,separateComponentSpectra);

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
logmsg(1,'=end=garlic=======%s=================\n',elapsedtime(toc(startTime)));

end


%==================================================================
% Single-isotopologue spectrum
%==================================================================
% Exp and Opt have been parsed by garlic(). The swept quantity (Exp.Field
% for field sweeps, Exp.mwFreq for frequency sweeps) holds the sweep range,
% which is empty for automatic range determination.
function [xAxis,spec,info] = garlic_single(Sys,Exp,Opt)

FieldSweep = ~Exp.FrequencySweep;
if FieldSweep
  SweepAutoRange = isempty(Exp.Field);
else
  SweepAutoRange = isempty(Exp.mwFreq);
end
mwPhaseLeft = Exp.mwPhase;
ParallelMode = strcmp(Exp.mwMode,'parallel');
useTemperature = ~isnan(Exp.Temperature);
PerturbOrder = Opt.perturbOrder;

%-------------------------------------------------------------------------
% System structure check
%-------------------------------------------------------------------------

[Sys,err] = validatespinsys(Sys);
error(err);
if Sys.MO_present, error('garlic does not support Sys.Ham* parameters!'); end
if any(Sys.L(:)), error('garlic does not support Sys.L!'); end

if (Sys.nElectrons~=1) || (isfield(Sys,'L') && any(Sys.L))
  error('Only systems with one electron spin S=1/2 are supported.');
elseif Sys.S~=1/2
  error('Only systems with electron spin S=1/2 are supported.');
end
if isfield(Sys,'Exchange') && (Sys.Exchange~=0)
  error('garlic does not support Heisenberg exchange.');
end
if isfield(Sys,'nn') && any(Sys.nn(:)~=0)
  error('garlic does not support nuclear-nuclear couplings (Sys.nn).');
end

% Rotational dynamics: fast-motion regime if a finite diffusion rate is given,
% isotropic limit otherwise
Diff = p_rotdiffusion(Sys,false);
FastMotionRegime = ~isempty(Diff) && ~all(isinf(Diff));
if FastMotionRegime
  if any(Diff~=Diff(1))
    error('garlic supports only isotropic rotational diffusion. Give a single value in Sys.tcorr, Sys.logtcorr, Sys.Diff or Sys.logDiff.');
  end
  if Diff(1)==0
    error('The rotational diffusion rate is zero. garlic needs a non-zero rate for fast-motion spectra.');
  end
  tcorr = 1/(6*Diff(1));  % s
  if tcorr<1e-13
    error('Correlation time too small (%g seconds).',tcorr);
  end
  if isfield(Sys,'n')
    if any(Sys.n>1)
      error('garlic cannot simulate fast-motion spectra for spin systems with equivalent nuclei (Sys.n>1).\n Rewrite the spin system without Sys.n.');
    end
  end
  if isfield(Sys,'Potential')
    error('garlic cannot simulate fast-motion spectra with an orienting potential (Sys.Potential).');
  end
end

ConvolutionBroadening = any(Sys.lw>0) || FastMotionRegime;

% Detection harmonic and field modulation amplitude
[Exp,derivsLeft] = p_harmonic(Exp,FieldSweep,ConvolutionBroadening);

%-------------------------------------------------------------------------

% Method for spectrum construction
if ~isfield(Opt,'AccumMethod') || isempty(Opt.AccumMethod)
  if FastMotionRegime
    Opt.AccumMethod = 'explicit';
  else
    Opt.AccumMethod = 'binning';
  end
end
if FastMotionRegime && strcmp(Opt.AccumMethod,'binning')
  error('Cannot use delta binning (Options.AccumMethod=''binning'') in the fast-motion regime.');
end

%-------------------------------------------------------------------------

if Sys.fullg
  giso = mean(eig(Sys.g(1:3,:)));
else
  giso = mean(Sys.g(1,:));
end
if FieldSweep
  mwFreq = Exp.mwFreq*1e9; % GHz -> Hz
  CentralResonance = (mwFreq*planck)/(bmagn*giso)*1e3; % mT, absence of nuclei
else
  CentralResonance = bmagn*giso*Exp.Field*1e-3/planck; % Hz
end

if FastMotionRegime
  if FieldSweep
    FastMotionLw = fastmotion(Sys,CentralResonance,tcorr,'field'); % mT
  else
    FastMotionLw = fastmotion(Sys,Exp.Field,tcorr,'freq'); % MHz
  end
  if all(FastMotionLw==0)
    error('All calculated fast-motion linewidths for rotational diffusion are zero. Please provide full tensors, and not just isotropic averages.');
  elseif any(FastMotionLw<=0)
    error('Some calculated fast-motion linewidths are negative. They must be positive.');
  end
end

if Sys.nNuclei>0
  I_all = Sys.I;
  gn = Sys.gn;
  if ~Sys.fullA
    a_all = mean(Sys.A,2).'*1e6; % isotropic A values, MHz -> Hz
  else
    for iNuc=1:Sys.nNuclei
      Adiag_ = eig(Sys.A((iNuc-1)*3+(1:3),:));
      a_all(iNuc) = mean(Adiag_)*1e6; %#ok % isotropic A values, MHz -> Hz  
    end
  end
  n_all = Sys.n;
  if FieldSweep
    % Make sure mw frequency is larger than zero field splitting.
    zfSplitting = sum(abs(a_all).*(I_all+0.5)); % approximate
    if mwFreq<zfSplitting
      fprintf(['Microwave frequency (%f GHz) is smaller than\nlargest splitting ' ...
        'of levels at zero field (estimate %f GHz).\nSpectrum might be inaccurate.\n' ...
        'Consider using the function pepper() instead.\n'],mwFreq/1e9,zfSplitting/1e9);
    end
  end
  if any(I_all==0)
    error('Nuclei with spin 0 present. Cannot compute spectrum.');
  end
  if any(a_all==0)
    error('Nuclei with hyperfine coupling 0 present. Cannot compute spectrum.');
  end
  a_all = a_all*planck;   % Hz -> Joule
end

logmsg(1,'Computing resonance shifts...');

Shifts = cell(1,Sys.nNuclei);
Amplitudes = cell(1,Sys.nNuclei);

for iNucGrp = 1:Sys.nNuclei
  
  if n_all(iNucGrp)==0
    Shifts{iNucGrp} = 0;
    Amplitudes{iNucGrp} = 1;
    continue
  end

  [I_this,nn] = equivcouple(I_all(iNucGrp),n_all(iNucGrp));
  nLines = (2*I_all(iNucGrp)+1)^n_all(iNucGrp);
  nFSpins = numel(nn);
  aiso = a_all(iNucGrp); % Joule
  aiso = abs(aiso);
  
  Positions = [];
  Intensities = [];

  if FieldSweep
    
    % Field sweep
    %-------------------------------------------------------------------
    if PerturbOrder==0
      logmsg(1,'  Breit-Rabi solver, relative tolerance %g',Opt.ResFieldTolerance);
      maxIterationsDone = -1;
      
      % Fixed-point iteration, based on the Breit-Rabi formula
      % J. A. Weil, J. Magn. Reson. 4, 394-399 (1971)
      gammae = giso*bmagn;
      h = planck;
      for iF = 1:nFSpins
        if nn(iF)==0, continue; end
        I = I_this(iF);
        mI = -I:I;
        B_ = 0;
        RelChangeB = Inf;
        gamman = 0; % to obtain start field, neglect NZI
        for iter = 1:Opt.MaxIterations
          nu = mwFreq + gamman/h*B_;
          q = 1 - (aiso./(2*h*nu)).^2;
          Bnew = aiso./(gammae+gamman)./q.* ...
            (-mI+sign(aiso)*sqrt(mI.^2+q.*((h*nu/aiso).^2 - (I+1/2)^2)));
          if ~isreal(Bnew)
            error('Hyperfine coupling too large compared to microwave frequency. Cannot compute resonance field positions. Use pepper() instead.');
          end
          if B_~=0, RelChangeB = 1 - Bnew./B_; end
          B_ = Bnew;
          gamman = gn(iNucGrp)*nmagn; % re-include NZI
          if abs(RelChangeB)<Opt.ResFieldTolerance, break; end
        end
        if iter>maxIterationsDone, maxIterationsDone = iter; end
        if iter==Opt.MaxIterations
          error('Breit-Rabi solver didn''t converge after %d iterations!',iter);
        end
        Positions = [Positions B_];  %#ok
        Intensities = [Intensities nn(iF)/nLines*ones(size(B_))];  %#ok
      end
      logmsg(1,'  maximum %d iterations done',maxIterationsDone);
      
    else
      logmsg(1,'  perturbation expansion, order %d, relative tolerance %g',PerturbOrder,Opt.ResFieldTolerance);
      
      % Based on \Delta E - h nu = 0 with a 5th-order Taylor expansion in aiso of
      % the Breit-Rabi expression for \Delta E. The resulting polynomial in aiso with terms
      % (0,aiso,aiso^2,aiso^3,aiso^4,...) is also a polynomial in B with the same terms
      % (B,0,1/B,1/B^2,1/B^3,...)
      maxIterationsDone = -1;
      pre = aiso .* (aiso/(giso*bmagn+gn(iNucGrp)*nmagn)/2).^(1:4);
      for iF = 1:nFSpins
        if nn(iF)==0, continue; end
        I = I_this(iF);
        for mI = -I:I
          c(6) = pre(4) * mI * (1+6*(I-1)*I*(I+1)*(I+2)-10*(-3+2*I*(I+1))*mI^2+14*mI^4);
          c(5) = pre(3) *      (I-2*I^3-I^4+6*(I^2+I-1)*mI^2-5*mI^4);
          c(4) = pre(2) * mI * (1-2*I*(I+1)+2*mI^2);
          c(3) = pre(1) *      (I*(I+1)-mI^2);
          c(2) = aiso*mI - mwFreq*planck;
          c(1) = giso*bmagn;
          % Newton-Raphson
          % Usually between 2 and 4 steps are necessary, never more than 7
          n = PerturbOrder+1;
          c = c(1:n);
          dc = (n-1:-1:1).*c(1:n-1);
          Bb = -c(2)/c(1); % first-order as start guess
          dB = Bb;
          for iter = 1:Opt.MaxIterations
            if abs(dB/Bb)<Opt.ResFieldTolerance, break; end
            dB = polyval(c,Bb)/polyval(dc,Bb);
            Bb = Bb - dB;
          end
          if iter>maxIterationsDone, maxIterationsDone = iter; end
          if iter==Opt.MaxIterations
            error('Newton-Raphson has convergence problem!');
          end
          Positions(end+1) = Bb;  %#ok % T
          Intensities(end+1) = nn(iF)/nLines;  %#ok
        end
      end
      logmsg(1,'  maximum %d iterations done',maxIterationsDone);
      
    end
    Positions = Positions*1e3; % T -> mT

  else
    
    % Frequency sweep
    %-------------------------------------------------------------------
    if PerturbOrder==0
      logmsg(1,'  Breit-Rabi formula');
      
      % Breit-Rabi formula, J. A. Weil, J. Magn. Reson. 4, 394-399 (1971), [1]
      B_ = Exp.Field*1e-3; % T
      gebB = giso*bmagn*B_;
      gnbB = gn(iNucGrp)*nmagn*B_;
      for iF = 1:nFSpins
        if nn(iF)==0, continue; end
        I = I_this(iF);
        mI = -I:I;
        alpha = (gebB+gnbB)/aiso/(I+1/2);
        E1 = -aiso/4-gnbB*(mI+1/2)+(I+1/2)*aiso/2*sqrt(1+2*(mI+1/2)/(I+1/2)*alpha+alpha^2);
        E2 = -aiso/4-gnbB*(mI-1/2)-(I+1/2)*aiso/2*sqrt(1+2*(mI-1/2)/(I+1/2)*alpha+alpha^2);
        nu_ = (E1-E2)/planck; % J -> Hz
        Positions = [Positions nu_];   %#ok % Hz
        Intensities = [Intensities nn(iF)/nLines*ones(size(nu_))];  %#ok
      end
      
    else
      logmsg(1,'  perturbation theory, order %d',PerturbOrder);
      
      % Taylor expansion in aiso around 0 of the Breit-Rabi expression for \Delta E.
      B_ = Exp.Field*1e-3;
      pre = aiso .* (aiso/(giso*bmagn*B_+gn(iNucGrp)*nmagn*B_)/2).^(1:4);
      for iF = 1:nFSpins
        if nn(iF)==0, continue; end
        I = I_this(iF);
        for mI = -I:I
          c(1) = giso*bmagn*B_; % all c(:) in Joule
          c(2) = aiso*mI;
          c(3) = pre(1) *      (I*(I+1)-mI^2);
          c(4) = pre(2) * mI * (1-2*I*(I+1)+2*mI^2);
          c(5) = pre(3) *      (I-2*I^3-I^4+6*(I^2+I-1)*mI^2-5*mI^4);
          c(6) = pre(4) * mI * (1+6*(I-1)*I*(I+1)*(I+2)-10*(-3+2*I*(I+1))*mI^2+14*mI^4);
          dE = sum(c(1:PerturbOrder+1));
          nu_ = dE/planck; % Joule -> Hz
          Positions(end+1) = nu_;   %#ok % Hz
          Intensities(end+1) = nn(iF)/nLines;  %#ok
        end
      end
      
    end

  end
  % Positions were computed with |a|, so for a<0 the mI order is reversed.
  % Flip to match the mI order of the fast-motion linewidths.
  if a_all(iNucGrp)<0
    Positions = fliplr(Positions);
    Intensities = fliplr(Intensities);
  end
  Shifts{iNucGrp} = Positions - CentralResonance; % field sweep: mT; freq sweep: Hz
  Amplitudes{iNucGrp} = Intensities;
  
  logmsg(1,'  spin group %d: %d F spins, %d lines',iNucGrp,nFSpins,numel(Shifts{iNucGrp}));
end

% Statistics: minimum, maximum, number of lines
%--------------------------------------------------------------
nPeaks = 1;
posmax = CentralResonance;
posmin = CentralResonance;
for iShift = 1:numel(Shifts)
  nPeaks = nPeaks * numel(Shifts{iShift});
  posmax = posmax + max(Shifts{iShift});
  posmin = posmin + min(Shifts{iShift});
end
logmsg(1,'  total %d lines',nPeaks);


% Line widths: mT for field sweeps, MHz for frequency sweeps
if FastMotionRegime
  % Add Lorentzian
  LorentzianLw = FastMotionLw + Sys.lw(2);
  Sys.lw(2) = 0;
  maxLw = max(max(LorentzianLw),Sys.lw(1));
else
  LorentzianLw = Sys.lw(2);
  maxLw = max(Sys.lw);
end

% Autoranging
%--------------------------------------------------------------
if SweepAutoRange
  if FieldSweep
    posrange = (posmax-posmin)*Opt.Stretch; % mT
    minrange = 1; % mT
    Exp.Field = [posmin,posmax] + [-1 1]*max([5*maxLw,posrange,minrange]);
    Exp.Field(1) = max(Exp.Field(1),0);
    logmsg(1,'  automatic field range from %g mT to %g mT',Exp.Field(1),Exp.Field(2));
  else
    posrange = (posmax-posmin)*Opt.Stretch; % Hz
    minrange = 1e6; % Hz
    Exp.mwFreq = [posmin,posmax] + [-1 1]*max([5*maxLw*1e6,posrange,minrange]);
    Exp.mwFreq(1) = max(Exp.mwFreq(1),0);
    Exp.mwFreq = Exp.mwFreq/1e9; % Hz -> GHz
    logmsg(1,'  automatic frequency range from %g GHz to %g GHz',Exp.mwFreq(1),Exp.mwFreq(2));
  end
end

if FieldSweep
  logmsg(1,'  spectral spread %g mT\n  g=%g resonance at %g mT',(posmax-posmin),giso,CentralResonance);
else
  logmsg(1,'  spectral spread %g MHz\n  g=%g resonance at %g GHz',(posmax-posmin)/1e6,giso,CentralResonance/1e9);
end

% Combining shifts and intensities
%--------------------------------------------------------------
logmsg(1,'Combining line shifts and line multiplicities...');
if nPeaks>1
  Positions = allcombinations(Shifts{:},'+') + CentralResonance;
  Intensities = allcombinations(Amplitudes{:},'*');
else
  Positions = CentralResonance;
  Intensities = 1;
end
if ~FieldSweep
  Positions = Positions/1e9; % Hz -> GHz
end

% Negative fields: add mirrored lines at -B (time reversal symmetry)
if FieldSweep && Exp.Field(1)<0
  if Exp.Field(2)>0
    Positions = [Positions(:); -Positions(:)];
    Intensities = [Intensities(:); Intensities(:)];
    if ~isscalar(LorentzianLw)
      LorentzianLw = [LorentzianLw(:); LorentzianLw(:)];
    end
  else
    Positions = -Positions;
  end
end

% Line intensities
%--------------------------------------------------------------
logmsg(1,'Computing overall line intensities...');
if ParallelMode
  % Parallel mode: no intensities
  Intensities = zeros(size(Intensities));
else

  % Transition rate
  g1mean2 = giso^2;
  TransitionRate = (8*pi^2)*g1mean2*(bmagn/planck/1e9/2)^2;
  Intensities = Intensities*TransitionRate;
  
  % 1/g factor (mT/MHz)
  if FieldSweep
    dBdE = planck/(giso*bmagn)*1e9;
    Intensities = Intensities*dBdE;
  end
  
  % Temperature: thermal equilibrium polarization
  if useTemperature
    if FieldSweep
      DeltaE = planck*Exp.mwFreq*1e9;  % Joule
    else
      DeltaE = bmagn*giso*Exp.Field*1e-3;  % Joule
    end
    e = exp(-DeltaE/boltzm/Exp.Temperature);
    Population = [1 e]/(1+e);
    Polarization = Population(1) - Population(2);
    Intensities = Intensities*Polarization;
  elseif ~FieldSweep
    % No temperature: high-temperature limit of the two-level polarization,
    % tanh(DeltaE/(2kT)) ≈ DeltaE/(2kT), with kT replaced by h*nuRef/2.
    % (Field sweeps: DeltaE = h*mwFreq = h*nuRef for all lines, so polarization is 1.)
    nuRef = 1;  % reference frequency, GHz
    DeltaE = Positions;  % transition energy of each line, GHz
    Polarization = DeltaE/nuRef;
    Intensities = Intensities.*Polarization;
  end
  
end


%===================================================================
% Spectrum construction
%===================================================================

% (1) Initial spectrum construction
%-------------------------------------------------------------------
fwhmG = Sys.lw(1);
if FieldSweep
  SweepRange = Exp.Field;
  unitstr = 'mT';
else
  SweepRange = Exp.mwFreq;
  unitstr = 'GHz';
  fwhmG = fwhmG/1e3; % MHz -> GHz
  LorentzianLw = LorentzianLw/1e3; % MHz -> GHz
end
xAxis = linspace(SweepRange(1),SweepRange(2),Exp.nPoints);

[xAxisFine,spec,LorentzianLw,derivsLeft,mwPhaseLeft] = ...
  accumulatelines(xAxis,Positions,Intensities,LorentzianLw,Opt.AccumMethod,derivsLeft,mwPhaseLeft);

% (2) Convolutional broadening, derivatives, field modulation
%-------------------------------------------------------------------
isBroadened = ~strcmp(Opt.AccumMethod,'binning');
spec = p_lineshape(xAxisFine,spec,[fwhmG LorentzianLw],derivsLeft,mwPhaseLeft,Exp,unitstr,0,isBroadened);

if numel(xAxisFine)~=numel(xAxis)
  logmsg(1,'Re-interpolation (%d -> %d points)...',numel(xAxisFine),numel(xAxis));
  spec = interp1(xAxisFine,spec,xAxis);
end

%===================================================================

info.resfields = Positions;

end


%===================================================================
%===================================================================
%===================================================================
% Accumulate the line spectrum on a sweep axis that is fine enough for the
% Lorentzian width. The template and explicit methods include the Lorentzian
% broadening and the derivatives (explicit: also the phase; template: the
% phase is left to p_lineshape); binning returns a stick spectrum.
function [xAxisFine,spec,fwhmL,derivsLeft,mwPhaseLeft] = accumulatelines(xAxis,Positions,Intensities,LorentzianLw,method,derivsLeft,mwPhaseLeft)

SweepRange = xAxis([1 end]);
fwhmL = LorentzianLw;

switch method
  case 'template'
    % Accumulate spectrum by interpolating from a pre-computed template lineshape
    logmsg(1,'Constructing spectrum using Lorentzian lineshape template...');
    if LorentzianLw==0
      error('Cannot use templated lineshape accumulation with zero Lorentzian linewidth.');
    end

    dxFine = min(xAxis(2)-xAxis(1),min(LorentzianLw)/5);
    xAxisFine = linspace(SweepRange(1),SweepRange(2),round(diff(SweepRange)/dxFine+1));
    x0T = 1e5;
    wT = x0T/20; % 0.0025 at borders for the integral
    xT = 0:2*x0T-1;
    Template = lorentzian(xT,x0T,wT,derivsLeft-1);  % lisum1i differentiates once
    if isscalar(LorentzianLw)
      LorentzianLw = LorentzianLw*ones(size(Positions));
    end
    % lisum1i scales amplitudes for an integral template only; each derivative
    % of the template needs an additional factor wT/lw
    Intensities = Intensities(:).*(wT./LorentzianLw(:)).^derivsLeft;
    spec = lisum1i(Template,x0T,wT,Positions,Intensities,LorentzianLw,xAxisFine);
    fwhmL = 0;
    derivsLeft = 0;

  case 'explicit'
    % Accumulate spectrum by explicit evaluation of lineshape function
    logmsg(1,'Constructing spectrum with explicit Lorentzian lineshapes...');
    if LorentzianLw==0
      error('Cannot use explicit accumulation with zero Lorentzian linewidth.');
    end

    dxFine = min(xAxis(2)-xAxis(1),min(LorentzianLw)/5);
    xAxisFine = linspace(SweepRange(1),SweepRange(2),round(diff(SweepRange)/dxFine+1));
    if isscalar(LorentzianLw)
      LorentzianLw = LorentzianLw*ones(size(Positions));
    end
    spec = 0;
    for iLine = 1:numel(Positions)
      spec = spec + Intensities(iLine)*lorentzian(xAxisFine,Positions(iLine),LorentzianLw(iLine),derivsLeft,mwPhaseLeft);
    end
    fwhmL = 0;
    derivsLeft = 0;
    mwPhaseLeft = 0;

  case 'binning'
    % Accumulate spectrum by binning of delta peaks
    logmsg(1,'Constructing stick spectrum using binning...');
    xAxisFine = xAxis;
    dx = xAxis(2) - xAxis(1);
    [~,spec,nOut] = makespec(SweepRange,numel(xAxis),Positions,Intensities);
    if nOut(1)>0
      logmsg(0,'** Spectrum exceeds sweep range. Artifacts at lower limit possible.');
    end
    if nOut(2)>0
      logmsg(0,'** Spectrum exceeds sweep range. Artifacts at upper limit possible.');
    end
    spec = spec/dx;

  otherwise
    error('\n  Unknown method ''%s'' in Options.AccumMethod.\n',method);

end

end


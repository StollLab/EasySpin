% salt  ENDOR spectra simulation
%
%   salt(Sys,Exp)
%   salt(Sys,Exp,Opt)
%   spec = salt(...)
%   [rf,spec] = salt(...)
%   [rf,spec,info] = salt(...)
%
%   Input:
%   - Sys: spin system structure specification
%       S, g, gFrame, Nucs, A, AFrame, Q, QFrame etc.
%       lwEndor     FWHM Endor line width [Gaussian,Lorentzian]
%   - Exp: experiment specification
%       mwFreq        spectrometer frequency, in GHz
%       Field         magnetic field, in mT
%       rfFreq        rf sweep range, [min max] or vector of values, in MHz
%                     (omit for automatic range)
%       nPoints       number of points
%       Temperature   temperature of the sample, by default off (NaN)
%       ExciteWidth   ENDOR excitation width, FWHM, in MHz, combined with Sys.lwAnisoG
%   - Opt: simulation options
%       Verbosity           0, 1, 2
%       Method        'matrix', 'perturb1', 'perturb2'='perturb'
%       separate      '', 'components', 'transitions', 'sites', 'orientations'
%       GridSize      grid size;  N1, [N1 Ninterp]
%       Transitions, Threshold, GridSymmetry
%       Intensity, Enhancement, Sites
%
%   Output:
%   - rf:     the radiofrequency axis, in MHz
%   - spec:   the spectrum or spectra
%   - info:    structure with details of the calculation
%
%   If no output argument is given, the simulated spectrum is plotted.

function varargout = salt(Sys,Exp,Opt)

if nargin==0, help(mfilename); return; end

% Check expiry date
error(eschecker('internal'));

% Check Matlab version.
warning(chkmlver);

% Get time for performance prompt at the end.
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
% is used in logmsg(), which does the display.
if ~isfield(Opt,'Verbosity'), Opt.Verbosity = 0; end
logmsg(Opt.Verbosity);

if logmsg>=1, logmsg(1,'=begin=salt=======%s=================',char(datetime)); end
logmsg(2,'  log level %d',logmsg);
logmsg(1,'-general-----------------------------------------------');


%=======================================================================
% Experiment structure, contains experimental settings
%=======================================================================

% Documented fields and their defaults (mandatory parameters are set to NaN)
DefaultExp.Field = NaN;
DefaultExp.mwFreq = NaN;
DefaultExp.nPoints = 1024;
DefaultExp.Temperature = NaN;
DefaultExp.ExciteWidth = [];

DefaultExp.Ordering = [];
DefaultExp.SampleRotation = [];
DefaultExp.SampleFrame = [];
DefaultExp.CrystalSymmetry = '';
DefaultExp.MolFrame = [];

DefaultExp.Harmonic = 0;

% RF sweep range ([] for automatic range), number of points; also checks
% for obsolete fields (before adding defaults, since a vector of axis
% values sets Exp.nPoints)
[~,rfRange,Exp,xValues] = p_sweepaxis(Exp,{'rfFreq'},true);

% Make user-given fields case-insensitive.
Exp = adddefaults(Exp,DefaultExp);

Exp.rfFreq = rfRange;
SweepAutoRange = isempty(Exp.rfFreq);

% Photoselection is not supported
if isfield(Exp,'lightBeam') && ~isempty(Exp.lightBeam)
  error('Photoselection (via Exp.lightBeam) is not supported.')
end

% Error if vital parameters are missing.
if ~isnumeric(Exp.Field) || ~isscalar(Exp.Field) || isnan(Exp.Field)
  error('Exp.Field is missing or not a single value. Give the magnetic field in mT.');
end
if Exp.Field<0, error('Exp.Field cannot be negative.'); end

% Excitation width: [] or Inf means all spins are excited
if ~isempty(Exp.ExciteWidth) && (~isnumeric(Exp.ExciteWidth) || ~isscalar(Exp.ExciteWidth) || ~(Exp.ExciteWidth>0))
  error('Exp.ExciteWidth must be a positive number.');
end
selectiveExcitation = ~isempty(Exp.ExciteWidth) && isfinite(Exp.ExciteWidth);

if ~isnumeric(Exp.mwFreq) || ~isscalar(Exp.mwFreq) || ~isreal(Exp.mwFreq) || ~(isnan(Exp.mwFreq) || Exp.mwFreq>0)
  error('Exp.mwFreq must be a single positive value, in GHz.');
end
if isnan(Exp.mwFreq) && selectiveExcitation
  error('Experiment.mwFreq is missing! It is needed, since Exp.ExciteWidth is given.');
end

% Temperature (NaN: high-temperature limit)
if ~p_temperature(Exp)
  Exp.Temperature = NaN;
end

% Detect sample type (disordered, partially ordered, crystal)
[Exp,Opt] = p_sampletype(Exp,Opt);
crystalSample = Opt.crystalSample;

if Opt.partiallyOrderedSample
  error('Partially ordered samples are not implemented in salt.')
end

% No field modulation in ENDOR
if isfield(Exp,'ModAmp') && ~isempty(Exp.ModAmp) && any(Exp.ModAmp(:)~=0)
  error('salt does not support field modulation (Exp.ModAmp).');
end

if isfield(Exp,'lwAnisoG') || isfield(Exp,'HStrain')
  error('Use Sys.lwAnisoG (in the spin system, not the experiment structure).');
end

%==========================================================================


% Processing Options structure
%==========================================================================
% Error if obsolete option is specified
if isfield(Opt,'nKnots')
  error('Options.nKnots is obsolete. Use Options.GridSize instead, e.g. Options.GridSize = 91.');
end

if isfield(Opt,'Symmetry')
  error('Options.Symmetry is obsolete. Use Options.GridSymmetry instead, e.g. Options.GridSymmetry = ''D2h''.');
end

if isfield(Opt,'Convolution')
  error('Options.Convolution is obsolete! Please remove from code!');
end

if isfield(Opt,'Width')
  error('Options.Width is obsolete! Please remove from code.');
end

if isfield(Opt,'nSpline')
  error('Options.nSpline is obsolete. Use a second number in Options.GridSize instead, e.g. Options.GridSize = [19 5] for Options.nSpline = 5.');
end

if isfield(Opt,'LineShape')
  error('Options.LineShape is obsolete. Use System.lwEndor instead.');
end

if isfield(Opt,'Output')
  error('Options.Output is obsolete. Use Options.separate instead.');
end

if ~isfield(Opt,'IsoCutoff'), Opt.IsoCutoff = 1e-4; end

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

% Method: 'matrix' or 'perturb', 'perturb1', 'perturb2', stored as an index
% in Opt.methodID (1 matrix, 2 perturbation theory)
if ~isfield(Opt,'Method'), Opt.Method = 'matrix'; end
[Method,err] = parseoption(Opt,'Method',{'matrix','perturb','perturb1','perturb2'});
error(err);
switch Method
  case 1, Opt.PerturbOrder = 0; Method = 1;
  case 2, Opt.PerturbOrder = 1; Method = 2;
  case 3, Opt.PerturbOrder = 1; Method = 2;
  case 4, Opt.PerturbOrder = 2; Method = 2;
end
Opt.methodID = Method;

% Documented fields, endorfrq (for defaults see there!)
%DefaultOpt.Transitions = []; % endorfrq
%DefaultOpt.Threshold = 5e-4; % endorfrq
%DefaultOpt.Nuclei = []; % endorfrq
%DefaultOpt.Intensity = 'on'; % endorfrq
%DefaultOpt.Enhancement = 'off'; % endorfrq
%DefaultOpt.Sites = []; % endorfrq
% Documented fields, salt
if Method==2
  DefaultOpt.GridSize = [61 0];
else
  DefaultOpt.GridSize = [31 3];
end
DefaultOpt.GridSymmetry = '';
DefaultOpt.GridFrame = [];

% Undocumented fields
DefaultOpt.Smoothing = 2;
DefaultOpt.minEffKnots = 5;

% Undocumented fields
DefaultOpt.OriWeights = [];
DefaultOpt.OriThreshold = 1e-4;
DefaultOpt.IncludeOriWeights = 1;
DefaultOpt.OriPreSelect = [];
DefaultOpt.PaddingMultiplier = 3; % for padding before convolution

% Supplement the user-supplied structure with the defaults
Opt = adddefaults(Opt,DefaultOpt);


if Opt.GridSize(1)<2
  error('Opt.GridSize(1) must be 2 or larger.');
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
    error(sprintf('\n  Cannot return separate transitions for crystal spectra (Opt.separate=''transitions'').\n  Use other setting for Opt.separate.\n'));
  end
end


suppliedOriWeights = ~isempty(Opt.OriWeights);
if suppliedOriWeights
  Opt.OriWeights = Opt.OriWeights(:).';
end
if any(Opt.OriPreSelect) && suppliedOriWeights
  error('You cannot use OriPreSelect and supply OriWeights simultaneously!');
end

%==========================================================================


%==================================================================
% Loop over components and isotopologues
%==================================================================
thirdOutput = nargout>=3;
[xAxis,spec,info] = compisoloop(@salt_single,Sys,Exp,Opt,SweepAutoRange,thirdOutput,separateComponentSpectra);

% Interpolate onto the axis values given as a vector
if ~isempty(xValues)
  spec = interp1(xAxis,spec.',xValues(:),'spline').';
  xAxis = xValues;
end

% Output and plotting
switch nargout
  case 0
    salt_plot(xAxis,spec,Exp);
  case 1
    varargout = {spec};
  case 2
    varargout = {xAxis,spec};
  case 3
    varargout = {xAxis,spec,info};
end

% Report performance.
logmsg(1,'=end=salt=========%s=================\n',elapsedtime(toc(startTime)));

end


%==================================================================
% Single-isotopologue spectrum
%==================================================================
% Exp and Opt have been parsed by salt(); Exp.rfFreq is empty for automatic
% range determination.
function [xAxis,spec,info] = salt_single(Sys,Exp,Opt)

SweepAutoRange = isempty(Exp.rfFreq);
selectiveExcitation = ~isempty(Exp.ExciteWidth) && isfinite(Exp.ExciteWidth);
crystalSample = Opt.crystalSample;
suppliedOriWeights = ~isempty(Opt.OriWeights);
Method = Opt.methodID;

% Processing spin system structure
%==========================================================================

[Sys,err] = validatespinsys(Sys);
error(err);
if Sys.MO_present, error('salt does not support Sys.Ham* parameters.'); end
if any(Sys.L(:)), error('salt does not support Sys.L.'); end

if any(Sys.n>1)
  error('salt does not support sets of equivalent nuclei (Sys.n>1).');
end

ConvolutionBroadening = any(Sys.lwEndor>0);

logmsg(1,'  system with %d electron spin(s), %d nuclear spin(s), total %d states',...
  Sys.nElectrons,Sys.nNuclei,Sys.nStates);

if isfield(Sys,'ExciteWidth')
  error('You gave Sys.ExciteWidth, but it should be Exp.ExciteWidth. Please correct.');
end
%==========================================================================


if logmsg>=1
  if ~SweepAutoRange
    msg = sprintf('field %g mT, rf range [%g %g] MHz, %d points',...
      Exp.Field,Exp.rfFreq(1),Exp.rfFreq(2),Exp.nPoints);
  else
    msg = sprintf('field %g mT, automatic rf range, %d points',...
      Exp.Field,Exp.nPoints);
  end
  if ~isnan(Exp.mwFreq)
    msg = sprintf('mw %g GHz, %s',Exp.mwFreq,msg);
  else
    msg = sprintf('mw not given, %s',msg);
  end
  logmsg(1,'  %s',msg);
end

if ~isnan(Exp.Temperature)
  msg = sprintf('  temperature %g K',Exp.Temperature);
else
  msg = '  no temperature';
end
logmsg(1,msg);

% Detection harmonic (no field modulation in ENDOR)
[Exp,derivsLeft] = p_harmonic(Exp,false,ConvolutionBroadening);

%====================================================================
% Special case: no nuclei
%--------------------------------------------------------------
if Sys.nNuclei==0
  if SweepAutoRange
    error('Cannot automatically determine the rf range for a spin system without nuclei. Please give Exp.rfFreq = [min max] (MHz).');
  end
  Exp.deltaX = diff(Exp.rfFreq)/(Exp.nPoints-1);
  xAxis = Exp.rfFreq(1) + (0:Exp.nPoints-1)*Exp.deltaX;
  spec = zeros(1,Exp.nPoints);
  info.Transitions = [];
  return
end
%====================================================================

% For nucleus-selective spectra, label nuclei by how often they contribute
nucLabels = ones(1,Sys.nNuclei);
if isfield(Opt,'Nuclei') && ~isempty(Opt.Nuclei)
  nucLabels = sum(Opt.Nuclei(:)==1:Sys.nNuclei,1);
end
if Method==2 && strcmpi(Opt.separate,'transitions')
  % With perturbation theory, each subspectrum is selective for one nucleus
  nucLabels(nucLabels>0) = find(nucLabels>0);
end

% Set up orientational grid
[Exp,Opt,nOrientations] = p_gridsetup(Sys,Exp,Opt,[],nucLabels);

% The automatic grids of orisel and salt can differ, e.g. for nucleus-selective spectra
if suppliedOriWeights && ~crystalSample && numel(Opt.OriWeights)~=nOrientations
  error(['Opt.OriWeights has %d elements, but the orientational grid has %d orientations.\n' ...
    'If the weights are from orisel, use the same grid in both functions: Set the same\n' ...
    'Opt.GridSize, Opt.GridSymmetry = ''C1'', and Opt.GridFrame = [0 0 0] for orisel and salt.'],...
    numel(Opt.OriWeights),nOrientations);
end


%==========================================================================
% Orientation pre-selection
%==========================================================================
% Based on a reduced spin system, weights are computed for orientation.
% They indicate whether any EPR transition is excited for that orientation
% or not. Based on the weight for a particular orientation and on
% Opt.OriThreshold, endorfrq will decide whether to compute the ENDOR
% spectrum.

Opt.DoPreSelection = selectiveExcitation && ~crystalSample && any(Opt.OriPreSelect) && ...
  Opt.OriThreshold>0 && isempty(Opt.OriWeights);

if Opt.DoPreSelection
  logmsg(1,'  computing orientations which fall into excitation window');
  OriSys = anisosubsys(Sys);
  OriExp = Exp;
  OriExp.Orientations = [Exp.phi;Exp.theta];
  Opt.OriWeights = orisel(OriSys,OriExp);
  Opt.OriWeights = Opt.OriWeights/max(Opt.OriWeights);
  str = '  %g percent of all orientations above relative threshold %g';
  logmsg(1,sprintf(str,100*sum(Opt.OriWeights>Opt.OriThreshold)/nOrientations,Opt.OriThreshold));
  %plot(Exp.theta*180/pi,Opt.OriWeights)
end
%==========================================================================



%=======================================================================
%=======================================================================
%                   PEAK DATA COMPUTATION
%=======================================================================
%=======================================================================

logmsg(1,'-resonances--------------------------------------------');
MethodName = {'  method: matrix diagonalization','  method: perturbation theory'};
logmsg(1,MethodName{Method});
logmsg(2,'  -endorfrq start-----------------------------------');
Opt.separateSites = false; % keep crystal sites as separate columns
switch Method
  case 1, [Pdat,Idat,Transitions,Info] = endorfrq(Sys,Exp,Opt);
  case 2, [Pdat,Idat,Transitions,Info] = endorfrq_perturb(Sys,Exp,Opt);
end
logmsg(2,'  -endorfrq end-------------------------------------');
nTransitions = size(Pdat,1);

if nTransitions==0
  if SweepAutoRange
    error(['No ENDOR resonances found (%g mT).\n'...
        'Check magnetic field and transition selection.'],Exp.Field);
  else
    error(['No ENDOR resonances between %g and %g MHz (%g mT).\n'...
        'Check frequency range, magnetic field and transition selection.'],...
      Exp.rfFreq(1),Exp.rfFreq(2),Exp.Field);
  end
end
logmsg(1,'  %d transitions with resonances in range',nTransitions);
if logmsg>=2
  logmsg(2,'  positions min %g MHz, max %g MHz',min(Pdat(:)),max(Pdat(:)));
  if ~isempty(Idat)
    logmsg(2,'  amplitudes min %g, max %g',min(Idat(:)),max(Idat(:)));
  end
end

if suppliedOriWeights
  logmsg(1,'  user supplied OriWeights: including them in intensity');
  if Opt.IncludeOriWeights
    for iT = 1:nTransitions
      Idat(iT,:) = Idat(iT,:).*Opt.OriWeights;
    end
  end
end

if SweepAutoRange
  Range = [min(Pdat(:)) max(Pdat(:))]+[-1 1]*max(Sys.lwEndor)*2;
  Range = Range + diff(Range)*[-1 1]*0.2;
  Range(1) = max(Range(1),0); 
  Exp.rfFreq = Range;
end
Exp.deltaX = diff(Exp.rfFreq)/(Exp.nPoints-1); % includes last value
xAxis = Exp.rfFreq(1) + (0:Exp.nPoints-1)*Exp.deltaX;

%=======================================================================
%=======================================================================



% Guard against strong orientation selectivity.
%----------------------------------------------------------------------------
% If the width of the EPR spectrum is much greater than the excitation width,
% interpolation and projection is not advisable.

if Info.Selectivity>0
  logmsg(1,'  orientation selection: %g (<1 very weak, 1 weak, 10 strong, >10 very strong)',Info.Selectivity);
  GridTooCoarse = (Opt.GridSize(1)/Opt.minEffKnots<Info.Selectivity);
  if GridTooCoarse && ~crystalSample
    fprintf('  ** Warning: Strong orientation selection ********************************\n');
    fprintf('  Only %0.1f orientations within excitation window.\n',Opt.GridSize(1)/Info.Selectivity);
    fprintf('  Spectrum might be inaccurate!\n');
    fprintf('  To remedy, do one (or both) of the following:\n');
    fprintf('  - Increase Opt.GridSize (currently %d)\n',Opt.GridSize(1));
    fprintf('  - Increase Exp.ExciteWidth (currently %g MHz)\n',Exp.ExciteWidth);
    fprintf('  *************************************************************************\n');
  end
else
  logmsg(1,'  orientation selection: none');
end

%=======================================================================
%=======================================================================
%    SPECTRUM CONSTRUCTION
%=======================================================================
%=======================================================================

logmsg(1,'-absorption spectrum construction----------------------');

if any(isnan(Pdat(:)))
  % No interpolation if resonances are missing, since it loses intensity next
  % to missing resonances
  Opt.GridSize(2) = 1;
end
Opt.allowNegIntensities = false;

spec = p_buildspectrum(Pdat,Idat,[],[],xAxis,Exp,Opt);




%=======================================================================
%                         Final activities
%=======================================================================
logmsg(1,'-final-------------------------------------------------');

% Convolution with line shape, derivatives
%-----------------------------------------------------------------------
spec = p_lineshape(xAxis,spec,Sys.lwEndor,derivsLeft,0,Exp,'MHz',Opt.PaddingMultiplier,false);

info.Transitions = Transitions;

end


function salt_plot(xAxis,spec,Exp)
cla
plot(xAxis,spec);
axis tight
xlabel('frequency (MHz)');
ylabel('intensity (arb.u.)');
if isfield(Exp,'mwFreq') && ~isnan(Exp.mwFreq)
  title(sprintf('ENDOR at %0.8g GHz and %0.8g mT',Exp.mwFreq,Exp.Field));
else
  title(sprintf('ENDOR at %0.8g mT',Exp.Field));
end
end

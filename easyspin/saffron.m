% saffron    Simulate pulse EPR signals and spectra
%
%     saffron(Sys,Exp)
%     saffron(Sys,Exp,Opt)
%     S = saffron(...)
%     [x,S] = saffron(...)
%     [x,S,info] = saffron(...)
%
%  Inputs:
%     Sys   ... spin system (electron spins and nuclei)
%     Exp   ... experimental parameters (time unit µs)
%     Opt   ... simulation options
%
%  Exp fields:
%     Field          magnetic field (mT)
%     mwFreq         microwave carrier frequency (GHz), optional
%     rfFreq         RF carrier frequency (MHz), optional
%     Sequence       pulse sequence: cell array of pulses (structures) and
%                    delays (µs), with arrays for swept values (see below)
%     Pathways       coherence pathway selection: 'all' (default), 'echo'
%                    (echoes within the detection window), a string of
%                    electron coherence orders per pulse ('+0-', 'c' = + or
%                    -, '.' = any), or a numeric matrix (NaN = any)
%     PhaseCycle     phase cycle, one row per step: the phase of each pulse
%                    and the receiver phase (radians); the signal is the
%                    average over the steps
%     DetWindow      detection window (µs) relative to the end of the
%                    sequence: 0 (default, single point), [a b] (transient),
%                    or 'sequence' (whole sequence)
%     DetOperator    detection operators (sop strings or matrices), default
%                    S+ of all electrons
%     DetPhase       detection phase (radians), default -pi/2, or 0 if
%                    DetOperator is given. With -pi/2, two-pulse and
%                    stimulated echoes of pulses along x are real and positive
%     DetFreq, DetIntegrate, DetTimeStep
%     rfPhaseLocked  true if the RF carrier has the same phase in every shot;
%                    false (default): random RF phase, averaged over
%     mwPolarization, ResonatorFrequency, ResonatorQL, FrequencyResponse,
%     ResonatorMode
%     SampleFrame, MolFrame, CrystalSymmetry, SampleRotation (powder by
%     default; Exp.MolFrame = [0 0 0] for a single orientation)
%
%  Sweeps: to sweep a delay, a pulse field or Exp.rfFreq, give an array of
%     values instead of a number. All swept arrays must have the same size,
%     which is the size of the output. Use vectors for one dimension, and
%     arrays from ndgrid for several:
%        tau = 0.1:0.01:5;
%        Exp.Sequence = {p90 tau p180 tau};
%        [t1,t2] = ndgrid(0.1:0.02:2,0.1:0.02:2);
%        Exp.Sequence = {p90 0.1 p90 t1 p180 t2 p90 0.1};
%     Pulse fields with several numbers need a cell array with one cell per
%     point, e.g. Frequency = {[10 20] [20 30]} for two bands.
%
%  Pulse fields: Flip, tp (0 or absent: ideal pulse), Phase, Type,
%     Frequency (MHz, or [start end] for chirps), Amplitude (nutation
%     frequency, MHz), Channel ('mw' or 'rf'), and the parameters of
%     pulse(). On both channels, Frequency is the offset from the carrier
%     (Exp.mwFreq or Exp.rfFreq), or the absolute frequency if the carrier
%     is not given. For RF pulses, Flip and Amplitude refer to the first
%     magnetic nucleus in Sys.Nucs, without any electron spin: for an RF
%     field B2 in mT, use e.g. Amplitude = larmorfrq('1H',B2).
%     The carrier phase runs continuously from the start of the sequence.
%     For electron spins S > 1/2, microwave pulses need tp and Amplitude
%     (nutation frequency in MHz, pulse Hamiltonian Amplitude*Sx); Flip and
%     ideal pulses are not available.
%
%  Opt fields:
%     Method         'auto' (default), 'subspace', 'fullspace'
%     IdealPulses    true: approximate finite pulses as ideal, with an
%                    excitation window of width 1/tp for orientation
%                    selection (faster with Sys.lwAnisoG); false (default):
%                    simulate the finite pulses (subspace)
%     Relaxation     relaxation on/off, a single value or one per element
%                    of Exp.Sequence
%     GridSize, GridSymmetry, GridFrame, Sites
%     IntTimeStep, SimFreq (full-space)
%     OffsetTolerance  error target of the average over the inhomogeneous
%                    line (Sys.lwAnisoG), default 1e-6 (subspace)
%     Binning        'auto' (default), true, false, or one true/false per
%                    dimension: delay dimensions computed by binning the
%                    peaks (fast, approximate) or point by point (exact)
%                    (subspace)
%     rfEnhancement  true (default): RF pulses act on the nuclei with the
%                    hyperfine enhancement; false: nuclear Zeeman only
%     OriThreshold, Nuclei, Transitions, Expand (subspace)
%     separate       '' (default, total signal), 'components', or
%                    'pathways': the signals of the coherence pathways, for
%                    transients (subspace)
%     Window, ZeroFillFactor, Verbosity
%
%  Outputs:
%     x       axis of each swept dimension, and the transient time axis. The
%             axis of a swept dimension has the values of Exp.rfFreq or of
%             the first delay or pulse field in Exp.Sequence that changes
%             along this dimension only, or the point numbers if there is
%             none
%     S       simulated signal, dimensions [swept dimensions, transient
%             time, detection operator], singletons removed; with
%             Opt.separate = 'pathways', the pathways (rows of
%             info.Pathways) are an additional first dimension
%     info    structure with the experiment as simulated (Exp), the engine
%             (Method, MethodReason), the processed spectrum (f, fd, or
%             f1, f2, fd), the start and end times of the elements of
%             Exp.Sequence on the time axis of x (EventTimes, full-space),
%             the contributing coherence pathways (Pathways, in the
%             syntax of Exp.Pathways) and their echo times after the end
%             of the sequence (EchoTimes, µs, NaN without echo), the
%             number of resonance offsets in the average over the
%             inhomogeneous line (nOffsets, subspace), the binned
%             dimensions (binnedDims, subspace; the transient is the
%             last), the number of RF field directions in the average over
%             them in powders (nRFDirections, ENDOR), and the largest error
%             of the rotating-wave approximation of the RF pulses
%             (rfRWAError, ENDOR)

function varargout = saffron(Sys,Exp,Opt)

if nargin==0, help(mfilename); return; end

% Check expiry date
error(eschecker('internal'));

% Check Matlab version
warning(chkmlver);

% Get time for performance report at the end
startTime = tic;

% Input argument scanning, get display level and prompt
%===============================================================================

% Guard against wrong number of input or output arguments
if nargin<1, error('Please supply a spin system as first input argument.'); end
if nargin<2, error('Please supply experimental parameters as second input argument.'); end
if nargin>3, error('Too many input arguments, the maximum is three.'); end
if nargout>3, error('Too many output arguments.'); end

% Initialize options structure if not given
if nargin<3, Opt = struct; end
if isempty(Opt), Opt = struct; end

if ~isstruct(Sys) && ~iscell(Sys)
  error('The first input (Sys) must be a structure or a cell array of structures.');
end
if ~isstruct(Exp)
  error('The second input argument (Exp) must be a structure.');
end
if ~isstruct(Opt)
  error('The third input argument (Opt) must be a structure.');
end

% A global variable sets the level of log display. The global variable
% is used in logmsg(), which does the log display.
if ~isfield(Opt,'Verbosity'), Opt.Verbosity = 0; end
logmsg(Opt.Verbosity);

if logmsg>=1, logmsg(1,'=begin=saffron====%s=================',char(datetime)); end
logmsg(2,'  log level %d',logmsg);
logmsg(1,'-general-----------------------------------------------');

% Process Opt.separate
if ~isfield(Opt,'separate'), Opt.separate = ''; end
[separateOutput,err] = parseoption(Opt,'separate',{'','components','pathways','transitions','orientations','sites'});
error(err);
if any(separateOutput==[4 5 6])
  error('saffron supports only Opt.separate = ''components'' and ''pathways''.');
end
separateComponentSpectra = separateOutput==2;
separatePathways = separateOutput==3;

if ~isfield(Opt,'IsoCutoff'), Opt.IsoCutoff = 1e-4; end
if ~isfield(Opt,'IdealPulses'), Opt.IdealPulses = false; end


%===============================================================================
% Experiment structure
%===============================================================================

DefaultExp.Temperature = [];
DefaultExp.Ordering = [];
DefaultExp.SampleRotation = [];
DefaultExp.SampleFrame = [];
DefaultExp.CrystalSymmetry = '';
DefaultExp.MolFrame = [];
Exp = adddefaults(Exp,DefaultExp);

% Removed and obsolete fields
if isfield(Exp,'Orientations')
  error('Exp.Orientations is no longer supported, use Exp.SampleFrame instead.');
end
if isfield(Exp,'CrystalOrientation')
  error('Exp.CrystalOrientation is no longer supported, use Exp.SampleFrame instead.');
end
if isfield(Exp,'Sequence') && (ischar(Exp.Sequence) || isstring(Exp.Sequence))
  error(['Predefined experiments (Exp.Sequence = ''%s'') are no longer supported. ' ...
    'Give the pulse sequence as a cell array of pulses and delays. The documentation ' ...
    'page on common pulse experiments has definitions to copy for ESEEM, HYSCORE and ENDOR.'],...
    strjoin(cellstr(Exp.Sequence),', '));
end
if isfield(Exp,'Range') && ~isempty(Exp.Range)
  error(['Exp.Range is no longer supported. For ENDOR, give the values of the RF frequency ' ...
    'in Exp.rfFreq, e.g. Exp.rfFreq = 10:0.05:20 (in MHz).']);
end
obsoleteFields = {'Flip','Phase','tp','t','Inc','tau','T','t1','t2','dt','tprf','nPoints'};
for index = 1:numel(obsoleteFields)
  if isfield(Exp,obsoleteFields{index}) && ~isempty(Exp.(obsoleteFields{index}))
    error('Exp.%s is no longer supported, define pulses and delays in Exp.Sequence instead, with arrays of values for sweeps.',obsoleteFields{index});
  end
end
dimFields = regexp(fieldnames(Exp),'^Dim\d*$','match','once');
dimFields = dimFields(~cellfun(@isempty,dimFields));
if ~isempty(dimFields)
  error(['Exp.%s is no longer supported. To sweep a delay or a pulse field, give an array of values instead of a number, ' ...
    'e.g. tau = 0.1:0.01:2; Exp.Sequence = {p90 tau p180 tau}. For several dimensions, use arrays from ndgrid.'],dimFields{1});
end
if isfield(Exp,'ExciteWidth')
  error(['Exp.ExciteWidth is no longer supported. Use finite pulses for orientation selection ' ...
    '(Pulse.tp), and Opt.IdealPulses = true for ' ...
    'the ideal-pulse approximation with an excitation window of width 1/tp.']);
end
if isfield(Exp,'Filter')
  error('Exp.Filter is no longer supported. Select coherence pathways with Exp.Pathways, e.g. ''+0-''.');
end
if isfield(Exp,'DetSequence')
  error(['Exp.DetSequence is no longer supported. Use Exp.DetWindow = ''sequence'' to detect ' ...
    'during the whole sequence; info.EventTimes gives the start and end of each element of ' ...
    'Exp.Sequence, for selecting the detected events.']);
end
if isfield(Exp,'lightBeam') && ~isempty(Exp.lightBeam)
  error('Photoselection (via Exp.lightBeam) is not supported.')
end
if isfield(Opt,'SimulationMode')
  error('Opt.SimulationMode is no longer supported. Use Opt.Method = ''auto'', ''subspace'' or ''fullspace''.');
end
if isfield(Opt,'lwOffset')
  error('Opt.lwOffset is no longer supported. The offset distribution is the inhomogeneous EPR line, Sys.lwAnisoG.');
end
if isfield(Opt,'EndorMethod')
  error('Opt.EndorMethod is no longer supported. ENDOR is simulated with the RF pulse in the sequence.');
end
if isfield(Opt,'nOffsets')
  error(['Opt.nOffsets is no longer supported. The number of resonance offsets is chosen ' ...
    'automatically; use Opt.OffsetTolerance to set the accuracy.']);
end
for f = {'TimeDomain','PartialIFFT','logplot','ExcOperator','ProductRule'}
  if isfield(Opt,f{1})
    error('Opt.%s is no longer supported.',f{1});
  end
end
if isfield(Opt,'DetOperator')
  error('Opt.DetOperator is not supported. Give the detection operators in Exp.DetOperator.');
end
if isfield(Opt,'StateTrajectories') && any(Opt.StateTrajectories)
  error(['Opt.StateTrajectories is not supported. To follow the spin dynamics, detect ' ...
    'expectation values over the whole sequence, e.g. Exp.DetOperator = {''x1'',''y1'',''z1''} ' ...
    'with Exp.DetWindow = ''sequence''.']);
end
if isfield(Exp,'Ordering') && ~isempty(Exp.Ordering)
  error('Partially ordered samples are not implemented in saffron.')
end

% Field
if ~isfield(Exp,'Field')
  error('Exp.Field is missing. Give a magnetic field in mT.');
end
if ~isnumeric(Exp.Field) || ~isscalar(Exp.Field)
  error('Exp.Field must be a single number (in mT). It cannot be swept; run one simulation per value.');
end
if any(Exp.Field<0)
  error('Exp.Field cannot be negative.');
end

% Microwave carrier frequency, optional: empty is the same as not given
if isfield(Exp,'mwFreq') && isempty(Exp.mwFreq)
  Exp = rmfield(Exp,'mwFreq');
end
if isfield(Exp,'mwFreq') && (~isnumeric(Exp.mwFreq) || ~isscalar(Exp.mwFreq))
  error('Exp.mwFreq must be a single number (in GHz). It cannot be swept; run one simulation per value.');
end

% Exp.Sequence is a required field
if ~isfield(Exp,'Sequence')
  error('Exp.Sequence is missing. Give the pulse sequence as a cell array of pulses and delays.');
end

% Electron spins S > 1/2: with several EPR transitions, a flip angle has no
% unique meaning, so microwave pulses need their strength as Amplitude
if iscell(Sys), SysList = Sys; else, SysList = {Sys}; end
highSpin = false;
for c = 1:numel(SysList)
  highSpin = highSpin || (isfield(SysList{c},'S') && any(SysList{c}.S>1/2));
end
if highSpin && Opt.IdealPulses
  error('Opt.IdealPulses is not supported for electron spins S > 1/2. Use finite pulses.');
end

% Pulse program: pulses, delays and indirect dimensions. From here on,
% Exp.Sequence and Exp.rfFreq are not read anymore.
Program = sf_pulseprogram(Exp);
nPulses = numel(Program.Pulses);
logDimensions(Program);

if highSpin
  checkHighSpinPulses(Program);
end

% The excitation window of Opt.IdealPulses is centered at Exp.mwFreq, so
% finite microwave pulses cannot have a frequency offset, at any point
if Opt.IdealPulses
  for iP = find(~Program.isRF)
    tp = Program.Pulses{iP}.tp + sf_gridchange(Program,'pulse',iP,'tp');
    for edge = 1:2  % band edges [start end]
      offset = Program.Pulses{iP}.Frequency(edge) + sf_gridchange(Program,'pulse',iP,'Frequency',edge);
      if any(tp>0 & offset~=0,'all')
        error(['Pulse %d: Opt.IdealPulses = true does not support microwave pulses with a frequency ' ...
          'offset (Pulse.Frequency). Use finite pulses (Opt.IdealPulses = false).'],iP);
      end
    end
  end
end

% RF pulses act on nuclei
hasRF = any(Program.isRF);
if hasRF
  for c = 1:numel(SysList)
    if ~isfield(SysList{c},'Nucs') || isempty(SysList{c}.Nucs)
      error('The pulse sequence contains RF pulses, but the spin system has no nuclei (Sys.Nucs).');
    end
  end
  checkRFFrequencies(Program);
end
if isfield(Exp,'rfPhaseLocked')
  v = Exp.rfPhaseLocked;
  if ~(islogical(v) || isnumeric(v)) || ~isscalar(v) || ~(v==0 || v==1)
    error('Exp.rfPhaseLocked must be true or false.');
  end
end
% RF operator: nuclear Zeeman interaction, with (default) or without the
% hyperfine enhancement (Opt.rfEnhancement)
if ~isfield(Opt,'rfEnhancement') || isempty(Opt.rfEnhancement)
  Opt.rfEnhancement = true;
end
v = Opt.rfEnhancement;
if ~(islogical(v) || isnumeric(v)) || ~isscalar(v) || ~(v==0 || v==1)
  error('Opt.rfEnhancement must be true or false.');
end
Opt.rfEnhancement = logical(v);

% Phase cycle
parsePhaseCycle(Exp,nPulses);

% Detection window, default: single point at the end of the sequence
if ~isfield(Exp,'DetWindow') || isempty(Exp.DetWindow)
  Exp.DetWindow = 0;
end
if isstring(Exp.DetWindow), Exp.DetWindow = char(Exp.DetWindow); end
if ischar(Exp.DetWindow)
  if ~strcmp(Exp.DetWindow,'sequence')
    error('Exp.DetWindow must be a number, two numbers, or ''sequence''.');
  end
  if isfield(Exp,'DetIntegrate') && any(Exp.DetIntegrate)
    error(['Exp.DetIntegrate cannot be used with Exp.DetWindow = ''sequence''. ' ...
      'Give a detection window, Exp.DetWindow = [start end].']);
  end
elseif ~isnumeric(Exp.DetWindow) || ~isreal(Exp.DetWindow) || ~any(numel(Exp.DetWindow)==[1 2])
  error('Exp.DetWindow must be a number, two numbers, or ''sequence''.');
elseif any(isnan(Exp.DetWindow))
  error('Exp.DetWindow cannot contain NaN.');
elseif numel(Exp.DetWindow)==2 && Exp.DetWindow(1)>Exp.DetWindow(2)
  error('Exp.DetWindow = [start end] needs start <= end.');
elseif any(Exp.DetWindow<0)
  % The detection window must not overlap with a pulse
  if Program.isPulse(end)
    error('You provided Exp.DetWindow with a negative value, but the last element in Exp.Sequence is a pulse. Detection during a pulse is not possible. Please adapt your detection or append an appropriate free evolution event.')
  end
  % The last delay must be long enough at all points
  lastDelay = Program.delays(end) + sf_gridchange(Program,'delay',numel(Program.delays));
  shortestDelay = min(lastDelay,[],'all');
  if -min(Exp.DetWindow) > shortestDelay + 1e-12*max(1,max(lastDelay,[],'all'))
    error(['The detection window (Exp.DetWindow) starts %g µs before the end of the sequence and extends into a pulse, ' ...
      'since the last delay is only %g µs long (shortest value, if it is swept). Shorten the window or lengthen the delay.'],...
      -min(Exp.DetWindow),shortestDelay);
  end
end
% Detection operators as a cell array; detection phases: one per operator
% (a single value applies to all operators). An empty DetOperator means
% the default (S+).
if isfield(Exp,'DetOperator') && ~isempty(Exp.DetOperator) && ~iscell(Exp.DetOperator)
  Exp.DetOperator = {Exp.DetOperator};
end
if isfield(Exp,'DetOperator') && ~isempty(Exp.DetOperator)
  nDetOps = numel(Exp.DetOperator);
else
  nDetOps = 1;
end
% Detection phase. The default for the detection of S+, -pi/2, makes two-pulse
% and stimulated echoes of pulses along x real and positive. HYSCORE and
% four-pulse ESEEM echoes are then real and negative.
if isfield(Exp,'DetPhase') && ~isempty(Exp.DetPhase)
  if isscalar(Exp.DetPhase)
    Exp.DetPhase = repmat(Exp.DetPhase,1,nDetOps);
  elseif numel(Exp.DetPhase)~=nDetOps
    error('Exp.DetPhase must be a single value or have one value per detection operator in Exp.DetOperator (%d).',nDetOps);
  end
elseif isfield(Exp,'DetOperator') && ~isempty(Exp.DetOperator)
  Exp.DetPhase = zeros(1,nDetOps);
else
  Exp.DetPhase = -pi/2;
end

% Detection frame: one frequency for all detection operators
if isfield(Exp,'DetFreq') && ~isempty(Exp.DetFreq)
  if ~isnumeric(Exp.DetFreq) || ~isscalar(Exp.DetFreq) || ~isreal(Exp.DetFreq)
    error(['Exp.DetFreq must be a single frequency (in GHz). All signals and ' ...
      'density matrices are given in one detection frame; operators without ' ...
      'electron coherence, such as Sz, are not affected by it.']);
  end
  if Exp.DetFreq<0
    error('Exp.DetFreq cannot be negative.');
  end
end

% Temperature
if p_temperature(Exp)
  error('Exp.Temperature is not supported for pulse EPR simulations.');
end

% Detect sample type (disordered, partially ordered, crystal)
[Exp,Opt] = p_sampletype(Exp,Opt);
if Opt.partiallyOrderedSample
  error('Partially ordered samples are not implemented in saffron.')
end

%===============================================================================
% Options structure
%===============================================================================
if ~isfield(Opt,'GridSymmetry'), Opt.GridSymmetry = []; end
if ~isfield(Opt,'GridFrame'), Opt.GridFrame = []; end
if ~isfield(Opt,'Transitions'), Opt.Transitions = []; end
if ~isfield(Opt,'Sites'), Opt.Sites = []; end
if isfield(Opt,'nKnots')
  error('Options.nKnots is obsolete. Use Options.GridSize instead, e.g. Options.GridSize = 91.');
end
if isfield(Opt,'Relaxation') && ~isscalar(Opt.Relaxation) && numel(Opt.Relaxation)~=numel(Program.isPulse)
  error('Opt.Relaxation must be a single value or have one entry per element of Exp.Sequence (%d).',numel(Program.isPulse));
end
if ~isfield(Opt,'GridSize'), Opt.GridSize = 30+1; end
if numel(Opt.GridSize)>1
  error('Only one number allowed in Opt.GridSize. saffron does not support interpolation.');
end
if Opt.GridSize<7
  error('Opt.GridSize must be at least 7. You gave %d.',Opt.GridSize);
end
if ~isfield(Opt,'Window'), Opt.Window = 'ham+'; end
if ~isfield(Opt,'ZeroFillFactor'), Opt.ZeroFillFactor = 2; end
if ~isfield(Opt,'OffsetTolerance') || isempty(Opt.OffsetTolerance)
  Opt.OffsetTolerance = 1e-6;
end
if ~isnumeric(Opt.OffsetTolerance) || ~isscalar(Opt.OffsetTolerance) || ...
    ~isreal(Opt.OffsetTolerance) || ~(Opt.OffsetTolerance>0 && Opt.OffsetTolerance<1)
  error('Opt.OffsetTolerance must be a number between 0 and 1, e.g. 1e-6.');
end

% Choose the simulation engine
%===============================================================================
autoMethod = ~isfield(Opt,'Method') || isempty(Opt.Method) || strcmp(Opt.Method,'auto');
detOrders = detectedOrders(Sys,Exp,Opt.IsoCutoff);
[method,methodReason,seq,engineReasons] = sf_selectengine(Sys,Exp,Opt,Program,detOrders);
if autoMethod && ~isempty(engineReasons)
  logmsg(1,'Simulation engine: %s, since the subspace engine does not support',method);
  for iReason = 1:numel(engineReasons)
    logmsg(1,'  - %s',engineReasons{iReason});
  end
else
  logmsg(1,'Simulation engine: %s %s',method,methodReason);
end
subspaceEngine = strcmp(method,'subspace');

if separatePathways
  if ~subspaceEngine
    error('Opt.separate = ''pathways'' needs the subspace engine, but this simulation uses the full-space engine: %s.',methodReason);
  elseif isempty(seq.transientAxis)
    error('Opt.separate = ''pathways'' needs transient detection, Exp.DetWindow = [start end], without Exp.DetIntegrate.');
  end
end

% Set up the data for the simulation engine
%===============================================================================
% Sim holds everything that is computed here, once for all components and
% isotopologues, and used by the simulation engine (see saffron_single for
% the fields). Opt holds only the options.
Sim = struct;
Sim.method = method;
Sim.Program = Program;

% Reference gyromagnetic ratio (MHz/mT) for the strength of RF pulses, the
% same for all components and isotopologues (one RF field B2)
if iscell(Sys), Sys1 = Sys{1}; else, Sys1 = Sys; end
Sim.rfGammaRef = rfReferenceGamma(Sys1);

% Largest rotating-wave error of RF pulses (see sf_rfframe): above it, the
% full-space engine steps the RF pulse, and the subspace engine errors.
% Against lab-frame stepping (1H, 14N, Mims and time-domain ENDOR), the
% deviation relative to the largest signal is 0.4 to 2.6 times the error.
% Relative to the ENDOR effect, it can reach several % if nuclear coherences
% are present when the RF starts.
Sim.rwaThreshold = 0.01;

if subspaceEngine
  Sim.seq = seq;
  pathwaySeq = seq;
else
  % Propagation runs of the phase cycle, and events and indirect dimensions
  % with the wave forms of all settings of each pulse in the phase cycle
  [Sim.pulsePhases,Sim.cycleRuns] = phaseCycleRuns(Exp,nPulses);
  logmsg(1,'  phase cycle: %d propagation run(s)',numel(Sim.cycleRuns));
  % Upper bound on the transition frequencies, for the time step of RF
  % pulses in the lab frame with the hyperfine enhancement (see rfTimeStep
  % in sf_buildevents)
  if hasRF && Opt.rfEnhancement
    Sim.maxTransitionFreq = maxTransitionFrequency(Sys,Exp.Field,Opt.IsoCutoff);
  end
  [Sim.Events,Sim.Vary] = sf_buildevents(Exp,Opt,Sim);
  % Pathways of a single EPR transition (info.Pathways): one electron spin
  % with S = 1/2 in each component
  spinHalf = all(cellfun(@(S_) ~isfield(S_,'S') || isequal(S_.S,1/2),SysList));
  [Sim.pathwayOrders,pathwaySeq] = sf_pathwayorders(Exp,Program,Opt.IdealPulses,spinHalf,detOrders);
end

% Contributing coherence pathways and their echo times. If they are
% simulated separately, the engine returns one signal for each of them.
if isempty(pathwaySeq)
  pathwayOrders = [];
  echoTimes = [];
elseif separatePathways
  [pathwayOrders,echoTimes] = contributingPathways(pathwaySeq,Exp,Program,Opt.IdealPulses);
  Sim.seq.outputPathways = pathwayOrders;
else
  [pathwayOrders,echoTimes] = contributingPathways(pathwaySeq);
end
if isempty(pathwaySeq)
  pathways = [];
else
  symbols = '-0+';
  pathways = reshape(symbols(pathwayOrders+2),size(pathwayOrders));
end
if subspaceEngine
  logPathways(pathways,echoTimes);
end

%===============================================================================
% Loop over components and isotopologues
%===============================================================================
autoRange = false;
includeInverseDomain = true;
simulate = @(Sys,Exp,Opt) saffron_single(Sys,Exp,Opt,Sim);
[~,data,info] = compisoloop(simulate,Sys,Exp,Opt,autoRange,true,separateComponentSpectra,includeInverseDomain);

%===============================================================================
% Axes, output arrangement, processing
%===============================================================================
x = {Program.Dims.axis};
if ~isempty(info.transientAxis)
  x{end+1} = info.transientAxis;
end
if isscalar(x), x = x{1}; end
if isempty(x), x = []; end

info.Exp = Exp;
info.Method = method;
info.MethodReason = methodReason;

info.Pathways = pathways;
info.EchoTimes = echoTimes;
info = rmfield(info,'transientAxis');
if isfield(info,'decayRates')
  decayAdded = ~isempty(info.decayRates) && any(info.decayRates(:)>0);
else
  decayAdded = false;
end
if ~subspaceEngine
  decayAdded = isfield(info,'relaxation') && info.relaxation;
end
info = processSignal(x,data,Program,Opt,decayAdded,info);

switch nargout
  case 0
    saffron_plot(x,data,info,Exp,Program,separatePathways);
  case 1
    varargout = {data};
  case 2
    varargout = {x,data};
  case 3
    varargout = {x,data,info};
end

%===============================================================
% Report performance
%===============================================================
logmsg(1,'=end=saffron======%s=================\n',elapsedtime(toc(startTime)));

end


%===============================================================================
% saffron_single  Simulate a single isotopologue of a single component
%
%   [x_out,y_out,info] = saffron_single(Sys,Exp,Opt,Sim)
%
%   Validates the spin system, sets up the orientations, and runs the
%   simulation engine. Called by saffron via compisoloop.
%
%   Input:
%     Sys    spin system of a single isotopologue
%     Exp    experiment, parsed by saffron
%     Opt    options, parsed by saffron
%     Sim    data computed by saffron for the simulation engine, the same
%            for all components and isotopologues, with fields
%       method             engine, 'subspace' or 'fullspace'
%       Program            pulse program: pulses, delays and indirect
%                          dimensions, from sf_pulseprogram
%       rfGammaRef         gyromagnetic ratio (MHz/mT) for the strength of
%                          RF pulses, from rfReferenceGamma; empty if there
%                          is no magnetic nucleus
%       rwaThreshold       largest rotating-wave error of RF pulses
%      subspace engine only:
%       seq                parsed sequence, from sf_parsesequence; with
%                          Opt.separate = 'pathways', also with the field
%                          outputPathways: electron coherence orders of the
%                          pathways to return separately, one row per
%                          pathway, from contributingPathways
%      full-space engine only:
%       pulsePhases, cycleRuns   phases of each pulse in the phase cycle and
%                          propagation runs, from phaseCycleRuns
%       maxTransitionFreq  upper bound on the transition frequencies (MHz),
%                          from maxTransitionFrequency; only with RF pulses
%                          and Opt.rfEnhancement
%       Events, Vary       events and indirect dimensions, from
%                          sf_buildevents
%       pathwayOrders      electron coherence orders of the selected
%                          pathways, from sf_pathwayorders
%
%   Output:
%     x_out  always empty (saffron computes the axes)
%     y_out  signal, see sf_engine_subspace and sf_engine_fullspace
%     info   structure from the engine, with additional fields
%       SinglePointDetection  always true
%       relaxation            true if relaxation is on (full-space engine)
function [x_out,y_out,info] = saffron_single(Sys,Exp,Opt,Sim)

subspaceEngine = strcmp(Sim.method,'subspace');
x_out = [];

%===============================================================================
% Spin system structure
%===============================================================================
[Sys,err] = validatespinsys(Sys);
error(err);
if Sys.MO_present
  error('saffron does not support Sys.Ham* parameters.');
end
if any(Sys.L(:))
  error('saffron does not support Sys.L.');
end
if ~isempty(Sys.StrainData.Q)
  error('saffron does not support strains (Sys.StrainPars).');
end
if isfield(Sys,'T1T2')
  error('Sys.T1T2 is not supported. Provide relaxation times in Sys.T1 and Sys.T2.');
end
if isfield(Sys,'n') && any(Sys.n~=1)
  error('saffron does not support equivalent nuclei (Sys.n). Specify equivalent nuclei explicitly.');
end

% Relaxation: on if not given and the spin system has nonzero relaxation times
if ~isfield(Opt,'Relaxation')
  Opt.Relaxation = (isfield(Sys,'T1') && any(Sys.T1(:))) || (isfield(Sys,'T2') && any(Sys.T2(:)));
end

% Set up grid
if ~isfield(Exp,'OriWeights')
  % For spin-selective signals, label spins that contribute differently
  electronLabels = [];
  nucLabels = [];
  if subspaceEngine
    % Nuclei contribute differently if they are not in the nuclear subspaces
    % equally often, with any of the excitation windows of the experiment
    windows = num2cell(Sim.seq.ExciteWidths);
    if isempty(windows), windows = {[]}; end
    counts = zeros(numel(windows),Sys.nNuclei);
    for iWindow = 1:numel(windows)
      shfNuclei = sf_subspacenuclei(Sys,Opt,windows{iWindow});
      counts(iWindow,:) = sum(shfNuclei(:)==1:Sys.nNuclei,1);
    end
    [~,~,nucLabels] = unique(counts.','rows');
    nucLabels = nucLabels.';
  end
  if (isfield(Sys,'T1') && ~isscalar(Sys.T1)) || (isfield(Sys,'T2') && ~isscalar(Sys.T2))
    % Relaxation times of individual transitions can be different for equivalent spins,
    % which then contribute differently to the signal
    electronLabels = 1:Sys.nElectrons;
    nucLabels = 1:Sys.nNuclei;
  end
  % The engines include the opposite field directions -n of partial grids themselves
  % where they give a different signal (as field-reversed partners, or via the time-even
  % part of the initial state), which is cheaper than doubling the grid
  Opt.callerHandlesAntipodes = true;
  [Exp,Opt] = p_gridsetup(Sys,Exp,Opt,electronLabels,nucLabels);
end

% Process crystal orientations, crystal symmetry, and frame transforms
[Orientations,nOrientations,nSites,averageOverChi] = p_crystalorientations(Exp,Opt);
if numel(Exp.OriWeights)~=nOrientations
  Exp.OriWeights = repmat(Exp.OriWeights,1,nSites);
end
% Total orientation weight 1
Exp.OriWeights = Exp.OriWeights/sum(Exp.OriWeights);

if any(Sys.lwEndor>0)
  for C = Sim.Program.Coupled
    if strcmp(C.type,'rfCarrier') || (strcmp(C.field,'Frequency') && Sim.Program.isRF(C.index))
      error('Sys.lwEndor needs RF frequencies that change along one dimension only, or as a sum over the dimensions.');
    end
  end
end

if subspaceEngine
  [y_out,info] = sf_engine_subspace(Sys,Exp,Opt,Sim,Orientations);
else
  [y_out,info] = sf_engine_fullspace(Sys,Exp,Opt,Sim,Orientations,nOrientations,averageOverChi);
  info.relaxation = any(Opt.Relaxation);
end

% ENDOR line broadening along all dimensions that sweep an RF frequency
if any(Sys.lwEndor>0)
  for d = rfFrequencyDims(Sim.Program)
    y_out = endorBroadening(y_out,Sim.Program.Dims,d,Sys.lwEndor);
  end
end

info.SinglePointDetection = true;

end


%===============================================================================
% detectedOrders  Electron coherence orders that are detected
%
%   orders = detectedOrders(Sys,Exp,IsoCutoff)
%
%   The signal of an operator D is trace(D*sigma) = sum_ab D(a,b)*sigma(b,a).
%   An element D(a,b) therefore detects the coherence order mS(b)-mS(a) of the
%   density matrix sigma: S+ detects -1, S- detects +1, Sx and Sy detect both,
%   and Sz and nuclear spin operators detect 0.
%
%   Input:
%     Sys        spin system, or cell array of components (not validated)
%     Exp        experiment; uses DetOperator (cell array), DetWindow
%     IsoCutoff  isotopologue abundance cutoff (Opt.IsoCutoff)
%
%   Output:
%     orders     orders detected by any of the operators, a subset of
%                [-1 0 1] (row vector); all three if the final order of a
%                pathway does not tell whether it is detected
function orders = detectedOrders(Sys,Exp,IsoCutoff)
if ~isfield(Exp,'DetOperator') || isempty(Exp.DetOperator)
  orders = -1;  % S+
  return
end
allOrders = [-1 0 1];

% Detection during the whole sequence also covers the earlier orders
if ~isnumeric(Exp.DetWindow)
  orders = allOrders;
  return
end

if ~iscell(Sys), Sys = {Sys}; end
orders = [];
for c = 1:numel(Sys)
  isoList = isotopologues(Sys{c},IsoCutoff);
  for k = 1:numel(isoList)
    [Sys_,err] = validatespinsys(isoList(k));
    error(err);
    mS = 0;  % total electron mS of each basis state
    for e = 1:Sys_.nElectrons
      mS = mS + full(diag(sop(Sys_.Spins,[e,3])));
    end
    order = round(mS.'-mS);  % order detected by each matrix element
    for iOp = 1:numel(Exp.DetOperator)
      D = Exp.DetOperator{iOp};
      if ischar(D) || isstring(D), D = sop(Sys_.Spins,char(D)); end
      if ~isequal(size(D),size(order)), continue; end  % error in the engine
      orders = [orders; order(abs(D)>1e-10*max(abs(D(:))))]; %#ok<AGROW>
    end
  end
end
orders = unique(orders).';

% Orders beyond 1 (e.g. double-quantum coherence of two electron spins) are
% not included in the pathways of a single EPR transition (sf_parsesequence)
if isempty(orders) || any(abs(orders)>1)
  orders = allOrders;
end
end

%===============================================================================
% sf_pathwayorders  Electron coherence orders of the selected pathways
%
%   [orders,seq] = sf_pathwayorders(Exp,Program,idealPulses,spinHalf,detOrders)
%
%   Converts the pathway selection in Exp.Pathways to the numeric form used
%   by the full-space engine.
%
%   Input:
%     Exp     experiment; uses
%       Pathways  'all', 'echo', a string of electron coherence orders per
%                 pulse ('+', '-', '0', 'c' = + or -, '.' = any), or a
%                 numeric matrix
%     Program     pulse program, from sf_pulseprogram
%     idealPulses passed on to sf_parsesequence
%     spinHalf    true if the spin system has one electron spin with S = 1/2
%     detOrders   detected electron coherence orders, from detectedOrders
%
%   Output:
%     orders  electron coherence order after each pulse (+1, -1, 0, NaN =
%             any, Inf = +1 or -1), one row per pathway and one column per
%             pulse; empty if there is no selection
%     seq     parsed sequence with the pathways of the single EPR
%             transition (from sf_parsesequence), for info.Pathways; empty
%             if the spin system has other electron spins or the selection
%             has coherence orders beyond 1
function [orders,seq] = sf_pathwayorders(Exp,Program,idealPulses,spinHalf,detOrders)
orders = [];
seq = [];
pw = 'all';
if isfield(Exp,'Pathways') && ~isempty(Exp.Pathways), pw = Exp.Pathways; end
if isstring(pw), pw = char(pw); end

% sf_parsesequence checks the selection in the same way for both engines,
% and gives the pathways of a single EPR transition. It only knows coherence
% orders up to 1, higher ones need S>1/2 or several spins.
higherOrders = isnumeric(pw) && any(abs(pw(:))>1 & isfinite(pw(:)));
if higherOrders
  nPulses = numel(Program.Pulses);
  if size(pw,2)~=nPulses
    error('Exp.Pathways has %d entries per pathway, but the sequence has %d pulses.',size(pw,2),nPulses);
  end
elseif ~strcmp(pw,'all') || (spinHalf && any(Program.isPulse))
  seq = sf_parsesequence(Exp,Program,idealPulses,[],detOrders);
end

if strcmp(pw,'all')
  % no selection
elseif strcmp(pw,'echo')
  orders = unique(seq.echoOrders,'rows');
elseif ischar(pw)
  orders = nan(size(pw));
  orders(pw=='+') = +1;
  orders(pw=='-') = -1;
  orders(pw=='0') = 0;
  orders(pw=='c') = Inf;
else
  orders = pw;
end
if ~spinHalf, seq = []; end
end

%===============================================================================
% parsePhaseCycle  Check the phase cycle
%
%   parsePhaseCycle(Exp,nPulses)
%
%   Checks Exp.PhaseCycle.
%
%   Input:
%     Exp      experiment; uses PhaseCycle
%     nPulses  number of pulses in Exp.Sequence
function parsePhaseCycle(Exp,nPulses)

if isfield(Exp,'PhaseCycle') && ~isempty(Exp.PhaseCycle)
  PC = Exp.PhaseCycle;
  if iscell(PC)
    error(['Exp.PhaseCycle with one phase cycle per pulse (cell array) is no longer supported. ' ...
      'Give the phase cycle as a matrix with one row per step, containing the phases of all ' ...
      'pulses and the receiver phase (in radians).']);
  end
  if ~isnumeric(PC) || ~isreal(PC) || ~ismatrix(PC) || any(~isfinite(PC(:)))
    error('Exp.PhaseCycle must be a matrix of phases (in radians).');
  end
  if size(PC,2)~=nPulses+1
    error(['Exp.PhaseCycle must have one row per step and %d columns: the phases of the ' ...
      '%d pulses and the receiver phase (in radians). It has %d columns.'],...
      nPulses+1,nPulses,size(PC,2));
  end
end

end

%===============================================================================
% phaseCycleRuns  Propagation runs of the phase cycle (full-space engine)
%
%   [settings,runs] = phaseCycleRuns(Exp,nPulses)
%
%   The signal is a weighted sum over the steps of the phase cycle, each
%   with the weight exp(-1i*receiver phase)/nSteps. Steps with identical
%   pulse phases are combined. Phases are compared modulo 2*pi.
%
%   If the steps form a nested phase cycle, i.e. all combinations of the
%   phases of the individual pulses, with weights that are products of one
%   factor per phase of each pulse, the sum is computed in a single run:
%   since propagation is linear, sf_propagate adds up the weighted states
%   of the phases of each pulse right after the pulse. Otherwise, each step
%   with nonzero weight is propagated in a run of its own.
%
%   Input:
%     Exp      experiment; uses PhaseCycle
%     nPulses  number of pulses in Exp.Sequence
%
%   Output:
%     settings  cell array with one element per pulse: its phases in the
%               phase cycle (radians, added to Pulse.Phase), column
%     runs      structure array, one element per run, with fields
%       rows      cell array with one element per pulse: the settings used
%                 in the run (row indices into settings{p})
%       factors   cell array with one element per pulse: the weights of
%                 these settings (column)
%       weight    weight of the signal of the run
function [settings,runs] = phaseCycleRuns(Exp,nPulses)

% Steps: phases of the pulses, signal weights
if isfield(Exp,'PhaseCycle') && ~isempty(Exp.PhaseCycle)
  phases = Exp.PhaseCycle(:,1:nPulses);
  weights = exp(-1i*Exp.PhaseCycle(:,end))/size(Exp.PhaseCycle,1);
else
  phases = zeros(1,nPulses);
  weights = 1;
end

% No pulses: a single run
if nPulses==0
  settings = cell(1,0);
  runs = struct('rows',{cell(1,0)},'factors',{cell(1,0)},'weight',sum(weights));
  return
end

% Phases modulo 2*pi
tol = 1e-10;
phases = mod(phases,2*pi);
phases(abs(phases-2*pi)<tol) = 0;

% Phases of each pulse, and the phase of each pulse in each step; identical
% steps are combined, and weights that cancel up to rounding errors are set
% to zero
settings = cell(1,nPulses);
idx = zeros(numel(weights),nPulses);
for p = 1:nPulses
  [settings{p},~,idx(:,p)] = uniquetol(phases(:,p),tol,'DataScale',1);
end
weightTol = 1e-12*sum(abs(weights));
[idx,~,iStep] = unique(idx,'rows');
weights = accumarray(iStep,weights);
weights(abs(weights)<=weightTol) = 0;
nSettings = cellfun(@(s)size(s,1),settings);

% Nested phase cycle: the array of the weights of all combinations of the
% settings (one dimension per pulse) is an outer product of one factor
% vector per pulse
nested = size(idx,1)==prod(nSettings);
if nested
  W = accumarray([idx ones(size(idx,1),1)],weights,[nSettings 1]);
  [~,iRef] = max(abs(W(:)));
  ref = cell(1,nPulses);
  [ref{:}] = ind2sub([nSettings 1],iRef);
  factors = cell(1,nPulses);
  Wnested = W(iRef);
  for p = 1:nPulses
    sub = ref;
    sub{p} = ':';
    factors{p} = reshape(W(sub{:}),[],1)/W(iRef);
    Wnested = Wnested.*reshape(factors{p},[ones(1,p-1) nSettings(p) 1]);
  end
  nested = W(iRef)~=0 && norm(Wnested(:)-W(:))<=1e-10*norm(W(:));
end

if nested
  % settings with factor zero do not contribute (the setting at iRef has
  % factor 1, so each pulse keeps at least one)
  rows = cell(1,nPulses);
  for p = 1:nPulses
    rows{p} = find(factors{p}~=0);
    factors{p} = factors{p}(rows{p});
  end
  runs = struct('rows',{rows},'factors',{factors},'weight',W(iRef));
else
  keep = find(weights~=0);
  if isempty(keep), keep = 1; end  % no signal: one run with zero weight
  runs = struct('rows',cell(1,numel(keep)),'factors',[],'weight',[]);
  for r = 1:numel(keep)
    runs(r).rows = num2cell(idx(keep(r),:));
    runs(r).factors = num2cell(ones(1,nPulses));
    runs(r).weight = weights(keep(r));
  end
end

% Keep only the settings that are used in the runs
for p = 1:nPulses
  used = unique(cell2mat(arrayfun(@(r)r.rows{p}(:),runs(:),'UniformOutput',false)));
  newRow = zeros(nSettings(p),1);
  newRow(used) = 1:numel(used);
  settings{p} = settings{p}(used,:);
  for r = 1:numel(runs)
    runs(r).rows{p} = newRow(runs(r).rows{p});
  end
end

end

%===============================================================================
% logDimensions  Log what changes along each indirect dimension
%
%   logDimensions(Program)
%
%   Input:
%     Program  pulse program, see sf_pulseprogram; uses Dims, Coupled
%
%   Output:
%     none; prints one line per dimension at log level 1
function logDimensions(Program)
if logmsg<1, return; end
for d = 1:numel(Program.Dims)
  isCoupled = arrayfun(@(C) any(C.dims==d),Program.Coupled);
  names = unique([{Program.Dims(d).Changes.name} {Program.Coupled(isCoupled).name}],'stable');
  logmsg(1,'  dimension %d: %d points, %s',d,Program.Dims(d).nPoints,strjoin(names,', '));
end
end

%===============================================================================
% logPathways  Log the contributing coherence pathways and their echo times
%
%   logPathways(pathways,echoTimes)
%
%   Input:
%     pathways   coherence pathways, one row per pathway, e.g. ['+0-'; '-+-']
%     echoTimes  echo times (µs) after the end of the sequence at the first
%                point, NaN without echo
%
%   Output:
%     none; prints one line per pathway at log level 1. Long lists (many
%     pulses without pathway selection) are only printed in full at log
%     level 2.
function logPathways(pathways,echoTimes)
nPathways = size(pathways,1);
logmsg(1,'  coherence pathways: %d (echo times after end of sequence, at first point)',nPathways);
nListed = nPathways;
if logmsg<2, nListed = min(nPathways,20); end
for k = 1:nListed
  if isnan(echoTimes(k))
    logmsg(1,'    %s  no echo',pathways(k,:));
  else
    t = round(echoTimes(k),6) + 0;  % remove rounding errors, and the sign of -0
    logmsg(1,'    %s  echo at %g us',pathways(k,:),t);
  end
end
if nListed<nPathways
  logmsg(1,'    ... and %d more (Opt.Verbosity = 2 lists all)',nPathways-nListed);
end
end

%===============================================================================
% rfFrequencyDims  Find the indirect dimensions that sweep an RF frequency
%
%   d = rfFrequencyDims(Program)
%
%   Input:
%     Program  pulse program, see sf_pulseprogram
%
%   Output:
%     d    indices of the dimensions whose first changed quantity
%          (Changes(1)) is an RF frequency: the RF carrier frequency or the
%          frequency of an RF pulse; empty if there are none
function d = rfFrequencyDims(Program)
d = [];
for k = 1:numel(Program.Dims)
  C = Program.Dims(k).Changes(1);
  if strcmp(C.type,'rfCarrier') || ...
      (strcmp(C.field,'Frequency') && Program.isRF(C.index) && isempty(C.element))
    d(end+1) = k; %#ok<AGROW>
  end
end
end

%===============================================================================
% rfReferenceGamma  Gyromagnetic ratio for the strength of RF pulses
%
%   gamma = rfReferenceGamma(Sys)
%
%   The RF field (mT) of an RF pulse is B2 = nu1/gamma, where nu1 is its
%   nutation frequency (MHz), given by Pulse.Amplitude or by the flip angle
%   as Pulse.Flip/(2*pi*tp). The RF field is linearly polarized,
%   2*B2*cos(2*pi*nu*t). gamma is the gyromagnetic ratio of the first
%   nucleus in Sys.Nucs that has a magnetic isotope, for its most abundant
%   magnetic isotope (with Sys.Abund, if given), times its gnscale. The
%   chemical shielding is not included.
%
%   Input:
%     Sys    spin system (not validated); uses Nucs, Abund, gnscale
%
%   Output:
%     gamma  gyromagnetic ratio (MHz/mT), positive; empty if there is no
%            magnetic nucleus
function gamma = rfReferenceGamma(Sys)
gamma = [];
if ~isfield(Sys,'Nucs') || isempty(Sys.Nucs), return; end
nucList = strtrim(regexp(Sys.Nucs,',','split'));
for p = 1:numel(nucList)
  Sp = struct('Nucs',nucList{p});
  if isfield(Sys,'Abund') && ~isempty(Sys.Abund)
    if iscell(Sys.Abund)
      Sp.Abund = Sys.Abund{p};
    elseif isscalar(nucList)
      Sp.Abund = Sys.Abund;
    end
  end
  iso = isotopologues(Sp);
  iso = iso(~cellfun(@isempty,{iso.Nucs}));  % isotopes with nuclear spin
  if isempty(iso), continue; end
  [~,k] = max([iso.weight]);
  gamma = abs(nucgval(iso(k).Nucs))*nmagn/1e3/planck/1e6;
  if isfield(Sys,'gnscale') && numel(Sys.gnscale)>=p
    gamma = gamma*abs(Sys.gnscale(p));
  end
  return
end
end

%===============================================================================
% maxTransitionFrequency  Upper bound on the transition frequencies
%
%   nuMax = maxTransitionFrequency(Sys,Field,IsoCutoff)
%
%   No transition frequency exceeds the spread of the energies,
%   max(E)-min(E). For the field B along any direction n, the Hamiltonian
%   is H = H0 - B*n.mu, and the spread of a sum of Hermitian matrices is
%   at most the sum of their spreads (Weyl's inequality). The spread of
%   n.mu is the sum over the spins, since each term acts on one spin:
%   2*S*|g.'*n|*bmagn for an electron, at most 2*S*max(svd(g))*bmagn, and
%   2*I*|gn*gnscale|*nmagn for a nucleus (without the chemical shielding,
%   a few ppm). The bound holds for all orientations. For a single electron
%   with S = 1/2 it is close to the highest EPR frequency; for S > 1/2 or
%   several electrons it includes multiple-quantum transitions and is
%   larger.
%
%   Input:
%     Sys        spin system, or cell array of components (not validated)
%     Field      static field (mT)
%     IsoCutoff  isotopologue abundance cutoff (Opt.IsoCutoff)
%
%   Output:
%     nuMax      upper bound (MHz) over all components and isotopologues
function nuMax = maxTransitionFrequency(Sys,Field,IsoCutoff)
if ~iscell(Sys), Sys = {Sys}; end
B = max(abs(Field))*1e-3;  % T
nuMax = 0;
for c = 1:numel(Sys)
  isoList = isotopologues(Sys{c},IsoCutoff);
  for k = 1:numel(isoList)
    [Sys_,err] = validatespinsys(isoList(k));
    error(err);
    [H0,~,~,~] = ham(Sys_);  % zero-field part
    E = eig(full(H0+H0')/2);
    spread = max(E) - min(E);  % MHz
    for e = 1:Sys_.nElectrons
      if Sys_.fullg
        gmax = norm(Sys_.g(3*e-2:3*e,:));
      else
        gmax = max(abs(Sys_.g(e,:)));
      end
      spread = spread + 2*Sys_.S(e)*gmax*bmagn*B/planck/1e6;
    end
    spread = spread + sum(2*Sys_.I.*abs(Sys_.gn.*Sys_.gnscale))*nmagn*B/planck/1e6;
    nuMax = max(nuMax,spread);
  end
end
end

%===============================================================================
% endorBroadening  Convolve the signal along an RF frequency dimension
%
%   y = endorBroadening(y,Dims,d,fwhmGL)
%
%   The ENDOR signal is the echo, whose baseline (the echo without RF pulse)
%   does not depend on the RF frequency. convspec continues the signal with
%   zeros beyond the RF range, so the straight line through the end points
%   is subtracted before the convolution and added back after it. The
%   baseline is then unchanged if the end points are far from the ENDOR
%   lines.
%
%   Input:
%     y       signal, dimensions [indirect dimensions, transient time,
%             detection operator], singletons removed
%     Dims    indirect dimensions, see sf_pulseprogram
%     d       index of the RF frequency dimension, from rfFrequencyDims; its
%             first changed quantity gives the spacing of the RF frequencies
%     fwhmGL  [Gaussian Lorentzian] FWHM (MHz), from Sys.lwEndor
%
%   Output:
%     y       broadened signal, same size as the input
function y = endorBroadening(y,Dims,d,fwhmGL)
n = Dims(d).nPoints;
if n<2, return; end
steps = diff(Dims(d).Changes(1).values);
if any(abs(steps-steps(1))>1e-6*abs(steps(1)))
  error('Sys.lwEndor needs equally spaced RF frequencies, but those along dimension %d are not.',d);
end
df = abs(steps(1));
if df==0, return; end  % all points at the same RF frequency

% Position of dimension d in y: the indirect dimensions come first, and
% singleton dimensions are removed
sz = size(y);
nonSingleton = find(sz>1);
ax = nonSingleton(nnz([Dims(1:d).nPoints]>1));

% One RF trace per column
perm = [ax setdiff(1:ndims(y),ax)];
Y = reshape(permute(y,perm),n,[]);
s = (0:n-1).'/(n-1);
edgeLine = Y(1,:) + (Y(end,:)-Y(1,:)).*s;
Y = Y - edgeLine;
if fwhmGL(2)>0, Y = convspec(Y,[df 1],[fwhmGL(2) 0],0,0); end  % Lorentzian
if fwhmGL(1)>0, Y = convspec(Y,[df 1],[fwhmGL(1) 0],0,1); end  % Gaussian
y = ipermute(reshape(Y + edgeLine,sz(perm)),perm);
end

%===============================================================================
% processSignal  Compute the spectrum of a simulated signal
%
%   info = processSignal(x,data,Program,Opt,decayAdded,info)
%
%   Applies baseline correction, apodization and Fourier transform to
%   single-point signals along one or two dimensions that only change delays,
%   with the first one in even steps. For 1D RF frequency sweeps (ENDOR), the
%   signal is returned as the spectrum. For all other signals, also if a
%   delay is not a sum of changes along the two dimensions, info is returned
%   unchanged.
%
%   Input:
%     x           axis, or cell array of axes
%     data        simulated signal
%     Program     pulse program, see sf_pulseprogram; uses Dims, Coupled, isRF
%     Opt         options; uses Window, ZeroFillFactor
%     decayAdded  true if the signal contains relaxation decays, which
%                 are then removed by the baseline correction
%     info        structure to add the results to
%
%   Output:
%     info        input structure, with additional fields
%       f         frequency axis (MHz) of a 1D spectrum, RF axis for ENDOR
%       f1, f2    frequency axes (MHz) of a 2D spectrum
%       td        time-domain signal (not for ENDOR)
%       fd        spectrum
function info = processSignal(x,data,Program,Opt,decayAdded,info)
Dims = Program.Dims;
nDims = numel(Dims);
if isempty(x) || isscalar(data) || nDims==0, return; end
if ~iscell(x), x = {x}; end
if ~isempty(rfFrequencyDims(Program)) && nDims==1
  info.f = x{1};
  info.fd = data;
  return
end
if numel(x)~=nDims || nDims>2 || ~isempty(Program.Coupled), return; end
% all dimensions must be linear delay increments
dt = zeros(1,nDims);
for d = 1:nDims
  Changes = Dims(d).Changes;
  dt(d) = Changes(1).step;
  if ~all(strcmp({Changes.type},'delay')) || isnan(dt(d)), return; end
end
if size(data,1)>1 && nDims==1, return; end  % separate components
td = data;
if nDims==1
  if decayAdded && numel(td)>3
    [~,~,tdfit] = exponfit(x{1},td,1);
    tdx = td - tdfit;
  else
    tdx = td;
  end
  tdx = tdx - mean(tdx);
  win = apowin(Opt.Window,numel(tdx)).';
  tdx = tdx.*win;
  fd = fftshift(fft(tdx,Opt.ZeroFillFactor*numel(tdx)));
  info.f = fdaxis(dt(1),numel(fd));
else
  if decayAdded, order = 2; else, order = 0; end
  tdx = basecorr(td,1,order);
  tdx = basecorr(tdx,2,order);
  w1 = apowin(Opt.Window,size(td,1));
  w2 = apowin(Opt.Window,size(td,2));
  fd = fftshift(fftn(tdx.*(w1*w2.'),Opt.ZeroFillFactor*size(td)));
  info.f1 = fdaxis(dt(1),size(fd,1));
  info.f2 = fdaxis(dt(2),size(fd,2));
end
if max(abs(fd(:)))<1e-300, fd = fd*0; end
info.td = td;
info.fd = fd;
end

%===============================================================================
% contributingPathways  Coherence pathways that contribute to the signal
%
%   [orders,echoTimes] = contributingPathways(seq)
%   [orders,echoTimes] = contributingPathways(seq,Exp,Program,idealPulses)
%
%   Lists the pathways with nonzero prefactor, i.e. those that the phase
%   cycle and ideal pulses do not cancel. Pathways that differ only in the
%   alpha and beta populations (both order 0) are listed once.
%
%   Dimensions computed point by point (e.g. over a flip angle) can cancel
%   a pathway at some points only. With one input, the pathways of the
%   sequence seq are listed. With four inputs, the pathways that contribute
%   at any point are listed. This is for transients only (no RF pulses).
%
%   Input:
%     seq          parsed sequence, from sf_parsesequence
%     Exp          experiment, see sf_parsesequence
%     Program      pulse program, from sf_pulseprogram
%     idealPulses  true: treat finite pulses as ideal
%
%   Output:
%     orders       electron coherence orders, one row per pathway and one
%                  column per pulse, in the order of the echo times
%                  (pathways without echo last)
%     echoTimes    echo times (µs) after the end of the sequence at the
%                  first point, NaN without echo, nPathways x 1
function [orders,echoTimes] = contributingPathways(seq,Exp,Program,idealPulses)

pointDims = find(seq.kind==3);
if nargin==1 || isempty(pointDims)
  contributing = seq.pathwayprefactor~=0;
  orders = seq.co(contributing,:);
  echoTimes = seq.echoTimes(contributing);
else
  % as in the engine, 'echo' selects the same pathways at all points
  if ~isempty(seq.echoOrders), Exp.Pathways = seq.echoOrders; end
  nPoints = seq.nPoints(pointDims);
  orders = zeros(0,seq.N);
  for iPt = 1:prod(nPoints)
    idx = cell(1,numel(pointDims));
    [idx{:}] = ind2sub([nPoints 1],iPt);
    seqPt = sf_parsesequence(Exp,sf_programpoint(Program,pointDims,[idx{:}]),idealPulses);
    if iPt==1, tFirst = seqPt.t; end
    orders = unique([orders; seqPt.co(seqPt.pathwayprefactor~=0,:)],'rows','stable');
  end
  % The echo of a pathway forms when its net electron coherence time
  % (evolution times, each multiplied by the coherence order) is zero. The
  % evolution times in tFirst end at the start of the detection window.
  echoTimes = orders*tFirst(:) + Exp.DetWindow(1);
  echoTimes(~any(orders==+1,2)) = NaN;
end

[orders,iFirst] = unique(orders,'rows','stable');
[echoTimes,idx] = sort(echoTimes(iFirst));
orders = orders(idx,:);

end

%===============================================================================
% saffron_plot  Plot the simulated signal and spectrum
%
%   saffron_plot(x,data,info,Exp,Program,separatePathways)
%
%   Input:
%     x     axis, or cell array of axes: indirect dimensions, then the
%           transient time axis (if any)
%     data  simulated signal, as returned by saffron
%     info  structure with the processed spectrum (f or f1, f2, and fd),
%           see processSignal, and the pathways (Pathways)
%     Exp   experiment; uses DetOperator, Field, rfFreq, mwFreq
%     Program   pulse program, see sf_pulseprogram
%     separatePathways  true if the first dimension of data are the pathways
%
%   Output:
%     none; plots into the current figure. Single points are printed, and
%     outputs with more than two axes, or with two axes and separate
%     pathways, are not plotted.
function saffron_plot(x,data,info,Exp,Program,separatePathways)

logmsg(1,'Plotting...');

% Axes: indirect dimensions, then the transient time axis (if any)
if isempty(x), ax = {}; elseif iscell(x), ax = x; else, ax = {x}; end
nAx = numel(ax);
xl = axisLabels(Exp,Program,nAx);
if isfield(Exp,'DetOperator') && ~isempty(Exp.DetOperator)
  ops = Exp.DetOperator;
  yLabel = 'expectation value';
else
  ops = {};
  yLabel = 'echo amplitude';
end
nDet = max(numel(ops),1);

% Single points and outputs with more than two axes are not plotted
if nAx==0
  fprintf('signal = %s\n',mat2str(data,4));
  return
elseif nAx>2
  fprintf('No plot for outputs with more than two axes.\n');
  return
elseif separatePathways && isempty(data)
  fprintf('No coherence pathway contributes to the signal.\n');
  return
elseif separatePathways && nAx==2
  fprintf('Separate pathways are only plotted for transients without indirect dimensions.\n');
  return
end
clf

% Separate pathways: one line per pathway
if separatePathways
  plot(ax{1},real(data));
  legend(cellstr(info.Pathways)); legend boxoff
  axis tight
  xlabel(xl{1});
  ylabel([yLabel ' (real part)']);
  return
end

% Several detection operators: one subplot per operator
if nDet>1
  sz = cellfun(@numel,ax);
  D = reshape(data,[sz nDet]);
  for k = 1:nDet
    subplot(nDet,1,k);
    if ischar(ops{k}), opName = ['\langle' ops{k} '\rangle']; else, opName = sprintf('operator %d',k); end
    if nAx==1
      d = D(:,k).';
      if isreal(d) || max(abs(imag(d)))<1e-6*max(abs(d))
        plot(ax{1},real(d));
      else
        plot(ax{1},real(d),ax{1},imag(d));
        legend('real','imag'); legend boxoff
      end
      axis tight
      xlabel(xl{1}); ylabel(yLabel);
      title(opName);
    else
      surf(ax{1},ax{2},real(D(:,:,k)).');
      view([0 90]); shading flat; axis tight; box on
      set(gca,'Layer','top');
      xlabel(xl{1}); ylabel(xl{2});
      title([opName ' (real part)']);
    end
  end
  return
end

isENDOR = ~isempty(rfFrequencyDims(Program));
if isENDOR && isvector(data)
  plot(x,real(data));
  xlabel(xl{1});
  ylabel('echo amplitude');
  title(sprintf('ENDOR, %g mT',Exp.Field));
  axis tight
  return
end

if iscell(x) && numel(x)==2 && ismatrix(data) && min(size(data))>1
  % 2D
  hasFD = isfield(info,'fd') && isfield(info,'f1');
  if hasFD, subplot(1,3,1); end
  surf(x{1},x{2},real(data.'));
  view([0 90]); shading flat; axis tight; box on
  set(gca,'Layer','top');
  xlabel(xl{1}); ylabel(xl{2});
  title('Time domain (real part)');
  if hasFD
    subplot(1,3,[2 3]);
    contour(info.f1,info.f2,abs(info.fd).',20);
    axis equal tight; grid on; colorbar
    set(gca,'Layer','top');
    fm = max(max(abs(info.f1)),max(abs(info.f2)));
    line([0 0],[-1 1]*fm,'Color','k');
    line([-1 1]*fm,[-1 1]*fm,'Color','k','LineStyle',':');
    line([1 -1]*fm,[-1 1]*fm,'Color','k','LineStyle',':');
    ylim([0 1]*fm);
    xlabel('\nu_1 (MHz)'); ylabel('\nu_2 (MHz)');
    title('Spectrum');
  end
  return
end

if iscell(x), x = x{1}; end
if ~isvector(data)
  plot(x,real(data.'));
  xlabel(xl{1});
  ylabel(yLabel);
  return
end
hasFD = isfield(info,'fd') && isfield(info,'f');
if hasFD, subplot(2,1,1); end
if isreal(data) || max(abs(imag(data)))<1e-6*max(abs(data))
  plot(x,real(data));
else
  plot(x,real(data),x,imag(data));
  legend('real','imag'); legend boxoff
end
axis tight
xlabel(xl{1});
ylabel(yLabel);
title('Time domain');
if hasFD
  subplot(2,1,2);
  idx = find(info.f>=0);
  plot(info.f(idx),abs(info.fd(idx)),info.f(idx),real(info.fd(idx)));
  legend('abs','real'); legend boxoff
  axis tight
  xlabel('\nu (MHz)');
  ylabel('intensity (arb.u.)');
  title('Spectrum');
end
end

% axisLabels  Axis labels for plotting
%
%   xl = axisLabels(Exp,Program,nAx)
%
%   Input:
%     Exp      experiment; uses rfFreq, mwFreq
%     Program  pulse program, see sf_pulseprogram
%     nAx      number of axes
%
%   Output:
%     xl   cell array of label strings, at least two: indirect dimensions,
%          then the transient time
function xl = axisLabels(Exp,Program,nAx)
xl = repmat({'t (µs)'},1,max(nAx,2));
for d = 1:min(numel(Program.Dims),nAx)
  label = Program.Dims(d).label;
  C = Program.Dims(d).Changes(1);
  if strcmp(label,'point number')
    xl{d} = label;
  elseif strcmp(C.type,'rfCarrier')
    % carrier values: the RF frequency, unless an RF pulse has an offset
    if any(cellfun(@(P) any(P.Frequency~=0),Program.Pulses(Program.isRF)))
      xl{d} = 'RF carrier frequency (MHz)';
    else
      xl{d} = 'RF frequency (MHz)';
    end
  elseif strcmp(C.field,'Frequency') && isempty(C.element)
    % pulse frequency: offset from the carrier, or absolute without it
    if Program.isRF(C.index)
      channel = 'RF';
      hasCarrier = isfield(Exp,'rfFreq');
    else
      channel = 'mw';
      hasCarrier = isfield(Exp,'mwFreq');
    end
    if hasCarrier
      xl{d} = sprintf('%s frequency offset (MHz)',channel);
    else
      xl{d} = sprintf('%s frequency (MHz)',channel);
    end
  else
    xl{d} = label;
  end
end
end

%===============================================================================
% checkRFFrequencies  Check the carrier and the frequencies of the RF pulses
%
%   checkRFFrequencies(Program)
%
%   RF pulses follow the same rule as microwave pulses: their frequency is
%   the carrier Exp.rfFreq plus the offset Pulse.Frequency, or, without
%   Exp.rfFreq, the absolute Pulse.Frequency. The frequency of each RF
%   pulse must be positive at all points of the sweeps.
%
%   Input:
%     Program  pulse program, see sf_pulseprogram
%
%   Output:
%     none; throws an error for invalid RF frequencies
function checkRFFrequencies(Program)

for iP = find(Program.isRF)
  Frequency = Program.Pulses{iP}.Frequency;
  if Program.rfCarrier==0 && all(Frequency==0)
    error(['Without Exp.rfFreq, the frequencies of RF pulses are absolute: ' ...
      'give a positive Pulse.Frequency (in MHz) for every RF pulse, or give Exp.rfFreq.']);
  end
  % Lowest frequency of the band edges [start end] over all points
  lowest = Inf;
  for edge = 1:2
    nu = Program.rfCarrier + sf_gridchange(Program,'rfCarrier',[]) + ...
      Frequency(edge) + sf_gridchange(Program,'pulse',iP,'Frequency',edge);
    lowest = min(lowest,min(nu,[],'all'));
  end
  if ~(lowest>0)
    error('Pulse %d: the frequency of an RF pulse must be positive, but it reaches %g MHz.',iP,lowest);
  end
end

end

%===============================================================================
% checkHighSpinPulses  Check microwave pulses for electron spins S > 1/2
%
%   checkHighSpinPulses(Program)
%
%   The pulse Hamiltonian is H1 = nu1*Sx, with nu1 = Amplitude (MHz), and
%   transition a<->b nutates with nu1*|<a|S+|b>|. A flip angle (Flip, or
%   Qcrit, which sets the amplitude by a spin-1/2 criterion) has no unique
%   meaning with several transitions, so only Amplitude is accepted, and
%   only for finite pulses.
%
%   Input:
%     Program  pulse program, see sf_pulseprogram
%
%   Output:
%     none; throws an error if a microwave pulse does not comply
function checkHighSpinPulses(Program)

msgAmplitude = ['give its strength as Amplitude (nutation frequency nu1 in MHz, ' ...
  'pulse Hamiltonian nu1*Sx).'];

for k = find(~Program.isRF)
  Pulse = Program.Pulses{k};
  if isfield(Pulse,'IQ'), continue; end  % user-defined waveform, in MHz
  for f = {'Flip','Qcrit'}
    if isfield(Pulse,f{1}) && ~isempty(Pulse.(f{1}))
      error(['Pulse %d: %s is not accepted for electron spins S > 1/2, since a flip angle ' ...
        'has no unique meaning with several EPR transitions. Instead, %s'],k,f{1},msgAmplitude);
    end
  end
  if ~isfield(Pulse,'Amplitude') || isempty(Pulse.Amplitude)
    error('Pulse %d: for electron spins S > 1/2, %s',k,msgAmplitude);
  end
  if Pulse.tp==0
    error('Pulse %d: ideal pulses (no tp) are not supported for electron spins S > 1/2. Give a pulse length tp and an Amplitude.',k);
  end
end

end

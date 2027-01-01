% sf_buildevents  Build events and indirect dimensions for the full-space engine
%
%   [Events,Vary,Setup] = sf_buildevents(Exp,Opt)
%   [Events,Vary,Setup] = sf_buildevents(Exp,Opt,Sim)
%
%   Converts the pulse program (see sf_pulseprogram), using settings from
%   Exp and Opt, into the Events and Vary structures needed for the
%   simulation by sf_propagate (full-space engine of saffron).
%
%   Input:
%     Exp  experiment structure, with fields
%       DetWindow           detection window (one or two numbers, in µs,
%                           relative to the end of the sequence), or
%                           'sequence' for the whole sequence
%       mwFreq              microwave carrier frequency (GHz), optional
%       DetTimeStep         detection time step (µs), optional
%       DetFreq             detection frame frequency (GHz), optional;
%                           used for the default of DetTimeStep
%       DetIntegrate        true to integrate the transient, optional
%       mwPolarization      'linear' (default) or 'circular'
%       ResonatorFrequency, ResonatorQL, FrequencyResponse, ResonatorMode
%                           resonator, see resonator()
%       Sequence, rfFreq    without Sim.Program only, see sf_pulseprogram
%     Opt  options structure, with fields
%       rfEnhancement       true to include the hyperfine enhancement of RF
%                           pulses; needed for RF pulses
%       SimFreq             simulation frame frequency (GHz), optional
%       IntTimeStep         integration time step (µs), optional
%       Relaxation          true/false, or one value per element of
%                           Exp.Sequence, to turn on relaxation during
%                           the events
%     Sim  data computed by saffron (see saffron_single), optional, with
%          optional fields
%       Program             pulse program, default sf_pulseprogram(Exp)
%       pulsePhases         phases of each pulse in the phase cycle, cell
%                           array with one element per pulse, one phase
%                           (radians, added to Pulse.Phase) per row;
%                           default 0
%       rfGammaRef          gyromagnetic ratio (MHz/mT) for nominal RF flip
%                           angles, needed for RF pulses without B2
%       maxTransitionFreq   upper bound on the transition frequencies (MHz)
%                           of the spin systems; needed for RF pulses in the
%                           lab frame with rfEnhancement (see rfTimeStep)
%
%   Output:
%     Events  cell array of structures, one per event (the elements of
%             Exp.Sequence, plus events appended for the detection window),
%             with the fields
%       type                'pulse' or 'free evolution'
%       t                   pulses: time axis (µs); free evolution: length (µs)
%       Relaxation          true if relaxation is on during this event
%       Detection           true if the signal is detected during this event
%       DetIntegrate        true if the signal is integrated over this event
%                           (detection window with Exp.DetIntegrate)
%       Propagation         empty, filled in by sf_propagate
%       TimeStep            time step (µs) of the integration
%       DetTimeStep         detection time step (µs)
%       FrameShift          simulation frame frequency (GHz)
%      and, for pulses only,
%       IQ                  waveform in the simulation frame, one row per
%                           phase cycle step; ideal pulses: Flip*exp(1i*phase)
%       Ideal               true for ideal pulses
%       Channel             'mw' or 'rf'
%       PhaseCycle          phases (radians), one row per phase cycle step
%                           (from Sim.pulsePhases)
%       FrameOffset         carrier frequency (GHz) in the simulation frame;
%                           for RF pulses, see rfFrameParameters
%       FrameFreq, FrameBand  RF pulses only: in a shifted simulation frame,
%                           frequency (MHz) of the nuclear RF frame, and
%                           [lowest highest] RF frequency (MHz) of the pulse;
%                           empty in the lab frame
%       Polarization        'linear' or 'circular'
%       Ringing             duration (µs) of the resonator ringing, if any
%     Vary    structure with the indirect dimensions, [] if there are none,
%             with the fields
%       Points              number of points of each dimension
%       IncrementationTable cell array with one element per dimension: array
%                           of the changes in event lengths (µs), one row
%                           per event and one column per point; empty if
%                           no event lengths change
%       CoupledLengths      cell array with one element per event: changes
%                           of the event length (µs) in addition to those in
%                           IncrementationTable, for delays that are not a
%                           sum of changes along the dimensions; array over
%                           all points, or empty
%       Pulses              cell array with one element per pulse, empty if
%                           the pulse is not varied; otherwise, a structure
%                           with cell arrays over the points of IQs and ts
%                           (waveforms and time axes), array Ringing (if
%                           any), and, for RF pulses, FrameOffsets,
%                           FrameFreqs, FrameBands and TimeSteps
%     Setup   structure with the settings used, with fields
%       SinglePointDetection  true for single-point detection
%       FrameShift            simulation frame frequency (GHz)
%       IntTimeStep           integration time step (µs)


function [Events,Vary,Setup] = sf_buildevents(Exp,Opt,Sim)

if nargin<3, Sim = struct; end

logmsg(1,'-parsing pulse sequence-----------------------------');

Vary = [];

% Without Exp.mwFreq, the microwave carrier is at 0: pulse frequencies
% (Pulse.Frequency, in MHz) are absolute
noCarrier = ~isfield(Exp,'mwFreq');

% Pulses, delays and indirect dimensions
if ~isfield(Sim,'Program'), Sim.Program = sf_pulseprogram(Exp); end
Program = Sim.Program;
nPulses = numel(Program.Pulses);
Sim = adddefaults(Sim,struct('pulsePhases',{repmat({0},1,nPulses)},'rfGammaRef',[]));
isRF = Program.isRF;

% Ideal microwave pulses (no tp and no IQ)
isIdealPulse = @(Pulse) strcmp(Pulse.Channel,'mw') && ~isfield(Pulse,'IQ') && Pulse.tp==0;
isIdeal = cellfun(isIdealPulse,Program.Pulses);

for k = 1:nPulses
  Pulse = Program.Pulses{k};
  if isfield(Pulse,'IQ')
    if ~isfield(Opt,'IntTimeStep')
      error('If you use userprovided IQs for pulses, Opt.IntTimeStep must be given.')
    end
    continue
  end
  if isIdeal(k) && ~isfield(Pulse,'Flip')
    if Program.sweptLength(k)
      error(['The full-space engine cannot simulate a pulse length sweep that starts at zero (pulse %d). ' ...
        'Start with a short pulse instead.'],k);
    end
    error('Ideal pulses (no tp) need a flip angle (Flip).');
  end
  if ~any(isfield(Pulse,{'Flip','Qcrit','Amplitude','B2'}))
    error('Flip angle for pulse no. %d is missing.',k)
  end
  if strcmp(Pulse.Type,'rectangular') && Pulse.Frequency(1)~=Pulse.Frequency(2)
    error(['Pulse %d is a rectangular pulse with a single frequency (Pulse.Type is ''rectangular'' or ' ...
      'not given), but Pulse.Frequency gives a frequency range.'],k);
  end
  if ~isRF(k) && noCarrier && all(Pulse.Frequency==0)
    if isIdeal(k)
      error('Ideal pulses need the microwave carrier frequency Exp.mwFreq.');
    end
    % Pulse.Frequency = 0 would be a pulse at 0 MHz in the lab frame
    error(['Without Exp.mwFreq, the frequencies of microwave pulses are absolute: ' ...
      'give a nonzero Pulse.Frequency (in MHz) for every finite pulse, or give Exp.mwFreq.']);
  end
end

% Events: the elements of the sequence, and events appended below for the
% detection window. delays holds the lengths of the free evolution events.
% Event-specific relaxation (Opt.Relaxation) refers to the elements of the
% sequence as given by the user (its length is checked by saffron).
isPulse = Program.isPulse;
delays = Program.delays;
nUserEvents = numel(isPulse);

% Set up detection
%-------------------------------------------------------------------------------
logmsg(1,'  setting up detection');

% detectEvents: detection on (true) or off for each event
detectWholeSequence = ~isfield(Exp,'DetWindow') || ischar(Exp.DetWindow) || isstring(Exp.DetWindow);
if detectWholeSequence
  % Exp.DetWindow = 'sequence' (checked by saffron)
  logmsg(1,'  detection during the whole sequence');
  detectEvents = true(1,nUserEvents);
  % a sequence of a single zero-length delay is a single point
  Setup.SinglePointDetection = nUserEvents==1 && ~isPulse && delays==0;
else
  % Append a free evolution event for the detection window (saffron checks
  % that the window does not overlap with a pulse)
  if isPulse(end)
    % if the sequence ends with a pulse, add a free-evolution period
    if Exp.DetWindow(1)>0
      isPulse(end+1) = false;
      delays(end+1) = Exp.DetWindow(1);
    end
  else
    % if the sequence ends with a delay, adjust its length
    delays(end) = delays(end) + Exp.DetWindow(1);
  end
  Setup.SinglePointDetection = isscalar(Exp.DetWindow) || Exp.DetWindow(1) == Exp.DetWindow(2);
  isPulse(end+1) = false;
  if Setup.SinglePointDetection
    delays(end+1) = 0;
    logmsg(1,'  single-point detection');
  else
    delays(end+1) = diff(Exp.DetWindow);
    logmsg(1,'  transient detection');
  end
  
  % Only the appended detection event is detected
  detectEvents = false(1,numel(isPulse));
  detectEvents(end) = true;
end
nEvents = numel(isPulse);
pulseEvents = find(isPulse);
delayEvents = find(~isPulse);

% Detection events appended for Exp.DetWindow are free evolution, so they
% take the relaxation setting of the last delay in the user's sequence (or,
% without delays, relaxation is on if it is on anywhere)
userDelays = find(~Program.isPulse);
if isfield(Opt,'Relaxation') && ~isscalar(Opt.Relaxation)
  if isempty(userDelays)
    flag = any(Opt.Relaxation);
  else
    flag = Opt.Relaxation(userDelays(end));
  end
  Opt.Relaxation(nUserEvents+1:nEvents) = flag;
end

% Check if resonator is provided
includeResonator = false;
Resonator = struct;
if any([isfield(Exp,'ResonatorFrequency') isfield(Exp,'ResonatorQL') isfield(Exp,'FrequencyResponse')])
  logmsg(1,'  resonator present');
  if noCarrier
    error('A resonator (Exp.ResonatorFrequency, Exp.FrequencyResponse) needs the microwave carrier frequency Exp.mwFreq.');
  end
  if isfield(Exp,'ResonatorFrequency') && isfield(Exp,'ResonatorQL')
    logmsg(1,'  resonator frequency: %s',num2str(Exp.ResonatorFrequency));
    logmsg(1,'  resonator QL: %s',num2str(Exp.ResonatorQL));
    Resonator.Arg1 = Exp.ResonatorFrequency;
    Resonator.Arg2 = Exp.ResonatorQL;
    includeResonator = true;
  elseif isfield(Exp,'ResonatorFrequency')
    error('Exp.ResonatorFrequency provided, but Exp.ResonatorQL is missing')
  elseif isfield(Exp,'ResonatorQL')
    error('Exp.ResonatorQL provided, but Exp.ResonatorFrequency is missing')
  end
  
  if isfield(Exp,'FrequencyResponse')
    if includeResonator
      logmsg(1,'  also found FrequencyResponse of the resonator, ignoring ResonatorFrequency and QL');
    end
    logmsg(1,'  using Exp.FrequencyResponse to simulate resonator.');
    Resonator.Arg1 = Exp.FrequencyResponse(1,:);
    Resonator.Arg2 = Exp.FrequencyResponse(2,:);
    includeResonator = true;
  end
  
  if isfield(Exp,'ResonatorMode')
    if any(strcmp(Exp.ResonatorMode,{'simulate' 'compensate'}))
      logmsg(1,'  resonator mode: %s',Exp.ResonatorMode);
      Resonator.Arg3 = Exp.ResonatorMode;
    else
      error('Resonator.Mode must be ''simulate'' or ''compensate''.')
    end
  else
    Resonator.Arg3 = 'simulate';
    logmsg(1,'  found no Exp.ResonatorMode, incorporating resonator, but not compensating for it');
  end
end


% Determine simulation frame frequency
%-------------------------------------------------------------------------------
logmsg(1,'  determining simulation frame frequency');

if noCarrier, mwFreq = 0; else, mwFreq = Exp.mwFreq; end  % GHz
SimFreq = [];  % default
if isfield(Opt,'SimFreq')
  % User-provided value for simulation frequency shift; frames rotate in
  % the positive sense (as Exp.DetFreq)
  if ~isscalar(Opt.SimFreq) || ~isreal(Opt.SimFreq) || Opt.SimFreq<0
    error('Opt.SimFreq must be a single nonnegative frequency (in GHz).');
  end
  SimFreq = Opt.SimFreq;
end
[frameShift,NyquistTime,RefIntTimeStep] = sf_simframe(Program,mwFreq,SimFreq);
freqShift = mwFreq - frameShift;  % GHz

Setup.FrameShift = frameShift;

% Reporting
logmsg(1,'    simulation frame frequency: %d GHz',frameShift);
if frameShift==0
  logmsg(1,'    simulating in the lab frame');
end


% Determine integration time step
%-------------------------------------------------------------------------------
% Check if IntTimeStep exists and if it is sufficient or, if none provided,
% compute a new one
logmsg(1,'  determining minimal required time step');

% Integration of the signal over the detection window (Exp.DetIntegrate), done
% analytically by sf_propagate. saffron excludes it for detection during the
% whole sequence.
integrateSignal = isfield(Exp,'DetIntegrate') && Exp.DetIntegrate && ~Setup.SinglePointDetection;

% The detection time step matters only for transients. Ignore it for single
% points and integrated signals, so that it doesn't affect the integration
% time step.
if (Setup.SinglePointDetection || integrateSignal) && isfield(Exp,'DetTimeStep')
  Exp = rmfield(Exp,'DetTimeStep');
end

% Default detection time step
RefDetTimeStep = sf_dettimestep(Program,Exp);

% Validate time step
if isfield(Opt,'IntTimeStep') && ~isfield(Exp,'DetTimeStep')
  
  if Opt.IntTimeStep > NyquistTime
    errMsg = ['Your integration time step (Opt.IntTimeStep) does not fulfill the Nyquist criterion for the pulses you provided. For best results, change it to ' num2str(RefIntTimeStep, '%10.1e') ' µs or less.'];
    error(errMsg);
  elseif Opt.IntTimeStep > 2*RefIntTimeStep
    warnMsg = ['Although your integration time step (Opt.IntTimeStep) fulfills the Nyquist criterion for the pulses you provided, it might not be small enough for accurate results. You might want to change it to ' num2str(RefIntTimeStep, '%10.1e') ' µs or less.'];
    warning(warnMsg);
  end
  
  % largest multiple of the integration time step that does not exceed
  % the default detection time step
  logmsg(1,'  automatically assuming a suitable detection time step');
  Exp.DetTimeStep = max(1,floor(RefDetTimeStep/Opt.IntTimeStep+1e-9))*Opt.IntTimeStep;

elseif ~isfield(Opt,'IntTimeStep')
  
  if ~isfield(Exp,'DetTimeStep'), Exp.DetTimeStep = RefDetTimeStep; end
  logmsg(1,'  computing an integration time step that fits the detection time step');
  factor = max(1,ceil(Exp.DetTimeStep/RefIntTimeStep-1e-9));
  Opt.IntTimeStep = Exp.DetTimeStep/factor; 
  
else
  
  ratio = Exp.DetTimeStep/Opt.IntTimeStep;
  if round(ratio)<1 || abs(ratio-round(ratio)) > 1e-9*ratio
    errMsg = 'The provided integration time step (Opt.IntTimeStep) and detection time step (Exp.DetTimeStep) do not match. Exp.DetTimeStep has to be a multiple of Opt.IntTimeStep.';
    error(errMsg);
  end
  
  if Opt.IntTimeStep > NyquistTime
    errMsg = ['Your integration time step (Opt.IntTimeStep) does not fulfill the Nyquist criterion for the pulses you provided. For best results adapt it to ' num2str(RefIntTimeStep, '%10.1e') ' µs or less.'];
    error(errMsg);
  elseif Opt.IntTimeStep > 1.5*RefIntTimeStep
    warnMsg = ['Although your integration time step (Opt.IntTimeStep) fulfills the Nyquist criterion for the pulses you provided, it might not be small enough for accurate results. You might want to adapt it to ' num2str(RefIntTimeStep, '%10.1e') ' µs or less.'];
    warning(warnMsg);
  end
 
end

Setup.IntTimeStep = Opt.IntTimeStep;

logmsg(1,'  the integration time step is %0.2e microseconds',Opt.IntTimeStep);
logmsg(1,'  the detection time step is %0.2e microseconds',Exp.DetTimeStep);

if ~detectWholeSequence
  logmsg(1,'  found %d pulse(s), %d free evolution period(s) and a detection window',nPulses,numel(delays)-1);
else
  logmsg(1,'  found %d pulse(s) and %d free evolution period(s)',nPulses,numel(delays));
end

polarization = 'linear';
if isfield(Exp,'mwPolarization') && ~isempty(Exp.mwPolarization)
  if ~any(strcmp(Exp.mwPolarization,{'linear','circular'}))
    error('Exp.mwPolarization has to be ''linear'' or ''circular''.');
  end
  polarization = char(Exp.mwPolarization);
end
% -------------------------------------------------------------------------

% -------------------------------------------------------------------------
% Create the Events structure
% -------------------------------------------------------------------------
if nPulses > 0
  logmsg(1,'  computing waveforms and setting up the event structures');
else
  logmsg(1,'  setting up the event structures');
end

% Settings for the wave forms of the pulses (see pulseWaveforms)
Settings.IntTimeStep = Opt.IntTimeStep;
Settings.DetTimeStep = Exp.DetTimeStep;
Settings.mwFreq = mwFreq;
Settings.freqShift = freqShift;
Settings.frameShift = frameShift;
Settings.Resonator = {};
if includeResonator
  Settings.Resonator = {Resonator.Arg1,Resonator.Arg2,Resonator.Arg3};
end
Settings.Mixer = Opt;
Settings.rfGammaRef = Sim.rfGammaRef;
% In the lab frame with the hyperfine enhancement, the RF operator
% includes the electron magnetic moment, so the sampling of the RF field
% must not drive the electron transitions (see rfTimeStep)
Settings.maxTransitionFreq = 0;  % MHz
if any(isRF) && frameShift==0 && Opt.rfEnhancement
  Settings.maxTransitionFreq = Sim.maxTransitionFreq;
end

Events = cell(1,nEvents);
EventLengths0 = zeros(1,nEvents);  % at the first point (µs)
for iEvent = 1:nEvents
  if isPulse(iEvent)
    k = find(pulseEvents==iEvent);
    Wave = pulseWaveforms(Program.Pulses{k},isIdeal(k),Program.rfCarrier,...
      Sim.pulsePhases{k},detectEvents(iEvent),Settings);
    Events{iEvent}.type = 'pulse';
    Events{iEvent}.t = Wave.t;
    Events{iEvent}.IQ = Wave.IQ;
    if ~isempty(Wave.ringing)
      Events{iEvent}.Ringing = Wave.ringing;
    end
    Events{iEvent}.Ideal = isIdeal(k);
    Events{iEvent}.Channel = Program.Pulses{k}.Channel;
    Events{iEvent}.PhaseCycle = Sim.pulsePhases{k};

    % Frequency (GHz) of the microwave carrier in the simulation frame. The
    % pulse shape was shifted into the simulation frame on the time axis of
    % the pulse, and sf_propagate adds the carrier phase at the start time of the
    % pulse, so that the carrier is continuous over the sequence. This
    % includes user-supplied lab-frame waveforms, which are taken to be
    % upconverted with the carrier at Exp.mwFreq.
    % RF pulses have their own carrier (Exp.rfFreq, or 0 without it, in
    % GHz), on the same sequence clock. In a shifted simulation frame, they
    % are propagated in a nuclear frame rotating at FrameFreq (see
    % rfFrameParameters).
    Events{iEvent}.FrameOffset = Wave.FrameOffset;

    % Time step of the waveform, with which the pulse is integrated and
    % detected
    Events{iEvent}.TimeStep = Wave.TimeStep;

    if isRF(k)
      Events{iEvent}.FrameFreq = Wave.FrameFreq;
      Events{iEvent}.FrameBand = Wave.FrameBand;
      Events{iEvent}.Polarization = 'linear';
      % Lookup table of the propagators (see pulsePropagators in sf_propagate)
      % with a finer amplitude resolution than for microwave pulses: RF
      % pulses stepped with the lab-frame field have thousands of steps, and
      % the rounding of the field to 1024 levels gave errors of up to 2e-4
      % relative to the echo, which depended on the RF phase.
      Events{iEvent}.vertRes = 8192;
    else
      % Polarization of the microwave field, used by sf_propagationsetup to
      % build the pulse Hamiltonian
      Events{iEvent}.Polarization = polarization;
    end
  else
    Events{iEvent}.type = 'free evolution';
    Events{iEvent}.t = delays(delayEvents==iEvent);
    Events{iEvent}.TimeStep = Opt.IntTimeStep;
  end
  EventLengths0(iEvent) = Events{iEvent}.t(end);
  
  % -----------------------------------------------------------------------
  % General fields
  % -----------------------------------------------------------------------
  % The following fields need to be defined for pulses and free evolution events
  
  % Check if Relaxation is requested for Events, otherwise turn it off
  if ~isfield(Opt,'Relaxation')
    Events{iEvent}.Relaxation = false;
  else
    if isscalar(Opt.Relaxation)
      Events{iEvent}.Relaxation = Opt.Relaxation;
    else
      Events{iEvent}.Relaxation = Opt.Relaxation(iEvent);
    end
  end
  
  % Detection during this event (set up from Exp.DetWindow above)
  Events{iEvent}.Detection = detectEvents(iEvent);
  Events{iEvent}.DetIntegrate = detectEvents(iEvent) && integrateSignal;

  % Store an empty propagation structure, filled in by sf_propagate
  Events{iEvent}.Propagation = [];
  
  % Time step of the detected free evolution
  Events{iEvent}.DetTimeStep = Exp.DetTimeStep;
  
  % Keep track of the frameshift
  Events{iEvent}.FrameShift = frameShift;
  
end

% -------------------------------------------------------------------------
% Checks for overlap of pulses that are subject to ringing
% -------------------------------------------------------------------------
if includeResonator
  logmsg(1,'  checking for pulse overlap due to ringing from resonator:');
  
  for iEvent = pulseEvents
    followingEvent = iEvent + 1;
    if followingEvent <= nEvents && strcmp(Events{followingEvent}.type,'pulse')
      error('When using a resonator, pulses need to be separated by inter pulse delays to accommodate for ringing from the resonator.')
    elseif followingEvent <= nEvents
      ShortenedDelay = Events{followingEvent}.t - Events{iEvent}.Ringing;
      if ShortenedDelay < 0
        Msg = ['Event ' num2str(followingEvent) ' (a delay) is too short to accommodate ringing of the preceding pulse.'];
        error(Msg);
      end
    end
  end
  logmsg(1,'  all good!');
end

% -------------------------------------------------------------------------
% Creates the Vary structure
% -------------------------------------------------------------------------

nDimensions = numel(Program.Dims);
if nDimensions>0
  logmsg(1,'-setting up indirect dimensions------------------------');
  Vary.Points = [Program.Dims.nPoints];
  logmsg(1,'  found %d indirect dimension(s)',nDimensions);
  logmsg(1,'  with a total %d data points',prod(Vary.Points));

  % Changes of the event lengths along each dimension, and the dimensions
  % that change each pulse
  Vary.IncrementationTable = cell(1,nDimensions);
  changesPulse = false(nPulses,nDimensions);
  for d = 1:nDimensions
    IncrementationTable = zeros(nEvents,Vary.Points(d));
    for C = Program.Dims(d).Changes
      switch C.type
        case 'delay'
          iEvent = delayEvents(C.index);
          IncrementationTable(iEvent,:) = IncrementationTable(iEvent,:) + C.values.';
        case 'pulse'
          changesPulse(C.index,d) = true;
        case 'rfCarrier'
          changesPulse(isRF,d) = true;
      end
    end
    if any(IncrementationTable(:))
      Vary.IncrementationTable{d} = IncrementationTable;
    end
  end
  Vary.CoupledLengths = cell(1,nEvents);
  for C = Program.Coupled
    switch C.type
      case 'delay'
        Vary.CoupledLengths{delayEvents(C.index)} = C.values;
      case 'pulse'
        changesPulse(C.index,C.dims) = true;
      case 'rfCarrier'
        changesPulse(isRF,C.dims) = true;
    end
  end
  
  % Each pulse that changes has its waveforms stored in Vary.Pulses{iPulse},
  % in cell arrays with the dimensionality of the points in the dimensions
  % that change it. If for example the pulse is changed along the first
  % dimension, their size is [nDim1 1 1 ...], along the second dimension [1
  % nDim2 1 1 ...], and along all dimensions [nDim1 nDim2 nDim3 ...]
  Vary.Pulses = cell(1,nPulses);
  
  if includeResonator
    Ringing0 = cellfun(@(E) E.Ringing,Events(pulseEvents));  % at the first point
  end
  
  % Loop over all data points, compute the wave forms of the pulses that
  % change, and check for pulse overlap
  logmsg(1,'  creating the Vary structure that contains all required wave forms and delay changes');
  for iDataPoint = 1 : prod(Vary.Points)
    sub = cell(1,nDimensions);
    [sub{:}] = ind2sub([Vary.Points 1],iDataPoint);
    point = [sub{:}];
    EventLengths = EventLengths0;
    if includeResonator, Ringing = Ringing0; end
    
    % Pulses
    for iPulse = find(any(changesPulse,2)).'
      iEvent = pulseEvents(iPulse);

      % Position of the wave forms in the arrays: index 1 along the
      % dimensions that do not change the pulse
      idx = point;
      idx(~changesPulse(iPulse,:)) = 1;
      isNew = isequal(idx,point);  % otherwise computed at an earlier point
      idx = num2cell(idx);

      Varied = Vary.Pulses{iPulse};
      if isNew
        PointProgram = sf_programpoint(Program,1:nDimensions,point);
        Pulse = PointProgram.Pulses{iPulse};
        if isIdealPulse(Pulse)~=isIdeal(iPulse)
          error(['The length tp of pulse %d is zero at some points and nonzero at others. The full-space engine ' ...
            'cannot change between ideal and finite pulses along an indirect dimension.'],iPulse);
        end
        Wave = pulseWaveforms(Pulse,isIdeal(iPulse),PointProgram.rfCarrier,...
          Sim.pulsePhases{iPulse},detectEvents(iEvent),Settings);
        Varied.IQs{idx{:}} = Wave.IQ;
        Varied.ts{idx{:}} = Wave.t;
        if includeResonator
          Varied.Ringing(idx{:}) = Wave.ringing;
        end
        if isRF(iPulse)
          Varied.FrameOffsets{idx{:}} = Wave.FrameOffset;
          Varied.FrameFreqs{idx{:}} = Wave.FrameFreq;
          Varied.FrameBands{idx{:}} = Wave.FrameBand;
          Varied.TimeSteps{idx{:}} = Wave.TimeStep;
        end
        Vary.Pulses{iPulse} = Varied;
      end

      EventLengths(iEvent) = Varied.ts{idx{:}}(end);
      if includeResonator
        Ringing(iPulse) = Varied.Ringing(idx{:});
        EventLengths(iEvent) = EventLengths(iEvent) - Ringing(iPulse);
      end
    end
    
    % Delays
    for d = 1:nDimensions
      if ~isempty(Vary.IncrementationTable{d})
        EventLengths = EventLengths + Vary.IncrementationTable{d}(:,point(d)).';
      end
    end
    for iEvent = find(~cellfun(@isempty,Vary.CoupledLengths))
      EventLengths(iEvent) = EventLengths(iEvent) + Vary.CoupledLengths{iEvent}(sub{:});
    end
    
    % Reorder Sequence and check for pulse overlap
    [newSequence, newEventLengths] = sf_reorder_events(EventLengths,isPulse);
    
    % Check if ringing from the resonator causes pulses to overlap, after
    % they have been reorderd
    if includeResonator
      for iPulse = 1:nPulses
        % get position of the current pulse in the reordered sequence
        thisEvent = find(newSequence == pulseEvents(iPulse));
        % Get original Event number of the following event and if...
        if thisEvent == length(newSequence)
          break
        end
        followingEvent = newSequence(thisEvent+1);
        if strcmp(Events{followingEvent}.type,'pulse')
          %...the following event is a pulse, create an error
          error('When using a resonator, pulses need to be separated by inter pulse delays to accommodate for ringing from the resonator.')
        else
          %...else the following delay is shortened by the duration of the
          % ringing
          ShortenedDelay = newEventLengths(thisEvent+1) - Ringing(iPulse);
          if ShortenedDelay < 0
            % if the delay is to short and now becomes negative, an error
            % is returned
            Msg = ['The delay ' num2str(followingEvent) ' is too short to accommodate for ringing of the preceeding pulse.'];
            error(Msg);
          end
        end
      end
    end
    
    % Assert that if events are being moved in the sequence, the values for
    % Detection and Relaxation are the same for events that are being interchanged
    for iEvent = 1:nEvents
      if Events{newSequence(iEvent)}.Detection ~= Events{(iEvent)}.Detection
        messagePart1 = ['Due to a moving pulse, the events ' num2str(iEvent) ' and ' num2str(newSequence(iEvent))];
        messagePart2 = ' are being interchanged, but they do not have the same setting with respect to detection.';
        message = [messagePart1 messagePart2];
        error(message);
      end
      if Events{newSequence(iEvent)}.Relaxation ~= Events{(iEvent)}.Relaxation
        messagePart1 = ['Due to a moving pulse, the events ' num2str(iEvent) ' and ' num2str(newSequence(iEvent))];
        messagePart2 = ' are being interchanged, but they do not have the same setting with respect to relaxation.';
        message = [messagePart1 messagePart2];
        error(message);
      end
    end
    
  end
end

logmsg(1,'  pulse sequence parsed successfully!');

end

%-------------------------------------------------------------------------------
% pulseWaveforms  Wave forms of a pulse for all steps of its phase cycle
%
%   Wave = pulseWaveforms(Pulse,isIdeal,rfCarrier,phases,detected,Settings)
%
%   Input:
%     Pulse      pulse, from sf_pulseprogram or sf_programpoint; of several
%                user-defined waveforms, the first one is used
%     isIdeal    true for ideal pulses
%     rfCarrier  RF carrier frequency (MHz), 0 without a carrier
%     phases     phases (radians), one row per phase cycle step
%     detected   true if the signal is detected during the pulse
%     Settings   structure with fields
%       IntTimeStep        integration time step (µs)
%       DetTimeStep        detection time step (µs)
%       mwFreq             microwave carrier frequency (GHz), 0 without a
%                          carrier
%       freqShift          frequency (GHz) of the microwave carrier in the
%                          simulation frame
%       frameShift         simulation frame frequency (GHz)
%       Resonator          arguments of resonator() after mwFreq, cell array;
%                          empty without resonator
%       Mixer              options for rfmixer(), except the time step dt
%       rfGammaRef         gyromagnetic ratio (MHz/mT) for RF pulses without
%                          B2, can be empty
%       maxTransitionFreq  see rfTimeStep
%
%   Output:
%     Wave       structure with fields
%       t            time axis (µs); [0 0] for ideal pulses
%       IQ           wave forms in the simulation frame, one row per step;
%                    single numbers for ideal pulses
%       ringing      duration (µs) of the resonator ringing, empty without
%                    resonator
%       TimeStep     time step (µs)
%       FrameOffset, FrameFreq, FrameBand   see sf_buildevents
function Wave = pulseWaveforms(Pulse,isIdeal,rfCarrier,phases,detected,Settings)

Wave.TimeStep = Settings.IntTimeStep;
Wave.FrameOffset = Settings.freqShift;
Wave.FrameFreq = [];
Wave.FrameBand = [];

Pulse.isIdeal = isIdeal;
Pulse.isRF = strcmp(Pulse.Channel,'rf');
if Pulse.isRF
  Pulse.rfCarrier = rfCarrier;  % MHz
  Pulse.rfFrame = Settings.frameShift~=0;
  Pulse.Detected = detected;
  Pulse.maxTransitionFreq = Settings.maxTransitionFreq;  % MHz
  Wave.TimeStep = rfTimeStep(Pulse,Settings.DetTimeStep);
  [Wave.FrameOffset,Wave.FrameFreq,Wave.FrameBand] = rfFrameParameters(Pulse);
end
% Finite microwave pulses last exactly tp: a whole number of steps, slightly
% shorter than IntTimeStep if needed. Pulses shorter than IntTimeStep keep
% it, and give an error in sf_propagate.
if ~Pulse.isRF && ~isIdeal && ~isfield(Pulse,'IQ') && Pulse.tp>=Settings.IntTimeStep
  Wave.TimeStep = Pulse.tp/ceil(Pulse.tp/Settings.IntTimeStep-1e-9);
end
Pulse.TimeStep = Wave.TimeStep;
Settings.Mixer.dt = Wave.TimeStep;
startPhase = Pulse.Phase;
if isfield(Pulse,'IQ'), startPhase = 0; end  % Pulse.Phase does not apply to user-defined waveforms
for iStep = 1:size(phases,1)
  Pulse.Phase = startPhase + phases(iStep);
  [Wave.t,IQ,Wave.ringing] = pulseWaveform(Pulse,Settings);
  Wave.IQ(iStep,:) = IQ;
end
end

%-------------------------------------------------------------------------------
% pulseWaveform  Wave form of a pulse
%
%   [t,IQ,ringing] = pulseWaveform(Pulse,Settings)
%
%   Computes the wave form in the simulation frame:
%   - Ideal microwave pulses: t = 0 and a single complex number
%     IQ = Flip*exp(1i*phase), from which sf_propagate builds the
%     instantaneous rotation.
%   - RF pulses: lab-frame waveform (carrier at Pulse.rfCarrier, MHz, from
%     the start of the pulse, plus the pulse's Frequency, which is absolute
%     if the carrier is 0) in units of the RF field (mT). In a shifted
%     simulation frame (Pulse.rfFrame), the envelope relative to the center
%     frequency f0 of Pulse.Frequency instead, i.e. without the carrier and
%     with exp(-2i*pi*f0*t). Without B2, the amplitude is nominal: the flip
%     angle of a bare nucleus with the gyromagnetic ratio Settings.rfGammaRef
%     (MHz/mT).
%   - Finite microwave pulses, also user-defined waveforms: from
%     sf_mwwaveform, shifted from the frame of the carrier to the simulation
%     frame and resampled with the integration time step.
%
%   Input:
%     Pulse             pulse parameters (see pulse()), or IQ and t, and
%                       Phase (radians), with additional fields
%       isIdeal, isRF     pulse type
%       rfCarrier         RF carrier frequency (MHz, 0 without a carrier),
%                         RF pulses
%       rfFrame           true for the envelope in the nuclear RF frame,
%                         RF pulses
%       B2                RF field amplitude (mT), RF pulses, optional
%     Settings          see pulseWaveforms
%
%   Output:
%     t        time axis (µs); [0 0] for ideal pulses
%     IQ       wave form; single number for ideal pulses
%     ringing  duration (µs) of the resonator ringing, empty without resonator
function [t,IQ,ringing] = pulseWaveform(Pulse,Settings)
ringing = [];
if Pulse.isIdeal
  t = [0 0];  % zero duration (two time points for detection bookkeeping)
  IQ = Pulse.Flip*exp(1i*Pulse.Phase);
  return
end
Par = rmfield(Pulse,intersect(fieldnames(Pulse),{'isIdeal','isRF','rfCarrier','maxTransitionFreq',...
  'rfFrame','Detected','B2','Channel'}));  % parameters for pulse()
if Pulse.isRF
  if isfield(Pulse,'B2') && ~isempty(Pulse.B2)
    Par = rmfield(Par,intersect(fieldnames(Par),{'Flip','Qcrit'}));
    Par.Amplitude = Pulse.B2;  % mT
    [t,IQ] = pulse(Par);
  else
    if isempty(Settings.rfGammaRef)
      error('RF pulses in the full-space engine need B2 (in mT), or a nucleus to define a nominal flip angle.');
    end
    [t,IQ] = pulse(Par);
    IQ = IQ/Settings.rfGammaRef;  % MHz -> mT
  end
  if Pulse.rfFrame
    % envelope relative to the center frequency f0 of the pulse
    IQ = IQ.*exp(-2i*pi*mean(Pulse.Frequency([1 end]))*t);
  else
    IQ = IQ.*exp(2i*pi*Pulse.rfCarrier*t);
  end
  return
end
[t,IQ,ringing] = sf_mwwaveform(Par,Settings.mwFreq,Settings.Resonator);
% User-defined waveforms and those from resonator() have their own time
% steps, so they are resampled also without a frequency shift
if Settings.freqShift~=0 || isfield(Pulse,'IQ') || ~isempty(Settings.Resonator)
  [t,IQ] = rfmixer(t,IQ,Settings.freqShift,'IQshift',Settings.Mixer);
end
end

%-------------------------------------------------------------------------------
% rfTimeStep  Time step for RF pulses
%
%   dt = rfTimeStep(Pulse,DetTimeStep)
%
%   Lab-frame waveform: at least 40 points per period of the highest RF
%   frequency, and at least 100 steps per pulse (needed for RF frequencies
%   near zero). With the electron magnetic moment in the RF operator
%   (hyperfine enhancement), the field, constant within each step, also
%   has components at k/dt +- f_RF (k = 1,2,...; f_RF the highest RF
%   frequency), with amplitudes of about f_RF*dt/k relative to the RF
%   field. Where they meet an electron transition, they drive it (spurious
%   ENDOR lines). So the lowest of them, 1/dt - f_RF, is kept above all
%   transition frequencies, with a margin of 20%:
%   1/dt >= 1.2*(Pulse.maxTransitionFreq + f_RF). The propagator of each
%   step is exact, so the electron precession itself needs no finer steps.
%   Envelope in the nuclear RF frame (Pulse.rfFrame): the field is constant
%   within each step, so the step only needs to resolve the envelope. A
%   rectangular pulse at a fixed frequency is a single step. Otherwise, at
%   least 40 points per period of the largest offset of Pulse.Frequency
%   from its center, and at least 100 steps per pulse (amplitude shapes).
%   The step is at most DetTimeStep if the pulse is detected.
%   The step divides the pulse length, so that the waveform ends at tp.
%
%   Input:
%     Pulse        pulse; uses tp, Frequency (offsets from the carrier, or
%                  absolute frequencies without a carrier, MHz), Type,
%                  rfCarrier (MHz, 0 without a carrier), rfFrame, Detected,
%                  maxTransitionFreq (MHz, upper bound on the transition
%                  frequencies of the spin systems, 0 without hyperfine
%                  enhancement)
%     DetTimeStep  detection time step (µs)
%
%   Output:
%     dt           time step (µs)
function dt = rfTimeStep(Pulse,DetTimeStep)
tp = Pulse.tp;
if ~Pulse.rfFrame
  fRF = abs(Pulse.rfCarrier) + max(abs(Pulse.Frequency));  % MHz
  nSteps = max(100,ceil(40*fRF*tp));
  nSteps = max(nSteps,ceil(1.2*(Pulse.maxTransitionFreq + fRF)*tp));
  dt = tp/nSteps;
  return
end
maxOffset = max(abs(Pulse.Frequency - mean(Pulse.Frequency([1 end]))));
amplitudeShape = strtok(Pulse.Type,'/');
if strcmpi(amplitudeShape,'rectangular') && maxOffset==0
  nSteps = 1;
else
  nSteps = max(100,ceil(40*maxOffset*tp));
end
if Pulse.Detected
  nSteps = max(nSteps,ceil(tp/DetTimeStep*(1-1e-12)));
end
dt = tp/nSteps;
end

%-------------------------------------------------------------------------------
% rfFrameParameters  Carrier phase and nuclear frame of an RF pulse
%
%   [FrameOffset,FrameFreq,FrameBand] = rfFrameParameters(Pulse)
%
%   The waveform gets the start phase 2*pi*FrameOffset*1e3*tStart, tStart
%   being the start time of the pulse on the sequence clock.
%   - Lab-frame waveform: FrameOffset is the carrier, so that the carrier
%     phase is continuous over the sequence. sf_propagate multiplies the
%     waveform with exp(1i*startPhase).
%   - Envelope in the nuclear RF frame (Pulse.rfFrame), relative to the
%     center frequency f0 of Pulse.Frequency: the lab field is the envelope
%     times exp(2i*pi*FrameFreq*t) on the sequence clock, with FrameFreq =
%     rfCarrier + f0. With FrameOffset = -f0, the pulse waveform starts at
%     the start of the pulse, as in the lab frame. sf_propagate takes the
%     field relative to the start of the pulse and adds the frame phase
%     2*pi*FrameFreq*tStart to the start phase; rfFramePropagators applies
%     the start phase as a rotation of the whole pulse.
%
%   Input:
%     Pulse        pulse; uses Frequency (MHz), rfCarrier (MHz), rfFrame
%
%   Output:
%     FrameOffset  frequency (GHz) of the start-time phase
%     FrameFreq    frequency (MHz) of the nuclear RF frame; empty in the
%                  lab frame
%     FrameBand    [lowest highest] RF frequency of the pulse (MHz); empty
%                  in the lab frame
function [FrameOffset,FrameFreq,FrameBand] = rfFrameParameters(Pulse)
if ~Pulse.rfFrame
  FrameOffset = Pulse.rfCarrier/1e3;
  FrameFreq = [];
  FrameBand = [];
  return
end
f0 = mean(Pulse.Frequency([1 end]));
FrameOffset = -f0/1e3;
FrameFreq = Pulse.rfCarrier + f0;
FrameBand = Pulse.rfCarrier + [min(Pulse.Frequency) max(Pulse.Frequency)];
end

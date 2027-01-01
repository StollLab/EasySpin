% sf_parsesequence  Convert a pulse program for the subspace engine
%
%   [seq,reasons] = sf_parsesequence(Exp,Program,idealPulses)
%   [seq,reasons] = sf_parsesequence(Exp,Program,idealPulses,relaxation)
%   [seq,reasons] = sf_parsesequence(Exp,Program,idealPulses,relaxation,detOrders)
%
%   Converts a pulse program (from sf_pulseprogram) into the representation
%   used by the subspace engine (sf_engine_subspace). Each interval is a
%   pulse followed by a (possibly zero-length) delay.
%
%   Indirect dimensions are of three kinds:
%     1  linear increments of delays (also several delays, with any steps,
%        e.g. for a moved pulse): each interval gets longer by a fixed amount
%        per step. The subspace engine bins these dimensions
%        in the frequency domain (sf_peaks) or computes them point by point
%        with fixed delays (Opt.Binning).
%     2  the RF frequency of a single RF pulse, swept by the carrier or by
%        the pulse frequency, computed from the analytic response of each NMR
%        transition
%     3  any other parameter of the pulses or delays, computed point by
%        point from the pulse program at each point (sf_programpoint)
%   If a quantity is not a sum of changes along the dimensions
%   (Program.Coupled), one or all of the dimensions it depends on are of
%   kind 3 (see coupledKinds).
%
%   Transient detection adds a dimension of kind 1 after the indirect
%   dimensions: the spins evolve freely during detection, so the signal at
%   detection time t is that of a sequence whose last interval is longer
%   by t. If the transient is integrated (Exp.DetIntegrate), there is no such
%   dimension; the subspace engine integrates the signal analytically.
%
%   Coherence transfer pathways are coded per interval as 1 = alpha
%   population, 2 = beta population, 3 = +1 coherence, 4 = -1 coherence.
%
%   Input:
%     Exp  experiment structure, with fields
%       Pathways         coherence pathway selection, default 'all'
%       PhaseCycle       phase cycle, one row per step: phase of each pulse
%                        and receiver phase (radians), checked by saffron
%       DetPhase         detection phase (radians), set by saffron
%       mwFreq           microwave carrier frequency (GHz), optional
%       DetWindow        detection window: its start shifts the end of the
%                        last interval; also used for Exp.Pathways = 'echo'
%       DetTimeStep      time step (µs) of transients, optional, default
%                        from sf_dettimestep; not used with DetIntegrate
%       DetIntegrate     true to integrate the signal over the detection
%                        window, optional; no effect for a single point
%       DetFreq          detection frame frequency (GHz), optional
%       DetOperator, ResonatorFrequency, ResonatorQL, FrequencyResponse,
%       rfPhaseLocked    only checked for unsupported features
%     Program            pulse program: pulses, delays and indirect
%                        dimensions, from sf_pulseprogram
%     idealPulses        true: treat finite pulses as ideal
%     relaxation         relaxation on/off per element of Exp.Sequence
%                        (Opt.Relaxation); a single value, empty or omitted:
%                        on during all delays
%     detOrders          electron coherence orders that are detected, a
%                        subset of [-1 0 1]; default -1 (detection of S+).
%                        The pathways end in one of these orders.
%
%   Output:
%     seq  sequence structure (N intervals, nPathways pathways), with fields
%       N                number of intervals (number of pulses)
%       Pulse            1xN structure array, with fields Phase, tp,
%                        Frequency, Flip, ideal, B2 (RF pulses), shaped (true
%                        for finite microwave pulses that are not rectangular
%                        with a single frequency, including user-defined
%                        waveforms), and Par (their parameters, as in Program)
%       idealPulses      true: finite pulses treated as ideal (input)
%       t                delay after each pulse (µs), 1xN; the last one
%                        includes the shift of the detection point
%                        (start of Exp.DetWindow)
%       tRelax           part of t with relaxation on (µs), 1xN
%       delayInterval    interval of each delay in Exp.Sequence (0: before
%                        the first pulse)
%       isRF, nRFpulses  true for RF pulses (1xN), number of RF pulses
%       rfAxis           absolute RF frequencies (MHz) of an RF sweep (kind 2)
%       ExciteWidth      excitation window (MHz) for idealPulses, or []
%       ExciteWidths     all excitation windows (MHz) that occur over the points
%                        of the experiment, since dimensions of kind 3 can
%                        change pulse lengths
%       finitePulses     true if there are finite microwave pulses
%       DetPhase         detection phase (radians)
%       tLength          length of the sequence (µs) up to the detection
%                        point, at the first point
%       tLengthChange    its change along each dimension due to delays, cell
%                        array with one row vector (one value per point) per
%                        dimension
%       nPoints, kind    number of points and kind (1, 2, 3) of each
%                        dimension, including that of the transient
%       transientAxis    detection times (µs) of a transient, relative to
%                        the end of the sequence; empty for a single point
%                        and for an integrated signal
%       tIntegrate       length of the detection window (µs) over which the
%                        signal is integrated, 0 without integration
%       detOffset        frequency of the detection frame relative to
%                        Exp.mwFreq (MHz)
%       detRelaxed       true if relaxation is on during detection
%       prePulseDims     dimensions that only change delays before the first
%                        pulse (no effect on the initial state -Sz; the
%                        subspace engine rejects them)
%       kind1Dims        dimensions of kind 1, in increasing order
%       dt, nPointsInc   time increment (µs) and number of points of each
%                        kind-1 dimension
%       incScheme        incrementation scheme of the kind-1 dimensions,
%                        N x numel(kind1Dims): interval i gets longer by
%                        incScheme(i,d)*dt(d) per step along kind-1
%                        dimension d (several delays in an interval add up;
%                        negative for delays that get shorter)
%       incSchemeRelax   the part of incScheme from delays with relaxation on
%       ctp              coherence transfer pathways, nPathways x N
%       co               electron coherence orders, nPathways x N
%       echoOrders       orders selected by Exp.Pathways = 'echo' (echoes
%                        within the detection window), before pathways with
%                        zero prefactor are removed (empty otherwise)
%       echoTimes        echo time of each pathway (µs): its net electron
%                        coherence time at the end of the sequence, at the
%                        first point (with opposite sign for pathways that
%                        end in +1), so the echo forms this long after the
%                        end; NaN for pathways without echo
%       idxPulseL, idxPulseR   propagator blocks (1 = aa, 2 = bb, 3 = ab,
%                        4 = ba) of the pulses, nPathways x N
%       idxFreeL, idxFreeR   manifolds (1 = alpha, 2 = beta) of the free
%                        evolution after each pulse, nPathways x N
%       pathwayprefactor pulse and phase cycle prefactor of each pathway
%       nPathways        number of pathways
%     reasons   cell array of strings that list the features the subspace
%               engine does not support (empty if it supports all of them)

function [sequence,reasons] = sf_parsesequence(Exp,Program,idealPulses,relaxation,detOrders)

if nargin<5, detOrders = -1; end

reasons = {};
sequence = struct;

isPulse = Program.isPulse;
if ~any(isPulse)
  error('Exp.Sequence contains no pulses.');
end

% Intervals: pulse k and the delays after it. Delays before the first
% pulse have no effect on the initial state -Sz (no relaxation is applied
% before the first pulse). tRelax is the part of the delays of each
% interval with relaxation on (Opt.Relaxation per element of Exp.Sequence;
% entries for pulses have no effect, since there is no relaxation during
% pulses).
if nargin<4 || isempty(relaxation) || isscalar(relaxation)
  relaxed = true(1,numel(isPulse));
else
  relaxed = logical(relaxation(:).');
end
idxPulse = find(isPulse);
nPulses = numel(idxPulse);
idxDelay = find(~isPulse);
delayInterval = zeros(1,numel(idxDelay));  % interval of each delay (0: before first pulse)
t = zeros(1,nPulses);
tRelax = zeros(1,nPulses);
for iD = 1:numel(idxDelay)
  iInt = sum(idxPulse<idxDelay(iD));
  delayInterval(iD) = iInt;
  if iInt>0
    t(iInt) = t(iInt) + Program.delays(iD);
    if relaxed(idxDelay(iD))
      tRelax(iInt) = tRelax(iInt) + Program.delays(iD);
    end
  end
end
sequence.delayInterval = delayInterval;
sequence.t = t;
sequence.tRelax = tRelax;

% Pulses
Pulses = struct('Phase',cell(1,nPulses));
for k = 1:nPulses
  pulse_ = Program.Pulses{k};
  hasIQ = isfield(pulse_,'IQ');  % user-defined waveform
  Pulses(k).Phase = pulse_.Phase;
  Pulses(k).tp = pulse_.tp;
  Pulses(k).shaped = false;
  Pulses(k).Par = pulse_;
  Pulses(k).Frequency = pulse_.Frequency(1);
  swept = pulse_.Frequency(1)~=pulse_.Frequency(2);
  rect = any(strcmp(pulse_.Type,{'rectangular','rectangular/none'}));
  switch pulse_.Channel
    case 'mw'
      Pulses(k).ideal = Pulses(k).tp==0 || idealPulses;
      Pulses(k).shaped = Pulses(k).tp>0 && (~rect || hasIQ);
      if Pulses(k).shaped && idealPulses
        reasons{end+1} = 'shaped microwave pulses as ideal pulses (Opt.IdealPulses)'; %#ok<*AGROW>
      end
      if ~Pulses(k).shaped && swept
        reasons{end+1} = 'rectangular microwave pulses with a frequency range';
      end
      if Pulses(k).shaped
        Pulses(k).Flip = pi;  % placeholder, the waveform sets the strength
      elseif isfield(pulse_,'Flip') && ~isempty(pulse_.Flip)
        Pulses(k).Flip = pulse_.Flip;
      elseif isfield(pulse_,'Amplitude') && (Pulses(k).tp>0 || Program.sweptLength(k))
        % a pulse length sweep can start at zero: no pulse
        Pulses(k).Flip = 2*pi*pulse_.Amplitude*Pulses(k).tp;
      elseif Pulses(k).tp==0
        error('Pulse %d: the flip angle (Flip) is missing.',k);
      else
        % placeholder: rectangular pulses with other amplitude fields (e.g.
        % Qcrit) need the full-space engine
        reasons{end+1} = 'rectangular microwave pulses without Flip or Amplitude';
        Pulses(k).Flip = pi;
      end
    case 'rf'
      if ~rect
        reasons{end+1} = 'shaped or frequency-swept RF pulses';
      end
      if swept
        reasons{end+1} = 'frequency-swept RF pulses';
      end
      Pulses(k).ideal = false;
      Pulses(k).Flip = [];
      Pulses(k).B2 = [];
      if isfield(pulse_,'B2') && ~isempty(pulse_.B2)
        Pulses(k).B2 = pulse_.B2;
      elseif isfield(pulse_,'Flip') && ~isempty(pulse_.Flip)
        Pulses(k).Flip = pulse_.Flip;
      else
        % placeholder: shaped RF pulses are not supported, and RF pulses
        % with other amplitude fields (Amplitude) need the full-space engine
        if rect
          reasons{end+1} = 'RF pulses without Flip or B2';
        end
        Pulses(k).Flip = pi;
      end
  end
end
sequence.Pulse = Pulses;
sequence.N = nPulses;
sequence.idealPulses = idealPulses;

% RF pulses
isRF = Program.isRF;
sequence.isRF = isRF;
sequence.nRFpulses = sum(isRF);
if sequence.nRFpulses>1
  reasons{end+1} = 'more than one RF pulse';
end

% Excitation window for ideal-pulse orientation selection (idealPulses)
mwFinite = ~isRF & [Pulses.tp]>0;
if idealPulses && any(mwFinite)
  sequence.ExciteWidth = 1/min([Pulses(mwFinite).tp]);  % MHz
else
  sequence.ExciteWidth = [];
end
sequence.finitePulses = any(~[Pulses.ideal] & ~isRF);

% Without Exp.mwFreq, the subspace engine puts finite microwave pulses on
% resonance with every orientation (no orientation selection). A pulse
% frequency is then absolute (carrier at 0), which needs the full-space
% engine.
if ~isfield(Exp,'mwFreq')
  for p = find(~isRF & ~[Pulses.ideal])
    if any(Program.Pulses{p}.Frequency~=0) || isfield(Program.Pulses{p},'IQ')
      reasons{end+1} = 'absolute pulse frequencies (no Exp.mwFreq)';
      break
    end
  end
end

% Detection
% Detection window [start end] relative to the end of the sequence (µs), a
% single point for start = end; empty for detection during the whole
% sequence ('sequence')
if ~isfield(Exp,'DetWindow') || isempty(Exp.DetWindow)
  detWindow = [0 0];
elseif isnumeric(Exp.DetWindow)
  detWindow = [min(Exp.DetWindow) max(Exp.DetWindow)];
else
  detWindow = [];
end
% The start of the detection window shifts the end of the last interval by
% detShift, so the delays after the last pulse get longer (or shorter, for a
% negative shift; saffron checks that the window starts after the last
% pulse). A window with different start and end gives a transient, a single
% number (or two equal ones) a single point. With Exp.DetIntegrate, the
% signal is integrated over the window.
sequence.transientAxis = [];
sequence.tIntegrate = 0;
if isempty(detWindow)
  reasons{end+1} = 'detection during the whole sequence (Exp.DetWindow = ''sequence'')';
  detShift = 0;
else
  detShift = detWindow(1);
  if detWindow(2)>detWindow(1)
    if isfield(Exp,'DetIntegrate') && Exp.DetIntegrate
      sequence.tIntegrate = diff(detWindow);
    else
      sequence.transientAxis = transientAxis(detWindow,Exp,Program);
    end
    if any(isRF)
      reasons{end+1} = 'transient detection with RF pulses (Exp.DetWindow)';
    end
  end
end
if isfield(Exp,'DetOperator') && ~isempty(Exp.DetOperator)
  reasons{end+1} = 'detection operators (Exp.DetOperator)';
end
sequence.detOffset = 0;
if isfield(Exp,'DetFreq') && ~isempty(Exp.DetFreq)
  if isfield(Exp,'mwFreq')
    sequence.detOffset = (Exp.DetFreq-Exp.mwFreq)*1e3;  % GHz -> MHz
  else
    reasons{end+1} = 'Exp.DetFreq without Exp.mwFreq';
  end
end
if any(isfield(Exp,{'ResonatorFrequency','ResonatorQL','FrequencyResponse'}))
  reasons{end+1} = 'resonator';
end
sequence.DetPhase = Exp.DetPhase;

% Indirect dimensions
%-------------------------------------------------------------------------------
nPoints = [Program.Dims.nPoints];
nDims = numel(nPoints);
dt = zeros(1,nDims);
kind = zeros(1,nDims);
% Incrementation scheme of the linear delay increments (kind 1): interval
% i gets longer by incScheme(i,d)*dt(d) per step along dimension d.
% incSchemeRelax is the part of incScheme from delays with relaxation on.
incScheme = zeros(nPulses,nDims);
incSchemeRelax = zeros(nPulses,nDims);
prePulseDims = zeros(1,0);  % dimensions that only change delays before the first pulse
for d = 1:nDims
  Changes = Program.Dims(d).Changes;
  isDelay = strcmp({Changes.type},'delay');
  DelayChanges = Changes(isDelay);
  delayStep = [DelayChanges.step];
  % RF frequency sweep (kind 2): only the carrier or the frequency of an RF
  % pulse changes
  rfCarrierSweep = isscalar(Changes) && strcmp(Changes.type,'rfCarrier');
  rfPulseSweep = isscalar(Changes) && strcmp(Changes.field,'Frequency') && ...
    isRF(Changes.index) && isempty(Changes.element);

  if all(isDelay) && ~any(isnan(delayStep)) && any(delayStep~=0)
    % linear delay increments (kind 1): binned, or computed point by point,
    % along this dimension in the subspace engine
    kind(d) = 1;
    dt(d) = abs(delayStep(find(delayStep~=0,1)));
    for C = DelayChanges
      iInt = delayInterval(C.index);
      if iInt==0, continue; end  % before the first pulse: no effect
      incScheme(iInt,d) = incScheme(iInt,d) + C.step/dt(d);
      if relaxed(idxDelay(C.index))
        incSchemeRelax(iInt,d) = incSchemeRelax(iInt,d) + C.step/dt(d);
      end
    end
    if ~any(incScheme(:,d))
      % the changes cancel within each interval, or only change delays
      % before the first pulse (no effect on the initial state -Sz, but on
      % other initial states in the full-space engine): no interval changes
      if all(delayInterval([DelayChanges.index])==0)
        prePulseDims(end+1) = d;
      end
      kind(d) = 3;
      incSchemeRelax(:,d) = 0;
    end
  elseif rfCarrierSweep || rfPulseSweep
    kind(d) = 2;
    % absolute RF frequencies: carrier (or 0) + pulse frequency + sweep
    if rfPulseSweep
      iRF = Changes.index;
    else
      iRF = find(isRF,1);
    end
    sequence.rfAxis = Program.rfCarrier + Changes.values.' + Pulses(iRF).Frequency;
  else
    kind(d) = 3;
    for C = Changes(~isDelay)
      if strcmp(C.type,'rfCarrier')
        reasons{end+1} = 'RF carrier frequency sweeps together with other changes';
      elseif isRF(C.index)
        reasons{end+1} = 'indirect dimensions over RF pulse parameters';
      end
    end
  end
end
if ~isempty(Program.Coupled)
  % Quantities that are not a sum of changes along the dimensions: some
  % dimensions are computed point by point, so that the others have linear
  % delay increments or are computed point by point as well
  kind = coupledKinds(kind,Program,delayInterval,nPulses);
  prePulseDims = setdiff(prePulseDims,[Program.Coupled.dims]);
  for C = Program.Coupled
    if strcmp(C.type,'rfCarrier') || (strcmp(C.type,'pulse') && isRF(C.index))
      reasons{end+1} = 'indirect dimensions over RF pulse parameters';
    end
  end
end
if sum(kind==2)>1 || (any(kind==2) && (any(kind==1) || any(kind==3)))
  reasons{end+1} = 'RF frequency sweeps combined with other indirect dimensions';
end
if any(kind==2) && sequence.nRFpulses~=1
  reasons{end+1} = 'RF frequency sweeps need exactly one RF pulse';
end
if sequence.nRFpulses>0 && ~any(kind==2)
  reasons{end+1} = 'RF pulses without an RF frequency sweep';
end
if isfield(Exp,'rfPhaseLocked') && Exp.rfPhaseLocked
  reasons{end+1} = 'phase-locked RF (Exp.rfPhaseLocked)';
end

% Delays must stay nonnegative at all points. Pulses that cross need the
% full-space engine.
% A negative detection shift shortens the last delay of the sequence.
delayLengths = Program.delays;
detDelayLengths = delayLengths;
if ~isPulse(end)
  detDelayLengths(end) = detDelayLengths(end) + detShift;
end
minChange = arrayfun(@(k) min(sf_gridchange(Program,'delay',k),[],'all'),1:numel(idxDelay));
if any(detDelayLengths+minChange < -1e-12*max([1 delayLengths]))
  reasons{end+1} = 'delays that become negative (crossing pulses)';
end

% Length of the sequence (µs), from its start to the detection point: all
% delays (also before the first pulse), pulse lengths and the detection
% shift, at the first point, and its change at each point along each
% dimension due to delays (moved pulses keep it). Pulse lengths only change
% along kind-3 dimensions, for which the engine parses each point.
sequence.tLength = sum(delayLengths) + sum([Pulses.tp]) + detShift;
sequence.tLengthChange = cell(1,nDims);
for d = 1:nDims
  change = zeros(1,nPoints(d));
  for C = Program.Dims(d).Changes
    if strcmp(C.type,'delay')
      change = change + C.values.';
    end
  end
  sequence.tLengthChange{d} = change;
end

% Excitation windows (idealPulses) over all points, from the length of the
% shortest finite microwave pulse
sequence.ExciteWidths = [];
if idealPulses
  tpMin = Inf;
  for k = find(~isRF)
    tp = Pulses(k).tp + sf_gridchange(Program,'pulse',k,'tp');
    tp(tp<=0) = Inf;  % ideal pulses, no window
    tpMin = min(tpMin,tp);
  end
  windows = reshape(unique(1./tpMin),1,[]);
  sequence.ExciteWidths = windows(windows>0);
end

sequence.nPoints = nPoints;
sequence.kind = kind;
sequence.prePulseDims = prePulseDims;
kind1Dims = find(kind==1);
sequence.kind1Dims = kind1Dims;
sequence.incScheme = incScheme(:,kind1Dims);
sequence.incSchemeRelax = incSchemeRelax(:,kind1Dims);
sequence.dt = dt(kind1Dims);
sequence.nPointsInc = nPoints(kind1Dims);

% Parse/generate coherence transfer pathways
if isfield(Exp,'Pathways') && ~isempty(Exp.Pathways)
  pathways = Exp.Pathways;
else
  pathways = 'all';
end
if isnumeric(pathways) && any(abs(pathways(:))>1 & isfinite(pathways(:)))
  % not among the pathways of a single EPR transition
  reasons{end+1} = 'coherence orders beyond 1 (Exp.Pathways)';
  pathways = 'all';
end
[ctp,co,sequence.echoOrders,tNet] = selectPathways(pathways,sequence,Program,detWindow,detOrders);
nPathways = size(ctp,1);

% Detection point: the last interval ends detShift after the end of the
% sequence. The echo times (tNet) stay relative to the end of the
% sequence. The shift takes the relaxation setting of the delay it
% changes, as in the full-space engine: the last element of the sequence
% if it is a delay, otherwise the last delay (or, without delays, on if
% relaxation is on anywhere). The same applies to the transient.
if ~isPulse(end)
  detRelaxed = relaxed(end);
elseif ~isempty(idxDelay)
  detRelaxed = relaxed(idxDelay(end));
else
  detRelaxed = any(relaxed);
end
sequence.t(nPulses) = sequence.t(nPulses) + detShift;
sequence.tRelax(nPulses) = sequence.tRelax(nPulses) + detRelaxed*detShift;
sequence.detRelaxed = detRelaxed;

% Transient: the last interval gets longer by one time step per point
if ~isempty(sequence.transientAxis)
  tDet = sequence.transientAxis - detShift;  % from the start of the window
  lastInterval = double((1:nPulses).'==nPulses);
  sequence.nPoints(end+1) = numel(tDet);
  sequence.kind(end+1) = 1;
  sequence.kind1Dims(end+1) = numel(sequence.kind);
  sequence.incScheme(:,end+1) = lastInterval;
  sequence.incSchemeRelax(:,end+1) = lastInterval*detRelaxed;
  sequence.dt(end+1) = tDet(2);
  sequence.nPointsInc(end+1) = numel(tDet);
  sequence.tLengthChange{end+1} = tDet;
end

% Block information for left and right propagation
[idxFreeL,idxFreeR,idxPulseL,idxPulseR] = pathwayparser(ctp);

% Pulse transfer prefactors (ideal mw pulses) and phase cycle weights. The
% signal is the average over the steps of the phase cycle, each step with
% its pulse phases and the receiver phase (Exp.PhaseCycle). A pathway gets
% the factor exp(-1i*dco*phase) from the phase of a finite microwave pulse
% (dco: change in coherence order), and the transfer amplitude of its
% propagator blocks from an ideal pulse. The RF pulses transfer
% populations, independent of their phase.
if isfield(Exp,'PhaseCycle') && ~isempty(Exp.PhaseCycle)
  cycPhases = Exp.PhaseCycle(:,1:nPulses);
  cycWeights = exp(-1i*Exp.PhaseCycle(:,end))/size(Exp.PhaseCycle,1);
else
  cycPhases = zeros(1,nPulses);
  cycWeights = 1;
end
nSteps = numel(cycWeights);
dco = diff([zeros(nPathways,1) co],1,2);  % change in coherence order at each pulse
f = ones(nPathways,nSteps);  % one column per step
for p = find(~isRF)
  if Pulses(p).ideal
    theta = Pulses(p).Flip;
    phi = Pulses(p).Phase + cycPhases(:,p).';
    c = cos(theta/2)*ones(1,nSteps);
    sn = sin(theta/2);
    U = [c; c; -1i*sn*exp(-1i*phi); -1i*sn*exp(1i*phi)];  % blocks aa, bb, ab, ba; one column per step
    f = f.*U(idxPulseL(:,p),:).*conj(U(idxPulseR(:,p),:));
  else
    f = f.*exp(-1i*dco(:,p)*cycPhases(:,p).');
  end
end
prefactor = f*cycWeights;

% Remove pathways with negligible prefactor
rmv = abs(prefactor)<1e-10;
if all(rmv)
  % no signal (e.g. a pi pulse creates no coherence): keep one pathway
  % with zero amplitude
  rmv(1) = false;
  prefactor(1) = 0;
end
if any(rmv)
  ctp(rmv,:) = [];
  co(rmv,:) = [];
  idxFreeL(rmv,:) = [];
  idxFreeR(rmv,:) = [];
  idxPulseL(rmv,:) = [];
  idxPulseR(rmv,:) = [];
  prefactor(rmv) = [];
  tNet(rmv) = [];
end

% Echo time of each pathway: its net electron coherence time at the end of
% the sequence; NaN for pathways without echo
tNet(~formsEcho(co)) = NaN;

sequence.ctp = ctp;
sequence.co = co;
sequence.echoTimes = tNet;
sequence.idxPulseL = idxPulseL;
sequence.idxPulseR = idxPulseR;
sequence.idxFreeL = idxFreeL;
sequence.idxFreeR = idxFreeR;
sequence.pathwayprefactor = prefactor;
sequence.nPathways = numel(prefactor);

reasons = unique(reasons,'stable');

end

%-------------------------------------------------------------------------------
% coupledKinds  Kinds of the dimensions with coupled quantities
%
%   kind = coupledKinds(kind,Program,delayInterval,nPulses)
%
%   With a quantity that depends on several dimensions other than as a sum
%   (Program.Coupled), e.g. a delay x.*T, at least one of these dimensions
%   has to be computed point by point (kind 3). At each of its points, the
%   changes along the other dimensions are often linear delay increments
%   (kind 1), with different steps at each point. They keep this kind if the
%   same intervals change at all points. Otherwise, all dimensions of the
%   quantity are computed point by point.
%
%   Input:
%     kind           kind of each dimension, from Program.Dims only
%     Program        pulse program, from sf_pulseprogram
%     delayInterval  interval of each delay (0: before the first pulse)
%     nPulses        number of pulses
%
%   Output:
%     kind           kind of each dimension
function kind = coupledKinds(kind,Program,delayInterval,nPulses)

coupledDims = unique([Program.Coupled.dims]);
nPoints = [Program.Dims.nPoints];
[~,order] = sort(nPoints(coupledDims));
for dFixed = coupledDims(order)  % fewest points first
  linearDims = setdiff(find(kind==1),dFixed);
  if isempty(linearDims), break; end
  remaining = setdiff(1:numel(kind),dFixed);
  suitable = true;
  for k = 1:nPoints(dFixed)
    Programk = sf_programpoint(Program,dFixed,k);
    suitable = isempty(Programk.Coupled);
    for d = linearDims
      if ~suitable, break; end
      intervals = changedIntervals(Programk.Dims(remaining==d).Changes,delayInterval,nPulses);
      intervals1 = changedIntervals(Program.Dims(d).Changes,delayInterval,nPulses);  % first point
      suitable = any(intervals) && isequal(intervals,intervals1);
    end
    if ~suitable, break; end
  end
  if suitable
    kind(dFixed) = 3;
    return
  end
end
kind(coupledDims) = 3;

end

%-------------------------------------------------------------------------------
% changedIntervals  Intervals changed by linear delay increments
%
%   intervals = changedIntervals(Changes,delayInterval,nPulses)
%
%   Input:
%     Changes        changes along a dimension, see sf_pulseprogram
%     delayInterval  interval of each delay (0: before the first pulse)
%     nPulses        number of pulses
%
%   Output:
%     intervals      true for intervals that change, 1 x nPulses; [] if the
%                    changes are not linear delay increments
function intervals = changedIntervals(Changes,delayInterval,nPulses)
if ~all(strcmp({Changes.type},'delay')) || any(isnan([Changes.step]))
  intervals = [];
  return
end
steps = zeros(1,nPulses);
for C = Changes
  iInt = delayInterval(C.index);
  if iInt>0, steps(iInt) = steps(iInt) + C.step; end
end
intervals = abs(steps)>1e-12*max(abs([Changes.step]));
end

%-------------------------------------------------------------------------------
% transientAxis  Detection times of a transient
%
%   t = transientAxis(detWindow,Exp,Program)
%
%   Input:
%     detWindow  detection window [start end] (µs) relative to the end of
%                the sequence
%     Exp        experiment; uses DetTimeStep, mwFreq, DetFreq
%     Program    pulse program, from sf_pulseprogram
%
%   Output:
%     t          evenly spaced times (µs) from start to end, with steps of
%                Exp.DetTimeStep, or slightly shorter ones if the window is
%                not a multiple of it, as in the full-space engine
function t = transientAxis(detWindow,Exp,Program)
if isfield(Exp,'DetTimeStep')
  dt = Exp.DetTimeStep;
else
  dt = sf_dettimestep(Program,Exp);
end
nSteps = ceil(diff(detWindow)/dt-1e-9);
t = linspace(detWindow(1),detWindow(2),nSteps+1);
end

%-------------------------------------------------------------------------------
% selectPathways  Coherence transfer pathways selected by Exp.Pathways
%
%   [ctp,co,echoOrders,tNet] = selectPathways(pathways,sequence,Program,detWindow,detOrders)
%
%   Enumerates the pathways that can be detected and applies Exp.Pathways.
%
%   The net electron coherence time tNet of a pathway is the sum of its
%   evolution times, each multiplied by the coherence order. During
%   detection, the last interval has order -1, so the net coherence time
%   decreases and the echo of the pathway forms tNet after the end of the
%   sequence. For pathways that end in order +1, all signs are reversed.
%
%   With 'echo', selects the pathways with at least one coherence order
%   inversion whose echo forms within the detection window at all points
%   of the experiment (exactly at the detection point for single-point
%   detection). Finite microwave pulses shift the echo by up to their total
%   length, so the window is widened by it (the largest length over the
%   experiment).
%
%   Input:
%     pathways    pathway selection (Exp.Pathways): 'all', 'echo', a character
%                 array of orders per pulse ('+', '-', '0', 'c' = +1 or -1,
%                 '.' = any), or a numeric matrix (NaN = any)
%     sequence    parsed sequence; uses N, t, isRF, Pulse, idealPulses,
%                 delayInterval
%     Program     pulse program, see sf_pulseprogram; uses Dims, Coupled
%     detWindow   detection window [start end] (µs) relative to the end of
%                 the sequence, start = end for a single point; empty for
%                 detection during the whole sequence
%     detOrders   electron coherence orders that are detected, a subset of
%                 [-1 0 1]
%
%   Output:
%     ctp         coherence transfer pathways, nPathways x nPulses
%     co          electron coherence orders, nPathways x nPulses
%     echoOrders  co for Exp.Pathways = 'echo', otherwise empty
%     tNet        net electron coherence time (µs) of each pathway at the
%                 end of the sequence, at the first point, with opposite
%                 sign for pathways that end in +1, 0 for pathways that end
%                 in 0, nPathways x 1

function [ctp,co,echoOrders,tNet] = selectPathways(pathways,sequence,Program,detWindow,detOrders)

nPulses = sequence.N;
isRF = sequence.isRF;  % whether a pulse is an RF pulse

% Enumerate all pathways that end in a detected electron coherence order, e.g.
% -1 (S-) for the detection of S+. Encoding: 1=aa (Salpha), 2=bb (Sbeta),
% 3=ab (S+), 4=ba (S-).
ctp = 2;  % Sbeta (= identity/2-Sz) before first pulse
for p = 1:nPulses-1  % loop over pulses
  ctp = [repelem(ctp,4,1) repmat((1:4).',size(ctp,1),1)];  % each pulse gives 4 new states
end
ordersOfStates = [0 0 +1 -1];
finalStates = find(ismember(ordersOfStates,detOrders)).';
ctp = [repelem(ctp,numel(finalStates),1) repmat(finalStates,size(ctp,1),1)];

% RF pulses don't change the electron state
keep = all(ctp(:,[false isRF])==ctp(:,[isRF false]),2);
ctp = ctp(keep,2:end);  % also remove initial state

% Determine coherence orders for all intervals
co = (ctp==3) - (ctp==4);  % +1 and -1 coherence, 0 for populations

% Evolution time of each interval at all points (one array dimension per
% indirect dimension). The spins evolve during RF pulses, so their lengths
% count as evolution time (the lengths of microwave pulses do not).
% tpMax is the largest length of each pulse over the experiment.
t = num2cell(sequence.t);
tpMax = zeros(1,nPulses);
for p = 1:nPulses
  tp = sequence.Pulse(p).tp + sf_gridchange(Program,'pulse',p,'tp');
  tpMax(p) = max(tp,[],'all');
  if isRF(p), t{p} = t{p} + tp; end
end
for k = find(sequence.delayInterval>0)  % delays before the first pulse have no effect
  iInt = sequence.delayInterval(k);
  t{iInt} = t{iInt} + sf_gridchange(Program,'delay',k);
end

% Net electron coherence time at the end of the sequence (first point): the
% echo of a pathway forms tNet after the end of the sequence. Pathways that
% end in +1 are the mirror pathways (all orders reversed) of those that end
% in -1, and form their echo at the same time.
coEcho = -co(:,end).*co;  % orders relative to a final order of -1
tNet = coEcho*cellfun(@(t) t(1),t(:));

echoOrders = [];

if strcmp(pathways,'all')
  selected = true(size(co,1),1);

elseif strcmp(pathways,'echo')
  if isempty(detWindow)
    error(['Exp.Pathways = ''echo'' needs a detection window or a single detection point. ' ...
      'With Exp.DetWindow = ''sequence'', give the pathways explicitly.']);
  end
  if ~any(abs(detOrders)==1)
    error(['Exp.Pathways = ''echo'' needs a detection operator that detects electron ' ...
      'coherence, such as S+ or Sx. For other operators (Exp.DetOperator), e.g. Sz, ' ...
      'give the pathways explicitly, e.g. ''+0''.']);
  end
  % Range of the echo time over all points
  tMin = zeros(size(tNet));
  tMax = zeros(size(tNet));
  for k = 1:size(co,1)
    tEcho = 0;
    for p = 1:nPulses
      tEcho = tEcho + coEcho(k,p)*t{p};
    end
    tMin(k) = min(tEcho,[],'all');
    tMax(k) = max(tEcho,[],'all');
  end
  % Finite microwave pulses shift the echo by up to their total length; a
  % pulse counts as finite if it is finite at any point
  finiteMW = ~isRF & tpMax>0 & ~sequence.idealPulses;
  tol = sum(tpMax(finiteMW));
  threshold = 1e-12*max([1 cellfun(@(t) max(abs(t),[],'all'),t)]);
  selected = formsEcho(co) & tMin>=detWindow(1)-tol-threshold & tMax<=detWindow(2)+tol+threshold;
  if ~any(selected)
    error('No pathway has its echo within the detection window (Exp.DetWindow) at all points of this experiment.');
  end
  echoOrders = co(selected,:);

else
  if size(pathways,2)~=nPulses
    error('Exp.Pathways has %d entries per pathway, but the sequence has %d pulses.',size(pathways,2),nPulses);
  end
  orders = pathways;
  if ischar(pathways)
    if any(~ismember(pathways(:),'+-0c.'))
      error('Exp.Pathways can only contain ''+'', ''-'', ''0'', ''c'' and ''.''.');
    end
    orders = nan(size(pathways));  % NaN: any order
    orders(pathways=='+') = +1;
    orders(pathways=='-') = -1;
    orders(pathways=='0') = 0;
    orders(pathways=='c') = Inf;  % Inf: +1 or -1
  end
  before = [zeros(size(orders,1),1) orders(:,1:end-1)];
  change = abs(orders-before);  % NaN or Inf if an order is not fixed
  k = find(isRF & any(change>0 & change<Inf,1),1);
  if ~isempty(k)
    error('Exp.Pathways: RF pulses (pulse %d) cannot change the electron coherence order.',k);
  end
  selected = false(size(co,1),1);
  for r = 1:size(orders,1)
    o = orders(r,:);
    selected = selected | all(co==o | isnan(o) | (isinf(o) & co~=0),2);
  end
end

ctp = ctp(selected,:);
co = co(selected,:);
tNet = tNet(selected);
if isempty(ctp)
  if isequal(detOrders,-1)
    error(['No coherence transfer pathway is detectable with Exp.Pathways. With the detection of S+, ' ...
      'pathways must end in -1. The mirror pathways, which end in +1 (e.g. ''-+'' ' ...
      'instead of ''+-''), contain the same information.']);
  else
    error(['No coherence transfer pathway is detectable with Exp.Pathways. With the given detection ' ...
      'operators (Exp.DetOperator), pathways must end in %s.'],strjoin(compose('%d',detOrders),' or '));
  end
end

end

%-------------------------------------------------------------------------------
% formsEcho  Determine which pathways form an echo during detection
%
%   echo = formsEcho(co)
%
%   A pathway forms an echo if it ends in electron coherence (+1 or -1) and
%   has the opposite coherence order at an earlier time.
%
%   Input:
%     co    electron coherence orders, nPathways x nPulses
%
%   Output:
%     echo  true for pathways that form an echo, nPathways x 1

function echo = formsEcho(co)
echo = co(:,end)~=0 & any(co==-co(:,end),2);
end

%-------------------------------------------------------------------------------
% pathwayparser  Propagator blocks of coherence transfer pathways
%
%   [freeL,freeR,pulseL,pulseR] = pathwayparser(ctp)
%
%   Input:
%     ctp             coherence transfer pathways, nPathways x nPulses array, with
%                     1 = Salpha, 2 = Sbeta, 3 = S+, 4 = S-
%
%   Output:
%     freeL, freeR    left and right manifolds (1 = alpha, 2 = beta) of each
%                     free evolution, nPathways x nPulses array
%     pulseL, pulseR  left and right propagator blocks (1 = aa, 2 = bb, 3 =
%                     ab, 4 = ba) of each pulse, nPathways x nPulses array

function [freeL,freeR,pulseL,pulseR] = pathwayparser(ctp)

% General superpropagator
%      Sa  Sb  S+  S-
% Sa   aa  ++  a+  +a
% Sb   --  bb  -b  b-
% S+   a-  +b  ab  +-
% S-   -a  b+  -+  ba
propL = [1 3 1 3; 4 2 4 2; 1 3 1 3; 4 2 4 2];
propR = [1 3 3 1; 4 2 2 4; 4 2 2 4; 1 3 3 1];

before = [ones(size(ctp,1),1)*2 ctp(:,1:end-1)];
idx = ctp + (before-1)*4;
pulseL = propL(idx);
pulseR = propR(idx);

idx = 5*ctp - 4;
freeL = propL(idx);
freeR = propR(idx);

end

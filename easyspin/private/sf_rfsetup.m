% sf_rfsetup  Set up the RF pulses for the full-space engine of saffron
%
%   rf = sf_rfsetup(Sys,Exp,Opt,Events,Vary,averageOverChi,rwaThreshold)
%
%   Collects everything about the RF pulses that is the same for all
%   orientations, for sf_rfaverage.
%
%   In a shifted simulation frame, RF pulses are propagated in the nuclear
%   RF frame (see sf_rfframe), with the rotating-wave approximation where
%   its error is at most rwaThreshold, and are stepped
%   otherwise (see rfSteppedPropagators in sf_propagate). The choice is made
%   for each point, so that e.g. an RF sweep is stepped only at the RF
%   frequencies where the error is large.
%
%   Random RF phase (Exp.rfPhaseLocked = false): the RF carrier has a random
%   phase in each shot, the same for all RF pulses of the shot. The signal
%   is averaged over it with an internal cycle of equally spaced phases (see
%   sf_rfaverage). Within the rotating-wave approximation, a phase phi of
%   the RF field rotates each RF propagator about G (see sf_rfframe),
%   U -> R*U*R' with R = exp(-1i*phi*G). The state before an RF pulse and
%   the detection operator propagated back to its end have parts with f
%   orders between -K and K, K = max(f)-min(f) = 2*sum(I), which acquire the
%   factors exp(1i*k*phi). Each RF pulse thus adds harmonics of phi up to
%   order 2*K. RF pulses separated only by delays act as one, since the free
%   evolution (and the projection onto electron coherence orders) commutes
%   with G, so the rotations between them cancel. With nGroups such groups,
%   the signal is a trigonometric polynomial of degree at most 2*nGroups*K,
%   and its average over 2*nGroups*K+1 equally spaced phases is exact.
%   Without the rotating-wave approximation (stepped RF pulses, lab frame),
%   the counter-rotating part of the field adds higher harmonics, and
%   sf_rfaverage increases the number of phases until the result converges.
%
%   Input:
%     Sys             validated spin system
%     Exp             experiment; uses
%       Field           static magnetic field (mT)
%       rfPhaseLocked   true if the RF carrier has the same phase in every
%                       shot, default false
%     Opt             options; uses rfEnhancement
%     Events          events, from sf_buildevents and sf_propagationsetup
%     Vary            indirect dimensions, from sf_buildevents, or []
%     averageOverChi  true for powders, see sf_engine_fullspace
%     rwaThreshold    largest rotating-wave error, see saffron_single
%
%   Output:
%     rf  [] if there are no RF pulses, otherwise a structure with fields
%       pulseEvents        indices of all pulse events in Events
%       rfEvents           indices of the RF pulse events
%       rfPulses           pulse number of each RF pulse (index into
%                          pulseEvents)
%       shiftedFrame       true for a shifted simulation frame, with the
%                          secular Hamiltonian and the nuclear RF frame
%       enhancement        true to include the hyperfine enhancement
%       Field              static magnetic field (mT)
%       SysE               electron spins of the spin system only, in the
%                          molecular frame, validated, for the tilt of the
%                          electron spins by the RF field (see rfOperators
%                          in sf_rfaverage); [] if not needed
%       nPhases            number of RF phases that gives the exact average
%                          over the random RF phase within the rotating-wave
%                          approximation, 1 for a phase-locked RF
%       averageDirections  true to average over the RF field direction
%       chiRange           range of the RF field direction (radians): half a
%                          turn with a random RF phase (n and -n differ only
%                          by the RF phase pi), else a full turn
%       drive              shifted frame: largest field amplitude (mT),
%                          lowest and highest frequency (MHz) and length
%                          (µs) of each RF pulse at each point, one row per
%                          pulse and point (see sf_rfframe)
%       driveRows          for each RF pulse, the rows of drive at each
%                          point, cell array; arrays of the same size as the
%                          array of the wave forms of the pulse in Vary
%       rwaThreshold       as in the input

function rf = sf_rfsetup(Sys,Exp,Opt,Events,Vary,averageOverChi,rwaThreshold)

rf.pulseEvents = find(cellfun(@(E) strcmp(E.type,'pulse'),Events));
isRF = cellfun(@(E) strcmp(E.Channel,'rf'),Events(rf.pulseEvents));
if ~any(isRF)
  rf = [];
  return
end

rf.rfPulses = find(isRF);
rf.rfEvents = rf.pulseEvents(isRF);
nRF = numel(rf.rfEvents);
rf.shiftedFrame = Events{1}.FrameShift~=0;
rf.enhancement = Opt.rfEnhancement;
rf.Field = Exp.Field;
rf.rwaThreshold = rwaThreshold;

% Field amplitudes, frequency bands and pulse lengths, for the rotating-wave
% error
rf.drive = zeros(0,4);
rf.driveRows = cell(1,nRF);
if rf.shiftedFrame
  logmsg(1,'  RF pulses in the nuclear RF frame (rotating-wave approximation), stepped where its error is too large');
  for k = 1:nRF
    iPulse = rf.rfPulses(k);
    if ~isempty(Vary) && ~isempty(Vary.Pulses{iPulse})
      % wave forms of the points (sf_propagate loads them for each point)
      IQs = Vary.Pulses{iPulse}.IQs;
      ts = Vary.Pulses{iPulse}.ts;
      FrameBands = Vary.Pulses{iPulse}.FrameBands;
    else
      IQs = {Events{rf.rfEvents(k)}.IQ};
      ts = {Events{rf.rfEvents(k)}.t};
      FrameBands = {Events{rf.rfEvents(k)}.FrameBand};
    end
    amplitudes = cellfun(@(IQ) max(abs(IQ(:))),IQs(:));
    lengths = cellfun(@(t) t(end),ts(:));
    rf.driveRows{k} = reshape(size(rf.drive,1)+(1:numel(IQs)),size(IQs));
    rf.drive = [rf.drive; amplitudes vertcat(FrameBands{:}) lengths];
  end
end

% Averages over the RF field direction in powders, and over the random RF
% phase
rf.averageDirections = averageOverChi;
rf.chiRange = 2*pi;
rf.nPhases = 1;
if ~(isfield(Exp,'rfPhaseLocked') && Exp.rfPhaseLocked)
  rf.chiRange = pi;
  % groups of RF pulses without microwave pulses between them, in the order
  % of the sequence; if a delay can become negative along an indirect
  % dimension, pulses can change their order, and each RF pulse counts
  nGroups = sum(diff([false isRF])==1);
  if ~isempty(Vary)
    minLength = cellfun(@(E) E.t(end),Events);
    for d = 1:numel(Vary.IncrementationTable)
      increments = Vary.IncrementationTable{d};  % events x points, empty if none
      if ~isempty(increments)
        minLength = minLength + min(0,min(increments,[],2)).';
      end
    end
    % delays with such additional changes are given as arrays of
    % nonnegative lengths (see sf_findsweeps)
    minLength(~cellfun(@isempty,Vary.CoupledLengths)) = 0;
    if any(minLength<0), nGroups = nRF; end
  end
  rf.nPhases = 2*nGroups*sum(2*Sys.Spins(Sys.nElectrons+1:end)) + 1;
  logmsg(1,'  random RF phase: average over %d phases',rf.nPhases);
end

% Electron-only spin system
rf.SysE = [];
if rf.enhancement && rf.shiftedFrame
  SysE = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
  SysE = nucspinrmv(SysE,1:Sys.nNuclei);
  SysE.processed = false;
  [rf.SysE,err] = validatespinsys(SysE);
  error(err);
end

end

% sf_propagate  Time domain evolution of density matrix
%
%   [TimeArray,SignalArray] = sf_propagate(Sigma,Ham0,Det,Events,Relaxation,Vary,Runs)
%   [TimeArray,SignalArray,FinalStates,StateTrajectories,Events,EventTimes] = sf_propagate(...)
%
%   Propagates a density matrix through a sequence of events, for all
%   points of the indirect dimensions (full-space engine of saffron).
%
%   The result is the weighted sum of propagation runs. Each run uses some
%   of the settings of each pulse in the phase cycle (rows of its IQ and
%   PhaseCycle), adds up the states after the pulse with the weights of
%   these settings, and can select coherence pathways. The propagators are
%   computed once for all settings and shared by the runs.
%
%   Input:
%     Sigma       initial density matrix, n x n
%     Ham0        static Hamiltonian in the simulation frame (MHz), n x n
%     Det         detection structure, from sf_propagationsetup
%     Events      cell array of events, from sf_buildevents and
%                 sf_propagationsetup, with the optional fields
%       DetIntegrate  detected free evolution: true to give the integral of
%                   the signal over the event, as a single time point at its
%                   start, instead of the transient
%       vertRes     vertical resolution of the pulse lookup table, default 1024
%       rfFrame     RF pulses in a shifted simulation frame: eigenbasis and
%                   labels of the nuclear RF frame, from sf_rfaverage
%                   (see rfFramePropagators)
%       rfStepped   RF pulses in a shifted simulation frame: true to step
%                   the pulse with the lab-frame field instead (see
%                   rfSteppedPropagators), one value, or one per wave form
%                   of the pulse in Vary
%       rfPhases    RF pulses in a shifted simulation frame, optional: RF
%                   carrier phases (rad, column) added to the settings of
%                   the pulse. The settings are the rows of IQ for the
%                   first phase, then for the second phase, etc., as if IQ
%                   were kron(exp(1i*rfPhases),IQ) (see rfFramePropagators)
%     Relaxation  relaxation structure, [] without relaxation, with fields
%       Gamma             relaxation superoperator (1/µs), from
%                         sf_relaxationsuperoperator
%       equilibriumState  equilibrium density matrix
%       V, GammaEigen     eigenbasis of Ham0 and the relaxation superoperator
%                         in it, from sf_relaxationsuperoperator (used for
%                         events with DetIntegrate)
%     Vary        indirect dimensions, from sf_buildevents, [] if there are none
%     Runs        propagation runs, structure array with fields (cell arrays
%                 with one element per pulse, in the order of the pulses in
%                 Events, except weight)
%       rows        settings of the pulse used in the run (rows of its IQ
%                   and PhaseCycle)
%       factors     weights of these settings, column
%       Projection  logical matrix, elements of the density matrix to keep
%                   after the pulse (coherence pathway selection), [] to
%                   keep all
%       weight      weight of the signal of the run (number)
%
%   Output (nPts: number of points per indirect dimension, 1 if there are none):
%     TimeArray          time axes (µs from the start of the sequence),
%                        [nPts..., nTime]; empty without detection
%     SignalArray        signals in the detection frame, [nPts..., nDet, nTime];
%                        empty without detection
%     FinalStates        density matrices at the end of the sequence, in the
%                        detection frame, [nPts..., n, n] (weighted sum
%                        over the runs)
%     StateTrajectories  cell array over the points, each element a cell
%                        array of the density matrices stored during the
%                        events (weighted sum over the runs); empty if none
%                        are stored
%     Events             input events, with the Propagation field filled in
%     EventTimes         [start end] of each event (rows in the order of
%                        Events), in µs from the start of the sequence, for
%                        the first acquisition point

function [TimeArray, SignalArray, FinalStates, StateTrajectories, Events, EventTimes] = ...
  sf_propagate(Sigma,Ham0,Det,Events,Relaxation,Vary,Runs)

if nargin==0, help(mfilename); return; end

if nargout>6, error('Too many output arguments.'); end
if nargin~=7, error('Wrong number of input arguments!'); end

nEvents = length(Events);

nDet = numel(Det.Ops);
Ham0 = Ham0*2*pi;
eigVectors = [];  % eigenbasis of Ham0, computed when needed

% Create some variables for bookkeeping
if ~isempty(Vary)
  nDimensions = numel(Vary.Points);
  DimensionIndices = ones(1,nDimensions);
  nPoints = prod(Vary.Points);
  IndirectDimensions = num2cell(Vary.Points); % This is used to store the output in structures that correspond to the dimensions
else
  nDimensions = 0;
  nPoints = 1;
  IndirectDimensions = {1}; % If no dimensions are provided, only one acquistion point exists
  DimensionIndices = 1;
end

n = size(Sigma,2);
FinalStates = zeros(IndirectDimensions{:},n,n);

%----------------------------------------------------------------------
% Detection: the signals are computed in the simulation frame for each
% detection operator D_k split into its parts D_k^(m) of electron
% coherence order m (one row of DetArray each, normalized by Tr(D_k'*D_k)),
% and combined in the detection frame by detectionFrameSignal
%----------------------------------------------------------------------
detOrders = unique(Det.M(:)).';
nOrders = numel(detOrders);
DetArray = zeros(nDet*nOrders,n^2);
for iDet = 1:nDet
  D = full(Det.Ops{iDet});
  normD = sum(abs(D(:)).^2);
  for iOrder = 1:nOrders
    Dm = D.*(Det.M==detOrders(iOrder));
    % row r with r*Sigma(:) = trace(Dm*Sigma)/normD
    DetArray((iDet-1)*nOrders+iOrder,:) = reshape(Dm.',1,n^2)/normD;
  end
end
nDetRows = size(DetArray,1);
StateTrajectories = [];
initialSigma = Sigma;
Resonator = false;

%----------------------------------------------------------------------
% Creates the pulse list, that is needed for reordering events
%----------------------------------------------------------------------
isPulse = zeros(1,nEvents);
nPulses = 0;
for iEvent = 1 : nEvents
  switch Events{iEvent}.type
    case 'pulse'
      isPulse(iEvent) = 1;
      nPulses = nPulses + 1;
      PulsePositions(nPulses) = iEvent; %#ok<AGROW>
      % If ringing is found, resonator is set to on
      if isfield(Events{iEvent},'Ringing')
        Resonator = true;
      end
  end
end

pulseIndex = zeros(1,nEvents);  % pulse number of each pulse event
pulseIndex(isPulse==1) = 1:nPulses;

% Sum of the weights of the settings of each pulse in each run (rows: runs,
% columns: events; 1 for free evolutions)
nRuns = numel(Runs);
sumPCWeights = ones(nRuns,nEvents);
for iRun = 1 : nRuns
  for iPulse = 1 : nPulses
    sumPCWeights(iRun,PulsePositions(iPulse)) = sum(Runs(iRun).factors{iPulse});
  end
end

% Initial event lengths, the indirect dimensions are applied to these
InitialEventLengths = zeros(1,nEvents);
for iEvent = 1 : nEvents
  InitialEventLengths(iEvent) = Events{iEvent}.t(end);
end

% Without indirect dimensions, the delay after a pulse is shortened by the
% (rounded) duration of the ringing of that pulse. sf_buildevents has checked
% that the delays are long enough.
if nDimensions==0 && Resonator
  for iEvent = 1 : nEvents-1
    if strcmp(Events{iEvent}.type,'pulse')
      DecimalRound = 10;
      Ringing = round(Events{iEvent}.Ringing*(10^DecimalRound))/(10^DecimalRound);
      Events{iEvent+1}.t = Events{iEvent+1}.t - Ringing;
    end
  end
end

%----------------------------------------------------------------------
% Loop over number of Points = Product of the Points in each
% Dimension
%----------------------------------------------------------------------
for iPoints = 1 : nPoints

  %--------------------------------------------------------------------
  % Set the pulse shapes and event lengths of the current acquisition
  % point
  %--------------------------------------------------------------------
  if ~isempty(Vary)
    % Apply the increments of the delays for the current acquisition
    EventLengths = InitialEventLengths;
    for iDimension = 1 : nDimensions
      if any(any(Vary.IncrementationTable{iDimension}))
        ModifiedEvents = find(Vary.IncrementationTable{iDimension}(:,DimensionIndices(iDimension)));
        for i = 1 : length(ModifiedEvents)
          EventLengths(ModifiedEvents(i)) = EventLengths(ModifiedEvents(i)) + Vary.IncrementationTable{iDimension}(ModifiedEvents(i),DimensionIndices(iDimension));
        end
      end
    end
    
    % Load the pulse shapes corresponding to the current acquisition
    % point (their propagators are updated below if the shape changed)
    for iPulse = 1 : nPulses
      if ~isempty(Vary.Pulses{iPulse})
        iEvent = PulsePositions(iPulse);
        Events{iEvent}.IQ = LoadfromArray(Vary.Pulses{iPulse}.IQs,DimensionIndices);
        Events{iEvent}.t = LoadfromArray(Vary.Pulses{iPulse}.ts,DimensionIndices);
        if isfield(Vary.Pulses{iPulse},'FrameOffsets')
          Events{iEvent}.FrameOffset = LoadfromArray(Vary.Pulses{iPulse}.FrameOffsets,DimensionIndices);
        end
        if isfield(Vary.Pulses{iPulse},'FrameFreqs')
          Events{iEvent}.FrameFreq = LoadfromArray(Vary.Pulses{iPulse}.FrameFreqs,DimensionIndices);
          Events{iEvent}.FrameBand = LoadfromArray(Vary.Pulses{iPulse}.FrameBands,DimensionIndices);
        end
        if isfield(Vary.Pulses{iPulse},'TimeSteps')
          % RF pulses: the time step depends on the RF frequency of this point
          Events{iEvent}.TimeStep = LoadfromArray(Vary.Pulses{iPulse}.TimeSteps,DimensionIndices);
        end
        EventLengths(iEvent) = Events{iEvent}.t(end);
      end
    end
    
    % Reorder events and get new event lengths
    [Sequence, NewEventLengths] = sf_reorder_events(EventLengths,isPulse);
    
    % Write new event durations of free evolution events to the event
    % structure
    for iEvent = 1 : nEvents
      NewPosition = find(Sequence == iEvent);
      if strcmp(Events{iEvent}.type,'free evolution') && NewEventLengths(NewPosition) ~= Events{iEvent}.t
        Events{iEvent}.t = NewEventLengths(NewPosition);
        Events{iEvent}.Propagation = [];
      end
    end
    
  else
    % If no Vary Structure is provided, events are processed linearly
    Sequence = 1 : nEvents;
  end
  
  % Start times of all events, from the start of the sequence
  tStart = eventStartTimes(Events,Sequence);
  if iPoints==1
    EventTimes = tStart(:) + [zeros(nEvents,1) cellfun(@(E)E.t(end),Events(:))];
  end

  %--------------------------------------------------------------------
  % Update the propagators of the pulses (free evolution propagators are
  % built during propagation)
  %--------------------------------------------------------------------
  % Each pulse gets the carrier phase at its start time (phase-continuous
  % carrier). Each step from t(k) to t(k+1) uses the field at its middle:
  % the two samples, moved by half a step at the center frequency of the
  % pulse (mean phase advance per step), are averaged.
  for iEvent = find(isPulse)
    if isfield(Events{iEvent},'Ideal') && Events{iEvent}.Ideal
      Events{iEvent}.Propagation = idealPulsePropagators(Events{iEvent},tStart(iEvent),Relaxation);
      continue
    end
    rfEnvelope = isfield(Events{iEvent},'FrameFreq') && ~isempty(Events{iEvent}.FrameFreq);
    if rfEnvelope && ~isfield(Events{iEvent},'rfFrame')
      error(['The RF pulse at position %d has an envelope for the nuclear RF frame ' ...
        '(shifted simulation frame), but no rfFrame (set up by sf_rfaverage).'],iEvent);
    end
    startPhase = 2*pi*Events{iEvent}.FrameOffset*1e3*tStart(iEvent);
    if rfEnvelope
      IQ = Events{iEvent}.IQ;  % start phase applied by rfFramePropagators
    else
      IQ = Events{iEvent}.IQ*exp(1i*startPhase);
    end
    if size(IQ,2)<2
      error('Pulse %d is shorter than the integration time step (Opt.IntTimeStep).',find(PulsePositions==iEvent));
    end
    halfStepPhaseRot = exp(1i*angle(sum(conj(IQ(:,1:end-1)).*IQ(:,2:end),'all'))/2);
    IQ = (IQ(:,1:end-1)*halfStepPhaseRot + IQ(:,2:end)*conj(halfStepPhaseRot))/2;
    if rfEnvelope
      % RF pulse in a shifted simulation frame: IQ is the envelope relative
      % to exp(2i*pi*FrameFreq*t). The field is taken relative to the start
      % of the pulse, and the start time enters as a phase of the whole
      % pulse: the carrier phase plus the frame phase at the start.
      startPhase = startPhase + 2*pi*Events{iEvent}.FrameFreq*tStart(iEvent);
      stepped = isfield(Events{iEvent},'rfStepped') && ...
        LoadfromArray(Events{iEvent}.rfStepped,DimensionIndices);  % per point (see sf_rfaverage)
      if stepped
        % stepped with the lab-frame field, without the rotating-wave
        % approximation, with a copy of the wave form for each RF carrier
        % phase (the counter-rotating field is not rotated by the phase)
        if isfield(Events{iEvent},'rfPhases')
          IQ = kron(exp(1i*Events{iEvent}.rfPhases(:)),IQ);
        end
        Events{iEvent}.Propagation = rfSteppedPropagators(Events{iEvent},IQ,startPhase,Ham0,Relaxation);
      else
        % nuclear RF frame: the lab-frame field at the middle of each step
        % is the envelope times the frame phase there
        t = Events{iEvent}.t;
        tMid = (t(1:end-1)+t(2:end))/2;
        IQ = IQ.*exp(2i*pi*Events{iEvent}.FrameFreq*tMid);
        Events{iEvent}.Propagation = rfFramePropagators(Events{iEvent},IQ,startPhase);
      end
    else
      Events{iEvent}.Propagation = pulsePropagators(Events{iEvent},IQ,Ham0,Relaxation);
    end
  end
  
  % Get the data points in all dimensions of the current acquistion,
  % will be used to store the output at the correct position in the
  % multidimensional arrays
  AcquisitionIndex = num2cell(DimensionIndices);

  %--------------------------------------------------------------------
  % Loop over the propagation runs, which share the propagators
  %--------------------------------------------------------------------
  SignalSum = 0;
  SigmaSum = 0;
  StateTrajectoriesSum = [];
  for iRun = 1 : nRuns
    sumPCWeight = sumPCWeights(iRun,:);

    % Weight of the recovery toward equilibrium (SigmaOffset) in the
    % relaxation steps of each event. By linearity, each phase cycle step is
    % a separate experiment, and the weighted sum of their steps
    % L*sigma + SigmaOffset weights SigmaOffset with the sum of the cycle
    % weights. So the weight is the product of the summed weights of the
    % phase cycles of all earlier pulses.
    recoveryWeight = ones(1,nEvents);
    recoveryWeight(Sequence) = cumprod([1 sumPCWeight(Sequence(1:end-1))]);

    % Weight of the signal detected during each event. The signal before a
    % pulse is the same in all steps of the phase cycle of that pulse, so the
    % steps add up to the signal times the sum of their weights. So the
    % weight is the product of the summed weights of the phase cycles of all
    % later pulses (the signal during a pulse includes its own cycle).
    detectionWeight = ones(1,nEvents);
    detectionWeight(Sequence) = fliplr(cumprod([1 fliplr(sumPCWeight(Sequence(2:end)))]));

    Sigma = initialSigma;

    % bookkeping to keep track of when the first event is detected and
    % what should be stored, needed for proper arrangment of the output
    % later
    firstDetection = true;
    firstDensityMatrix = true;
    CurrentStateTrajectories = [];
    startTrace = 2;

    %------------------------------------------------------------------
    % Loop over events
    %------------------------------------------------------------------
    for iEvent = Sequence
    
      currentEvent = Events{iEvent};
    
      %------------------------------------------------------------------
      % This computes the normalization values for the detection as well
      % as the first expectation value and the stores the state at the
      % beginning of this event in form of a density matrix if requested
      %------------------------------------------------------------------
      integrateSignal = currentEvent.Detection && ...
        isfield(currentEvent,'DetIntegrate') && currentEvent.DetIntegrate;
      sampleSignal = currentEvent.Detection && ~integrateSignal;
      if integrateSignal
        %----------------------------------------------------------------
        % Integral of the signal over the event, from the state at its
        % start. The state is propagated over the event in one step.
        %----------------------------------------------------------------
        tvector = [0 currentEvent.t];
        currentEvent.TimeStep = currentEvent.t;
        if ~isfield(currentEvent.Propagation,'IntArray')
          Relaxation_ = [];
          if currentEvent.Relaxation, Relaxation_ = Relaxation; end
          [IntArray,IntOffset] = detectionOperator(DetArray,repmat(detOrders,1,nDet),...
            Det.FrameOffset*1e3,Ham0/(2*pi),currentEvent.t,Relaxation_);
          Events{iEvent}.Propagation.IntArray = IntArray;
          Events{iEvent}.Propagation.IntOffset = IntOffset;
        else
          IntArray = currentEvent.Propagation.IntArray;
          IntOffset = currentEvent.Propagation.IntOffset;
        end
        currentSignal = IntArray*Sigma(:) + recoveryWeight(iEvent)*IntOffset;

      elseif sampleSignal
        switch currentEvent.type
          case 'pulse'
            tvector = currentEvent.t;
          case 'free evolution'
            tvector = detectionTimes(currentEvent);
            if numel(tvector)>1
              currentEvent.TimeStep = tvector(2)-tvector(1);
            end
        end
        currentSignal = zeros(nDetRows,numel(tvector));
        currentSignal(:,1) = DetArray*Sigma(:);
      
      else
        switch currentEvent.type
          case 'pulse'
            tvector = currentEvent.t;
          case 'free evolution'
            tvector = [0 currentEvent.t];
            currentEvent.TimeStep = currentEvent.t;
        end
      
        currentSignal = [];
      end
    
      if currentEvent.StateTrajectories
        if sampleSignal
          DensityMatrices  =cell(1,length(currentEvent.t));
        else
          DensityMatrices = cell(1,2);
        end
        DensityMatrices{1} = Sigma;
      else
        DensityMatrices = [];
      end
      %------------------------------------------------------------------
    
      switch currentEvent.type
        case 'pulse'
          %--------------------------------------------------------------
          % The time points of the pulse are the boundaries of the
          % propagation steps: the first point is the state before the
          % pulse, the last one the state at the end of the pulse.
          %--------------------------------------------------------------
          tvector = currentEvent.t;
        
          % Settings of this pulse in this run (rows of its propagators),
          % and their weights
          iPulse = pulseIndex(iEvent);
          pcRows = Runs(iRun).rows{iPulse};
          pcFactors = Runs(iRun).factors{iPulse};
          nPhaseSteps = numel(pcRows);

          %--------------------------------------------------------------
          % Phase cycle of this pulse: the states after the settings are
          % added up with their weights
          %--------------------------------------------------------------
          cycled = nPhaseSteps>1 || pcFactors~=1;
          if cycled
            stateBeforePC = Sigma;
            SigmaPC = zeros(size(Sigma));
            PCSignal = 0;
          end
        
          %--------------------------------------------------------------
          % Propagation Starts Here, and loops over all steps of the
          % phase cycle
          %--------------------------------------------------------------
          for iStep = 1 : nPhaseSteps
            iPhaseStep = pcRows(iStep);

            if ~currentEvent.Relaxation
              nSteps = size(currentEvent.Propagation.Utotal,2);
            else
              nSteps = size(currentEvent.Propagation.Ltotal,2);
              SigmaVector = reshape(Sigma,n*n,1);
              if ~isempty(currentEvent.Propagation.PhaseTotal)
                phaseFactors = currentEvent.Propagation.PhaseTotal{iPhaseStep};
              end
            end
          
            %------------------------------------------------------------
            % Loop over the number of necessary propagation steps (1 if
            % detection during the pulse is not requested
            %------------------------------------------------------------
            for iWavePoint = 1 : nSteps
              if ~currentEvent.Relaxation
                U = currentEvent.Propagation.Utotal{iPhaseStep,iWavePoint};
                Sigma = U*Sigma*U';
              elseif currentEvent.Relaxation
                L = currentEvent.Propagation.Ltotal{iPhaseStep,iWavePoint};
                SigmaOffset = currentEvent.Propagation.SigmaOffsetTotal{iPhaseStep,iWavePoint};
                if isempty(currentEvent.Propagation.PhaseTotal)
                  SigmaVector = L*SigmaVector + recoveryWeight(iEvent)*SigmaOffset;
                else
                  % table Liouvillian rotated about the electron Sz (see pulsePropagators)
                  % phase factors d(i)*conj(d(j)) of the vectorized state
                  d = phaseFactors(:,iWavePoint);
                  p = d.*d';
                  p = p(:);
                  SigmaVector = p.*(L*(conj(p).*SigmaVector) + recoveryWeight(iEvent)*SigmaOffset);
                end
              
                Sigma = reshape(SigmaVector,n,n);
              end
            
              %----------------------------------------------------------
              % Store expectation values and density matrix if requested
              %----------------------------------------------------------
              if currentEvent.Detection
                currentSignal(:,iWavePoint+1) = DetArray*Sigma(:);
              end
            
              if currentEvent.StateTrajectories
                DensityMatrices{iWavePoint+1} = Sigma;
              end
              %----------------------------------------------------------
            end
          
            %------------------------------------------------------------
            % Combine results from current phase cycle step with previous ones
            %------------------------------------------------------------
            if cycled
              PCweight = pcFactors(iStep);
              SigmaPC = SigmaPC + PCweight*Sigma;
              if currentEvent.Detection
                PCSignal = PCSignal + PCweight*currentSignal;
              end
              if iStep ~= nPhaseSteps
                Sigma = stateBeforePC;
              end
            end
            %------------------------------------------------------------
          
          end
        
          %--------------------------------------------------------------
          % If phase cycling was requested, the results from combining
          % the individual signals and density matrices are used to
          % overwrite Sigma and currentSignal
          %--------------------------------------------------------------
          if cycled
            Sigma = SigmaPC;
            if currentEvent.Detection
              currentSignal = PCSignal;
            end
          end

          % Coherence pathway selection (Exp.Pathways): keep only the
          % elements of the selected electron coherence order
          if ~isempty(Runs(iRun).Projection{iPulse})
            Sigma(~Runs(iRun).Projection{iPulse}) = 0;
          end
          %--------------------------------------------------------------
        
        case 'free evolution'
          if sampleSignal && ~currentEvent.Relaxation && ~currentEvent.StateTrajectories
            %--------------------------------------------------------------
            % Evolution in the eigenbasis of Ham0, for all detected time
            % points at once: element (k,l) of the state in the eigenbasis
            % evolves with exp(-1i*(E(k)-E(l))*t)
            %--------------------------------------------------------------
            if isempty(eigVectors)
              [eigVectors,E] = eig(full(Ham0+Ham0')/2,'vector');
              eigOmega = E-E.';
              eigOmega = eigOmega(:);
            end
            V = eigVectors;
            SigmaEig = V'*Sigma*V;
            % detection operators in the eigenbasis, using
            % sum(R.*Sigma) = sum((V.'*R*conj(V)).*SigmaEig)
            Coeff = zeros(nDetRows,n^2);
            for iRow = 1:nDetRows
              R = V.'*reshape(DetArray(iRow,:),n,n)*conj(V);
              Coeff(iRow,:) = R(:).'.*SigmaEig(:).';
            end
            chunkSize = max(1,floor(2^22/n^2));
            for k0 = 2:chunkSize:numel(tvector)
              k = k0:min(k0+chunkSize-1,numel(tvector));
              currentSignal(:,k) = Coeff*exp(-1i*eigOmega*tvector(k));
            end
            Sigma = V*(SigmaEig.*reshape(exp(-1i*eigOmega*tvector(end)),n,n))*V';

          else
            %--------------------------------------------------------------
            % Loads or computes the Propagator/Liouvillian if necessary
            %--------------------------------------------------------------
            if ~currentEvent.Relaxation
              if isfield(currentEvent.Propagation,'Utotal')
                U = currentEvent.Propagation.Utotal;
              else
                U = Propagator(Ham0,currentEvent.TimeStep);
                Events{iEvent}.Propagation.Utotal = U;
              end
            elseif currentEvent.Relaxation
              n = size(Sigma,1);
              SigmaVector = reshape(Sigma,n*n,1);
              if isfield(currentEvent.Propagation,'Ltotal')
                L = currentEvent.Propagation.Ltotal;
                SigmaOffset = currentEvent.Propagation.SigmaOffsetTotal;
              else
                Gamma = Relaxation.Gamma;
                equilibriumState = reshape(Relaxation.equilibriumState,n*n,1);
                [L, SigmaOffset] = Liouvillian(Ham0,Gamma,equilibriumState,currentEvent.TimeStep);
                Events{iEvent}.Propagation.Ltotal = L;
                Events{iEvent}.Propagation.SigmaOffsetTotal = SigmaOffset;
              end
              SigmaOffset = recoveryWeight(iEvent)*SigmaOffset;
            end
            %--------------------------------------------------------------

            %--------------------------------------------------------------
            % Loops over the time axis for propagation
            %--------------------------------------------------------------
            for itvector=2:length(tvector)
              if ~currentEvent.Relaxation
                Sigma = U*Sigma*U';
              elseif currentEvent.Relaxation
                SigmaVector = L*SigmaVector + SigmaOffset;
                Sigma = reshape(SigmaVector,n,n);
              end

              %------------------------------------------------------------
              % Stores expectation values and denisty matrices if requested
              %------------------------------------------------------------
              if sampleSignal
                currentSignal(:,itvector) = DetArray*Sigma(:);
              end

              if currentEvent.StateTrajectories
                DensityMatrices{itvector} = Sigma;
              end
              %------------------------------------------------------------
            end
          end
      end
    
      %------------------------------------------------------------------
      % This combines the signals and time axes from all detected events
      % and prepares the output
      %------------------------------------------------------------------
      if ~isempty(currentSignal)
        tSignal = tvector;
        if integrateSignal, tSignal = 0; end  % single point
        currentSignal = detectionWeight(iEvent)*detectionFrameSignal(currentSignal,tSignal+tStart(iEvent),Det,detOrders);
        if firstDetection
          Signal = [];
          t = [];
          % store first point of the first signal
          Signal(:,1) = currentSignal(:,1);
          t(1,1) = tStart(iEvent);
        
          % now add all the others timepoints
          nSignal = size(currentSignal,2);
          endTrace = startTrace+nSignal-2;
          Signal(:,startTrace:endTrace) = currentSignal(:,2:end);
          t(1,startTrace:endTrace) = tSignal(2:end)+tStart(iEvent);
          startTrace = endTrace+1;
          firstDetection = false;
        
        else
          % adding other signals. this slightly confusing index is
          % necessary in order to avoid double counting the last point of
          % the previously detected event and the first point of the
          % current signal
          nSignal = size(currentSignal,2);
          endTrace = startTrace+nSignal-2;
          Signal(:,startTrace:endTrace) = currentSignal(:,2:end);
          t(1,startTrace:endTrace) = tSignal(2:end)+tStart(iEvent);
          startTrace = endTrace+1;
        end
      end
    
      % If StateTrajectories are required, they are stored in a temporary
      % cell array, which will later be stored to the output
      if currentEvent.StateTrajectories
        % Density matrices in the detection frame: an event stores either
        % all its time points or only its start and end
        if numel(DensityMatrices)==numel(tvector)
          tStates = tvector + tStart(iEvent);
        else
          tStates = [0 tvector(end)] + tStart(iEvent);
        end
        for iCell = 1 : length(DensityMatrices)
          DensityMatrices{iCell} = detectionFrameState(DensityMatrices{iCell},tStates(iCell),Det);
        end
        if firstDensityMatrix
          for iCell = 1 : length(DensityMatrices)
            CurrentStateTrajectories{iCell} = DensityMatrices{iCell}; %#ok<AGROW>
          end
          firstDensityMatrix = false;
          counter = length(DensityMatrices);
        else
          if currentEvent.Detection || iEvent == Sequence(end)
            iStart = counter;
            nElements = length(DensityMatrices);
            for iDensity = 2 : nElements
              CurrentStateTrajectories{iStart+iDensity-1} = DensityMatrices{iDensity}; %#ok<AGROW>
            end
            counter = counter + length(DensityMatrices) - 1;
          end
        end
      end
      %------------------------------------------------------------------
    
    end

    % Add up the runs with their weights
    runWeight = Runs(iRun).weight;
    if ~firstDetection
      SignalSum = SignalSum + runWeight*Signal;
    end
    SigmaSum = SigmaSum + runWeight*Sigma;
    if ~isempty(CurrentStateTrajectories)
      if isempty(StateTrajectoriesSum)
        StateTrajectoriesSum = cellfun(@(S)runWeight*S,CurrentStateTrajectories,'UniformOutput',false);
      else
        StateTrajectoriesSum = cellfun(@(S0,S)S0+runWeight*S,StateTrajectoriesSum,CurrentStateTrajectories,'UniformOutput',false);
      end
    end
  end
  Signal = SignalSum;
  Sigma = SigmaSum;
  CurrentStateTrajectories = StateTrajectoriesSum;
  
  %--------------------------------------------------------------------
  % Store the time trace in a numeric array that contains all the time
  % traces according to the Vary structure
  %--------------------------------------------------------------------

  if ~firstDetection
    % If the current acquisition was the first, the arrays must first
    % be created
    if iPoints ==1
      SignalSize = size(Signal);
      % Create an empty array for storage of all the signals
      SignalArray = zeros(IndirectDimensions{:},SignalSize(1),SignalSize(2));
      % Create an empty array for storage of all the time axes
      TimeArray = zeros(IndirectDimensions{:},SignalSize(2));
    end

    if length(t) > 1 && size(TimeArray,ndims(TimeArray)) ~= length(t)
      % The trace of the current acquisition point has a different
      % length than the traces before, e.g. because a detected event is
      % incremented along an indirect dimension. The number of points can
      % also change if the total detected time stays the same, since event
      % lengths are rounded to the time step, e.g. with dt = 0.2 µs:
      % 1st Acquisition: tau1 = 0.5 µs, tau2 = 0.5 µs, dt = 0.2 µs
      %                  total detection time = 0.5 + 0.5 = 1 µs
      %                  total number of data points = 2 + 2 = 4
      % 2nd Acquisition: tau1 = 0.4 µs, tau2 = 0.6 µs, dt = 0.2 µs
      %                  total detection time = 0.4 + 0.6 = 1 µs
      %                  total number of data points = 2 + 3 = 5
      % This is not supported: stop here, before the remaining points are
      % propagated.
      error(['saffron does not support detected events whose length changes along an ' ...
        'indirect dimension. Run one simulation per point instead, e.g. with ' ...
        'Exp.DetWindow = ''sequence'', and collect the transients.']);
    end

    % Store the signal and its time axis at the current position
    % (AcquisitionIndex) in the arrays
    TimeArray(AcquisitionIndex{:},:) = t;
    SignalArray(AcquisitionIndex{:},:,:) = Signal;
  end
  
  % Store the final state (in the detection frame) at its correct position
  tEnd = tStart(Sequence(end)) + Events{Sequence(end)}.t(end);
  FinalStates(AcquisitionIndex{:},:,:) = detectionFrameState(Sigma,tEnd,Det);
  
  % Store the cell array with state tractories (if any) of the current
  % acquisition point in its correct position in the output cellarray
  if ~isempty(CurrentStateTrajectories)
    StateTrajectories{AcquisitionIndex{:}} = CurrentStateTrajectories; %#ok<AGROW>
  end
  %--------------------------------------------------------------------
  % Incremeant the index for the Vary structure by 1
  %-------------------- ------------------------------------------------
  
  if ~isempty(Vary)
    for d = nDimensions:-1:1
      if DimensionIndices(d)<Vary.Points(d)
        DimensionIndices(d) = DimensionIndices(d)+1;
        break;
      else
        DimensionIndices(d) = 1;
      end
    end
  end
  
  %--------------------------------------------------------------------
end

%----------------------------------------------------------------------
% If detection was switched off during all events, the output for the
% time axis and signal is empty
%----------------------------------------------------------------------
if firstDetection
  SignalArray = [];
  TimeArray = [];
end
end


% eventStartTimes  Start times of all events
%
%   tStart = eventStartTimes(Events,Sequence)
%
%   Input:
%     Events    cell array of events; a pulse lasts until the last point of
%               its time axis
%     Sequence  event indices, in temporal order
%
%   Output:
%     tStart    start time of each event, in µs from the start of the
%               sequence, in the order of Events
function tStart = eventStartTimes(Events,Sequence)
tStart = zeros(1,numel(Events));
t = 0;
for iEvent = Sequence
  tStart(iEvent) = t;
  t = t + Events{iEvent}.t(end);
end
end


% detectionFrameSignal  Signals in the detection frame
%
%   signal = detectionFrameSignal(rows,t,Det,detOrders)
%
%   Computes
%     signal_k(t) = sum_m exp(-1i*m*(theta(t)+phi_k)) * row_{k,m}(t)
%   with theta(t) = 2*pi*(DetFreq-SimFreq)*t and the detection phase phi_k.
%
%   Input:
%     rows       rows of DetArray*Sigma(:) in the simulation frame: for each
%                detection operator k, one row per electron coherence order
%                m, one column per time point
%     t          time points (µs from the start of the sequence)
%     Det        detection structure; uses FrameOffset, Phase
%     detOrders  electron coherence orders m of the rows
%
%   Output:
%     signal     signals, one row per detection operator, one column per
%                time point
function signal = detectionFrameSignal(rows,t,Det,detOrders)
nOrders = numel(detOrders);
nDet = size(rows,1)/nOrders;
theta = 2*pi*Det.FrameOffset*1e3*t(:).';  % GHz*µs -> rad
signal = zeros(nDet,numel(t));
for iDet = 1:nDet
  iRows = (iDet-1)*nOrders + (1:nOrders);
  signal(iDet,:) = sum(exp(-1i*detOrders(:)*(theta+Det.Phase(iDet))).*rows(iRows,:),1);
end
end


% detectionFrameState  Transform a density matrix to the detection frame
%
%   Sigma = detectionFrameState(Sigma,t,Det)
%
%   Input:
%     Sigma  density matrix in the simulation frame
%     t      time (µs from the start of the sequence)
%     Det    detection structure; uses FrameOffset, M
%
%   Output:
%     Sigma  density matrix in the detection frame
function Sigma = detectionFrameState(Sigma,t,Det)
Sigma = Sigma.*exp(2i*pi*Det.FrameOffset*1e3*t*Det.M);
end


% detectionOperator  Detection operators for echo integration
%
%   [IntArray,IntOffset] = detectionOperator(DetArray,detOrders,detOffset,Ham,T,Relaxation)
%
%   Gives the operators that yield, from the state at the start of the
%   detection window, the integral of the signal over the window (length T).
%   In the eigenbasis of the Hamiltonian, with the energies E, the element
%   (k,l) of the density matrix evolves with exp(z*t), where
%
%     z = -2i*pi*(E(k)-E(l)+m*detOffset) - decayRate(k,l)
%
%   for the part of a detection operator with electron coherence order m,
%   with the detection frame and relaxation, so the integral multiplies the
%   element of the operator by (exp(z*T)-1)/z (sf_expintegral). This is exact.
%   The subspace engine does the same (detectionOperator in
%   sf_engine_subspace), only for S+.
%
%   Relaxation adds two things that the subspace engine does not have:
%   - The populations p of the eigenstates relax together, with the rate
%     matrix K: dp/dt = K*(p-pEq). The integral of expm((K-2i*pi*m*detOffset)*t)
%     takes the place of the integral of exp(z*t).
%   - The state recovers toward the equilibrium state. It is the sum of a
%     stationary state sigmaS and of the deviation from it, which evolves as
%     given above. sigmaS is the equilibrium state for populations. For a
%     coherence, it is reduced by its precession, to
%     decayRate/(decayRate+2i*pi*(E(k)-E(l))) times the equilibrium value.
%
%   Input:
%     DetArray    detection operators in the simulation frame, one per row:
%                 the signal is DetArray*Sigma(:)
%     detOrders   electron coherence order m of each row
%     detOffset   frequency of the detection frame in the simulation frame (MHz)
%     Ham         Hamiltonian in the simulation frame (MHz)
%     T           length of the detection window (µs)
%     Relaxation  relaxation structure, see sf_propagate; [] without
%                 relaxation
%
%   Output:
%     IntArray    integrated detection operators (µs), same layout as DetArray
%     IntOffset   integrated signal from the recovery toward equilibrium,
%                 column with one element per row of DetArray (0 without
%                 relaxation). The integral of the signal is
%                 IntArray*Sigma(:) + IntOffset.
function [IntArray,IntOffset] = detectionOperator(DetArray,detOrders,detOffset,Ham,T,Relaxation)

n = size(Ham,1);
relaxation = ~isempty(Relaxation);
if relaxation
  V = Relaxation.V;
  E = real(diag(V'*Ham*V));
  idxPop = 1:n+1:n^2;  % populations
  K = -Relaxation.GammaEigen(idxPop,idxPop);
  decayRate = reshape(diag(Relaxation.GammaEigen),n,n);  % coherences

  % stationary state (without decay, there is no recovery)
  sigmaS = V'*Relaxation.equilibriumState*V;
  recovery = decayRate./(decayRate + 2i*pi*(E-E.'));
  recovery(decayRate==0) = 0;
  recovery(idxPop) = 1;
  sigmaS = recovery.*sigmaS;
else
  [V,E] = eig(full(Ham+Ham')/2,'vector');
  decayRate = 0;
end

IntArray = zeros(size(DetArray));
IntOffset = zeros(size(DetArray,1),1);
for iRow = 1:size(DetArray,1)
  if ~any(DetArray(iRow,:)), continue; end
  m = detOrders(iRow);

  % detection operator in the eigenbasis, using
  % sum(R.*Sigma) = sum((V.'*R*conj(V)).*SigmaEig)
  D = V.'*reshape(DetArray(iRow,:),n,n)*conj(V);

  z = -2i*pi*(E - E.' + m*detOffset) - decayRate;
  Dint = D.*sf_expintegral(z,T);

  if relaxation
    % populations: the upper right block of the exponential of the augmented
    % matrix is the integral of expm(Km*t) from 0 to T, also for singular Km
    Km = K - 2i*pi*m*detOffset*eye(n);
    expA = expm([Km eye(n); zeros(n,2*n)]*T);
    Dint(idxPop) = D(idxPop)*expA(1:n,n+1:end);

    % signal of the stationary state minus the part of it in Dint
    IntOffset(iRow) = sum(D.*sigmaS,'all')*sf_expintegral(-2i*pi*m*detOffset,T) ...
      - sum(Dint.*sigmaS,'all');
  end

  IntArray(iRow,:) = reshape(conj(V)*Dint*V.',1,n^2);  % back from the eigenbasis
end
end


% detectionTimes  Detected time points of a free evolution event
%
%   t = detectionTimes(Event)
%
%   Input:
%     Event  free evolution event; uses t (length, in µs), DetTimeStep
%
%   Output:
%     t      time points (µs) counted from the start of the event, evenly
%            spaced from 0 to Event.t, with steps of Event.DetTimeStep, or
%            slightly shorter steps if the event length is not a multiple
%            of it
function t = detectionTimes(Event)
if Event.t==0
  t = 0;
  return
end
nSteps = ceil(Event.t/Event.DetTimeStep-1e-9);
t = (0:nSteps)*(Event.t/nSteps);
t(end) = Event.t;
end


% pulsePropagators  Propagators of a pulse event for each phase cycle step
%
%   Prop = pulsePropagators(Event,IQ,Ham0,Relaxation)
%
%   Computes the propagators (or Liouville-space propagators, with
%   relaxation): one per time step, or, for a pulse without detection and
%   relaxation, their product. The propagators are only rebuilt if IQ
%   changed. The lookup table of propagators holds only the entries for the
%   amplitudes that occurred in the wave forms so far (other entries are
%   empty), and is only reset if its amplitudes changed.
%
%   Input:
%     Event       pulse event; uses Propagation (results of an earlier
%                 call), TimeStep, xOp, yOp, CoherenceOrder,
%                 Relaxation, Detection, vertRes, and MaxWave (amplitude
%                 scale of the lookup table, optional; default max(abs(IQ)))
%     IQ          field of each time step in the simulation frame (MHz; rows:
%                 phase cycle steps, columns: time steps), i.e. one value
%                 fewer per row than the time points in Event.t
%     Ham0        static Hamiltonian in the simulation frame (rad/µs)
%     Relaxation  relaxation structure; uses Gamma, equilibriumState
%
%   Output:
%     Prop        structure with the fields
%       Utotal             propagators, cell array with one row per phase
%                          cycle step and one column per time step (one
%                          column for the product), without relaxation
%       Ltotal, SigmaOffsetTotal  Liouville-space propagators and offsets,
%                          same layout as Utotal, with relaxation
%       PhaseTotal         rotations about the total electron Sz, one cell
%                          per phase cycle step, with relaxation; empty if
%                          not used
%       IQ, TimeStep       IQ and time step of these propagators
%       UTable or LTable, SigmaOffsetTable, amplitudes, tableTimeStep
%                          lookup table over the amplitudes (if used)
function Prop = pulsePropagators(Event,IQ,Ham0,Relaxation)
Prop = Event.Propagation;
if isfield(Prop,'IQ') && isequal(Prop.IQ,IQ) && Prop.TimeStep==Event.TimeStep
  return
end

nPhaseSteps = size(IQ,1);

%------------------------------------------------------------
% convert the IQ wave form into a binary form, so that it
% is possible to use a propagator look up table
%------------------------------------------------------------
% The amplitude scale does not depend on the phase of the pulse, so that
% the lookup table can be reused for different start times. It can be
% given in the event, so that pulses computed in pieces share one table.
if isfield(Event,'MaxWave') && ~isempty(Event.MaxWave)
  MaxWave = Event.MaxWave;
else
  MaxWave = max(abs(IQ(:)));
end
if MaxWave==0
  MaxWave = 1;  % no field (e.g. Flip = 0): only amplitude 0 is used
end

if isfield(Event,'vertRes')
  % undocumented feature, you can provide your pulses with
  % their own vertical resolution e.g. for a rectangular
  % pulse it would suffice to have a vertRes of 3 (-1,0,1)
  if mod(Event.vertRes,2)
    vertRes = Event.vertRes+1;
  else
    vertRes = Event.vertRes;
  end
else
  vertRes = 1024;
end

% The pulse Hamiltonian is Re(IQ)*xOp + Im(IQ)*yOp (see sf_propagationsetup),
% with a single operator if yOp is empty. There are three cases:
% - single operator: lookup table over Re(IQ), digitized in [-1 1]*MaxWave
% - rotated: in a shifted frame, the Hamiltonian is |IQ|*xOp rotated about
%   the total electron Sz by angle(IQ), and this rotation commutes with
%   Ham0. The propagator is obtained from a lookup table over |IQ|,
%   digitized in [0 1]*MaxWave, by multiplying its elements with
%   exp(-1i*angle(IQ)*M), M being the electron coherence order. With
%   relaxation, this requires that relaxation conserves the electron
%   coherence order and that the equilibrium state has no electron
%   coherences. Then the rotation is applied to the state during
%   propagation (PhaseTotal), and the table Liouvillians are not copied.
% - otherwise: propagator for each time step
twoOperators = ~isempty(Event.yOp);
rotated = twoOperators && ~isempty(Event.CoherenceOrder);

if Event.Relaxation % Set up for Liouville space simulations
  n = size(Ham0,1);
  Gamma = Relaxation.Gamma;
  equilibriumState = reshape(Relaxation.equilibriumState,n*n,1);
  if rotated
    Mvec = Event.CoherenceOrder(:);
    changesOrder = Mvec~=Mvec.';
    rotated = norm(Gamma(changesOrder)) <= 1e-10*norm(Gamma,'fro') && ...
      norm(equilibriumState(Mvec~=0)) <= 1e-10*norm(equilibriumState);
  end
end

% RF pulses in the nuclear RF frame (see rfFramePropagators) need the
% rotated form
frameAdvance = isfield(Event,'frameAdvance');
if frameAdvance && ~rotated
  error(['RF pulses in a shifted simulation frame need an equilibrium state ' ...
    'without nuclear coherences (Sys.eqState). Use Opt.SimFreq = 0 to simulate ' ...
    'in the lab frame.']);
end

if rotated
  amplitudes = 2*pi*MaxWave/vertRes*(0:vertRes);
  tableIndex = round(vertRes*abs(IQ)/MaxWave)+1;
  phase = angle(IQ);
elseif ~twoOperators
  % The factor 2 is due to the digitization of the wave
  amplitudes = 2*2*pi*MaxWave/vertRes*((0:vertRes)-vertRes/2);
  tableIndex = round(vertRes*(real(IQ)/MaxWave+1)/2)+1;
else
  realIQ = real(IQ);
  imagIQ = imag(IQ);
end
nWavePoints = size(IQ,2);
useTable = rotated || ~twoOperators;

%----------------------------------------------------------
% Build the Propagator table - increases speed by
% precomputing the propagators and later loading them,
% instead of calculating them at each way point. Only the
% amplitudes that occur in the wave form are computed (e.g.
% a single one for a rectangular pulse in a shifted frame);
% entries computed for an earlier wave form with the same
% table are kept.
%----------------------------------------------------------
if useTable
  if ~(isfield(Prop,'amplitudes') && isequal(Prop.amplitudes,amplitudes) && Prop.tableTimeStep==Event.TimeStep)
    if ~Event.Relaxation
      Prop.UTable = cell(1,numel(amplitudes));
    else
      Prop.LTable = cell(1,numel(amplitudes));
      Prop.SigmaOffsetTable = cell(1,numel(amplitudes));
    end
    Prop.amplitudes = amplitudes;
    Prop.tableTimeStep = Event.TimeStep;
  end
  % table entries of this wave form, and the position of each time step
  % among them
  [used,~,stackIndex] = unique(tableIndex(:));
  used = used.';
  stackIndex = reshape(stackIndex,size(tableIndex));
  if ~Event.Relaxation
    missing = used(cellfun(@isempty,Prop.UTable(used)));
    Prop.UTable(missing) = buildPropagators(Ham0,Event.xOp,Event.TimeStep,amplitudes(missing));
  else
    missing = used(cellfun(@isempty,Prop.LTable(used)));
    [Prop.LTable(missing), Prop.SigmaOffsetTable(missing)] = buildLiouvillians(Ham0,Gamma,equilibriumState,Event.xOp,Event.TimeStep,amplitudes(missing));
  end
  if frameAdvance
    % Frame advance over half a step before and after each step, q =
    % exp(-1i*pi*F*f*dt), so that the step propagators are those of the
    % frame at the middle of the step (see rfFramePropagators)
    q = Event.frameAdvance;
    for k = missing
      if ~Event.Relaxation
        Prop.UTable{k} = q.*Prop.UTable{k}.*q.';
      else
        p = kron(conj(q),q);  % vectorized: rho(i,j) -> q(i)*rho(i,j)*conj(q(j))
        Prop.LTable{k} = p.*Prop.LTable{k}.*p.';
        Prop.SigmaOffsetTable{k} = p.*Prop.SigmaOffsetTable{k};
      end
    end
  end
end

% Set up structures for the actual propagators
if Event.Detection && ~Event.Relaxation
  Utotal = cell(nPhaseSteps,nWavePoints);
else
  if ~Event.Relaxation
    Utotal = cell(nPhaseSteps,1);
  else
    Ltotal = cell(nPhaseSteps,nWavePoints);
    SigmaOffsetTotal = Ltotal;
  end
end

% Local copies for the loop over the wave form (faster than field access)
relaxation = Event.Relaxation;
detection = Event.Detection;
if useTable
  if ~relaxation
    UTable = Prop.UTable;
  else
    LTable = Prop.LTable;
    SigmaOffsetTable = Prop.SigmaOffsetTable;
  end
end
if rotated
  M = Event.CoherenceOrder;
end
% Without detection and relaxation, only the product of the propagators
% is needed. The propagators of all time steps are taken from the table
% entries of this wave form (used), stacked as matrices, and multiplied
% with pagemtimes, in chunks to limit memory.
productOnly = useTable && ~relaxation && ~detection;
if productOnly
  n = size(Ham0,1);
  UTableStack = cat(3,UTable{used});
  chunkSize = max(2,floor(2^22/n^2));
end

for iPhaseStep = 1 : nPhaseSteps
  if rotated && ~relaxation
    % The rotation is diag(d)*U*diag(d)' with d = exp(-1i*angle(IQ)*mS),
    % where mS is taken relative to the first state (M(:,1)), since a
    % constant cancels
    D = exp(-1i*M(:,1)*phase(iPhaseStep,:));
  end
  if productOnly
    Uproduct = eye(n);
    for k0 = 1:chunkSize:nWavePoints
      k = k0:min(k0+chunkSize-1,nWavePoints);
      U = UTableStack(:,:,stackIndex(iPhaseStep,k));
      if rotated
        U = U.*reshape(D(:,k),n,1,[]).*reshape(conj(D(:,k)),1,n,[]);
      end
      Uproduct = productOfPropagators(U)*Uproduct;
    end
    Utotal{iPhaseStep,1} = Uproduct;
    continue
  end
  for iWavePoint = 1 : nWavePoints
    if useTable
      %----------------------------------------------------
      % Load from lookup table
      %----------------------------------------------------
      k = tableIndex(iPhaseStep,iWavePoint);
      if ~relaxation
        U = UTable{k};
        if rotated
          d = D(:,iWavePoint);
          U = (d.*U).*d';
        end
      else
        L = LTable{k};
        SigmaOffset = SigmaOffsetTable{k};
      end
    else
      %----------------------------------------------------
      % Compute propagator for this time step
      %----------------------------------------------------
      Ham1 = 2*pi*(realIQ(iPhaseStep,iWavePoint)*Event.xOp + imagIQ(iPhaseStep,iWavePoint)*Event.yOp);
      Ham =  Ham0+Ham1;
      if ~relaxation
        U = Propagator(Ham,Event.TimeStep);
      else
        [L, SigmaOffset] = Liouvillian(Ham,Gamma,equilibriumState,Event.TimeStep);
      end
    end

    if ~relaxation
      %------------------------------------------------------
      % Store Propagators for propation in one step
      % (additional speed bost if no detection) or stepwise
      %------------------------------------------------------
      if detection
        Utotal{iPhaseStep,iWavePoint} = U;
      else
        if iWavePoint == 1
          Uproduct = U;
        else
          Uproduct = U*Uproduct;
        end
      end
    else
      Ltotal{iPhaseStep,iWavePoint} = L;
      SigmaOffsetTotal{iPhaseStep,iWavePoint} = SigmaOffset;
    end
  end
  if ~relaxation && ~detection
    Utotal{iPhaseStep,1} = Uproduct;
  end
end

if ~Event.Relaxation
  Prop.Utotal = Utotal;
else
  Prop.Ltotal = Ltotal;
  Prop.SigmaOffsetTotal = SigmaOffsetTotal;
  if rotated
    % rotation d = exp(-1i*angle(IQ)*mS) for each time step, with mS
    % relative to the first state (M(:,1)), since a constant cancels
    Prop.PhaseTotal = cell(nPhaseSteps,1);
    for iPhaseStep = 1:nPhaseSteps
      Prop.PhaseTotal{iPhaseStep} = exp(-1i*M(:,1)*phase(iPhaseStep,:));
    end
  else
    Prop.PhaseTotal = [];
  end
end
Prop.IQ = IQ;
Prop.TimeStep = Event.TimeStep;
end


% rfFramePropagators  Propagators of an RF pulse in the nuclear RF frame
%
%   Prop = rfFramePropagators(Event,IQ,startPhase)
%
%   The RF pulse is propagated in the frame rotating at F = Event.FrameFreq
%   about the generator G = V*diag(f)*V', which is diagonal in the
%   eigenbasis V of the static Hamiltonian H (labels f, see
%   sf_rfframe). G commutes with H, so H is not truncated. In the
%   frame, H_rot = diag(E - F*f) in the eigenbasis, and only the parts of
%   the RF field that rotate with the frame are kept (rotating-wave
%   approximation): H1 = conj(c)*Xp + c*Xp', where c is the lab-frame field
%   amplitude IQ and Xp holds the elements of the RF operator with
%   f(k)-f(l) = +1. This is the rotated form of pulsePropagators, with
%   coherence order f(k)-f(l).
%   A lab-frame step from t(k) to t(k+1) is P(t(k+1))*U*P(t(k))', P(t) =
%   exp(-2i*pi*F*f*t). With P at the middle of the step, this is
%   q.*U.*q.' (q = exp(-1i*pi*F*f*dt)), rotated about G by the lab-frame
%   phase of the field at the middle of the step, which IQ includes. The
%   product of the steps is therefore the lab-frame propagator.
%   The propagators are computed for the pulse starting at t = 0, with RF
%   phase 0. A phase phi of the whole pulse (the field times exp(1i*phi))
%   rotates them about G: U -> D*U*D' with D = diag(exp(-1i*phi*f)) in the
%   eigenbasis, since H commutes with G and the kept RF terms change their
%   phase under this rotation like the field. The start phase and the RF
%   carrier phases of the average over the random RF phase
%   (Event.rfPhases) are such phases. So the propagators of each setting
%   of the pulse are computed once and reused at all start times and RF
%   phases. The rotation is included in the transformation back to the
%   product basis, W = V*D.
%
%   Input:
%     Event       RF pulse event; uses rfFrame (V, E, f, Xp, and, with
%                 relaxation, Gamma and equilibriumState in the eigenbasis),
%                 FrameFreq (MHz), rfPhases (optional, see the input Events
%                 of sf_propagate), Propagation, TimeStep, Relaxation, and
%                 the fields used by pulsePropagators
%     IQ          lab-frame field (mT) at the middle of each time step,
%                 for the pulse starting at t = 0 with RF phase 0 (rows:
%                 settings of the pulse, columns: time steps)
%     startPhase  phase of the field at the start time of the pulse (rad)
%
%   Output:
%     Prop        structure as from pulsePropagators (Utotal, or Ltotal,
%                 SigmaOffsetTotal and an empty PhaseTotal), in the product
%                 basis, with one row per setting and RF phase (the rows of
%                 IQ for each RF phase in turn), and the fields
%       eigen       propagators in the eigenbasis and their lookup table,
%                   for the pulse starting at t = 0 with RF phase 0
%       IQ, TimeStep, FrameFreq, startPhase, rfPhases  inputs of these
%                   propagators
function Prop = rfFramePropagators(Event,IQ,startPhase)
Prop = Event.Propagation;
F = Event.FrameFreq;
rfPhases = 0;
if isfield(Event,'rfPhases'), rfPhases = Event.rfPhases(:); end
if isfield(Prop,'IQ') && isequal(Prop.IQ,IQ) && Prop.TimeStep==Event.TimeStep && ...
    Prop.FrameFreq==F && Prop.startPhase==startPhase && isequal(Prop.rfPhases,rfPhases)
  return
end

fr = Event.rfFrame;
f = fr.f;

% Pulse event in the eigenbasis; its propagators and lookup table are kept
% while the frame frequency stays the same (pulsePropagators reuses the
% propagators if IQ is the same)
eigenEvent = Event;
eigenEvent.xOp = fr.Xp + fr.Xp';
eigenEvent.yOp = 1i*(fr.Xp' - fr.Xp);
eigenEvent.CoherenceOrder = f - f.';
eigenEvent.frameAdvance = exp(-1i*pi*F*f*Event.TimeStep);
if isfield(Prop,'eigen') && Prop.FrameFreq==F
  eigenEvent.Propagation = Prop.eigen;
else
  eigenEvent.Propagation = [];
end
Ham0 = 2*pi*diag(fr.E - F*f);  % rad/µs
RelaxationEigen = [];
if Event.Relaxation
  RelaxationEigen.Gamma = fr.Gamma;
  RelaxationEigen.equilibriumState = fr.equilibriumState;
end
eigenProp = pulsePropagators(eigenEvent,IQ,Ham0,RelaxationEigen);

% Back to the product basis, with the rotation by the start phase plus the
% RF phase, W = V*D, for each RF phase
nPhases = numel(rfPhases);
Prop = struct;
if ~Event.Relaxation
  nSettings = size(eigenProp.Utotal,1);
  Prop.Utotal = cell(nPhases*nSettings,size(eigenProp.Utotal,2));
else
  [nSettings,nWavePoints] = size(eigenProp.Ltotal);
  Prop.Ltotal = cell(nPhases*nSettings,nWavePoints);
  Prop.SigmaOffsetTotal = cell(nPhases*nSettings,nWavePoints);
  Prop.PhaseTotal = [];
end
for j = 1:nPhases
  W = fr.V.*exp(-1i*(startPhase+rfPhases(j))*f.');
  rows = (j-1)*nSettings + (1:nSettings);
  if ~Event.Relaxation
    Prop.Utotal(rows,:) = cellfun(@(U) W*U*W', eigenProp.Utotal,'UniformOutput',false);
    continue
  end
  % vec(W*sigma*W') = R'*vec(sigma); the rotation about G, d(i)*conj(d(j))
  % for the vectorized state, is included in each step
  R = kron(W.',W');
  for iSetting = 1:nSettings
    for iWavePoint = 1:nWavePoints
      d = eigenProp.PhaseTotal{iSetting}(:,iWavePoint);
      p = d.*d';
      p = p(:);
      L = p.*eigenProp.Ltotal{iSetting,iWavePoint}.*p';
      Prop.Ltotal{rows(iSetting),iWavePoint} = R'*L*R;
      Prop.SigmaOffsetTotal{rows(iSetting),iWavePoint} = R'*(p.*eigenProp.SigmaOffsetTotal{iSetting,iWavePoint});
    end
  end
end
Prop.eigen = eigenProp;
Prop.IQ = IQ;
Prop.TimeStep = Event.TimeStep;
Prop.FrameFreq = F;
Prop.startPhase = startPhase;
Prop.rfPhases = rfPhases;
end


% rfSteppedPropagators  Propagators of an RF pulse stepped in a shifted frame
%
%   Prop = rfSteppedPropagators(Event,IQ,startPhase,Ham0,Relaxation)
%
%   The RF pulse is propagated with the static Hamiltonian of the shifted
%   simulation frame and the lab-frame RF field, H1 = Re(c)*xOp, without
%   the rotating-wave approximation. This is exact, since the RF operator
%   has electron coherence order 0 and is the same in the shifted frame.
%   Each step of the envelope (from Event.t) is divided into substeps, at
%   least 40 per period of the highest frequency of the pulse, and at least
%   100 per pulse. In each substep, the field is the envelope of the step
%   times the RF carrier at the middle of the substep,
%   c = IQ*exp(1i*(startPhase + 2*pi*F*t)). With the envelope constant
%   within each step, as in the nuclear RF frame (rfFramePropagators), the
%   two differ only by the counter-rotating part of the field. All
%   substeps share one lookup table of propagators (pulsePropagators).
%
%   Input:
%     Event       RF pulse event; uses t, TimeStep, FrameFreq (MHz),
%                 FrameBand (MHz), Propagation, Relaxation, Detection,
%                 and the fields used by pulsePropagators
%     IQ          envelope (mT) at the middle of each step of Event.t
%                 (rows: phase cycle steps, columns: steps)
%     startPhase  phase of the field at the start of the pulse (rad),
%                 including the frame phase 2*pi*F*tStart
%     Ham0        static Hamiltonian in the simulation frame (rad/µs)
%     Relaxation  relaxation structure, see pulsePropagators
%
%   Output:
%     Prop        structure as from pulsePropagators (Utotal, or Ltotal,
%                 SigmaOffsetTotal and an empty PhaseTotal), with one
%                 column per step of Event.t if the pulse is detected, else
%                 one column, and the fields
%       steppedKey    inputs of these propagators
%       steppedTable  lookup table of the substep propagators
function Prop = rfSteppedPropagators(Event,IQ,startPhase,Ham0,Relaxation)
Prop = Event.Propagation;
F = Event.FrameFreq;
key = {IQ,startPhase,F,Event.TimeStep};
if isfield(Prop,'steppedKey') && isequal(Prop.steppedKey,key)
  return
end

t = Event.t;
nEnvSteps = numel(t)-1;
nSub = ceil(max(100,40*max(abs(Event.FrameBand))*t(end))/nEnvSteps);  % substeps per step
nRows = size(IQ,1);
n = size(Ham0,1);
relaxation = Event.Relaxation;
if relaxation
  chunkSize = max(1,floor(2^21/n^4));  % substep Liouvillians per call
else
  chunkSize = nSub;
end
nOut = 1;
if Event.Detection, nOut = nEnvSteps; end

% Substeps: no detection, one amplitude scale for all of them
sub = Event;
sub.Detection = false;
sub.MaxWave = max(abs(IQ(:)));
if isfield(Prop,'steppedTable')
  sub.Propagation = Prop.steppedTable;
else
  sub.Propagation = [];
end

if ~relaxation
  Utotal = repmat({eye(n)},nRows,nOut);
else
  Ltotal = repmat({eye(n^2)},nRows,nOut);
  SigmaOffsetTotal = repmat({zeros(n^2,1)},nRows,nOut);
end
% one substep length for all steps (the steps of the envelope are equal),
% so that the lookup table is shared
dt = t(end)/(nEnvSteps*nSub);
sub.TimeStep = dt;
for k = 1:nEnvSteps
  iOut = min(k,nOut);
  for s0 = 1:chunkSize:nSub
    s = s0:min(s0+chunkSize-1,nSub);
    tMid = ((k-1)*nSub + s - 1/2)*dt;  % middle of the substeps, from the start of the pulse
    IQsub = IQ(:,k).*exp(1i*(startPhase + 2*pi*F*tMid));
    sub.Propagation = pulsePropagators(sub,IQsub,Ham0,Relaxation);
    for r = 1:nRows
      if ~relaxation
        Utotal{r,iOut} = sub.Propagation.Utotal{r,1}*Utotal{r,iOut};
      else
        % sigma -> L*sigma + offset, applied substep by substep
        for j = 1:numel(s)
          L = sub.Propagation.Ltotal{r,j};
          Ltotal{r,iOut} = L*Ltotal{r,iOut};
          SigmaOffsetTotal{r,iOut} = L*SigmaOffsetTotal{r,iOut} + sub.Propagation.SigmaOffsetTotal{r,j};
        end
      end
    end
  end
end

% keep only the lookup table of the substeps
table = sub.Propagation;
table = rmfield(table,intersect(fieldnames(table),{'Utotal','Ltotal','SigmaOffsetTotal','PhaseTotal','IQ'}));
Prop = struct;
if ~relaxation
  Prop.Utotal = Utotal;
else
  Prop.Ltotal = Ltotal;
  Prop.SigmaOffsetTotal = SigmaOffsetTotal;
  Prop.PhaseTotal = [];
end
Prop.steppedKey = key;
Prop.steppedTable = table;
end


% productOfPropagators  Product of a stack of propagators
%
%   P = productOfPropagators(U)
%
%   Input:
%     U  stack of propagators, n x n x nSteps
%
%   Output:
%     P  product U(:,:,end)*...*U(:,:,1), obtained by repeatedly multiplying
%        neighboring pairs
function P = productOfPropagators(U)
while size(U,3) > 1
  m = size(U,3);
  P = pagemtimes(U(:,:,2:2:m),U(:,:,1:2:m-1));
  if mod(m,2)
    P = cat(3,P,U(:,:,m));
  end
  U = P;
end
P = U;
end


% buildPropagators  Lookup table of propagators over pulse amplitudes
%
%   UTable = buildPropagators(Ham0,xOp,dt,amplitudes)
%
%   Input:
%     Ham0        static Hamiltonian (rad/µs)
%     xOp         pulse excitation operator
%     dt          time step (µs)
%     amplitudes  pulse amplitudes (rad/µs)
%
%   Output:
%     UTable      cell array with the propagator for each amplitude
function UTable = buildPropagators(Ham0,xOp,dt,amplitudes)

UTable = cell(1,numel(amplitudes));

for k = 1:numel(amplitudes)
  Ham = Ham0 + amplitudes(k)*xOp;
  UTable{k} = Propagator(Ham,dt);
end
end


% Propagator  Hilbert-space propagator
%
%   U = Propagator(Ham,dt)
%
%   Input:
%     Ham  Hamiltonian (rad/µs)
%     dt   time step (µs)
%
%   Output:
%     U    propagator expm(-1i*Ham*dt)
function U = Propagator(Ham,dt)
U = expm(-1i*Ham*dt);
end


% buildLiouvillians  Lookup table of Liouville-space propagators over pulse amplitudes
%
%   [LTable,SigmaOffsetTable] = buildLiouvillians(Ham0,Gamma,equilibriumState,xOp,dt,amplitudes)
%
%   Input:
%     Ham0              static Hamiltonian (rad/µs)
%     Gamma             relaxation superoperator (1/µs)
%     equilibriumState  equilibrium density matrix as a column vector
%     xOp               pulse excitation operator
%     dt                time step (µs)
%     amplitudes        pulse amplitudes (rad/µs)
%
%   Output:
%     LTable            cell array with the propagator for each amplitude,
%                       see Liouvillian
%     SigmaOffsetTable  cell array with the offset for each amplitude, see
%                       Liouvillian
function [LTable, SigmaOffsetTable] = buildLiouvillians(Ham0,Gamma,equilibriumState,xOp,dt,amplitudes)

SigmaOffsetTable = cell(1,numel(amplitudes));
LTable = cell(1,numel(amplitudes));

for k = 1:numel(amplitudes)
  Ham = Ham0 + amplitudes(k)*xOp;
  [LTable{k}, SigmaOffsetTable{k}] = Liouvillian(Ham,Gamma,equilibriumState,dt);
end
end


% Liouvillian  Liouville-space propagator with relaxation
%
%   [L,SigmaOffset] = Liouvillian(Ham,Gamma,equilibriumState,dt)
%
%   Input:
%     Ham               Hamiltonian (rad/µs)
%     Gamma             relaxation superoperator (1/µs)
%     equilibriumState  equilibrium density matrix as a column vector
%     dt                time step (µs)
%
%   Output:
%     L                 propagator over dt, such that sigma(t+dt) =
%                       L*sigma(t) + SigmaOffset, with sigma as a column
%                       vector
%     SigmaOffset       offset that describes the recovery toward equilibrium
function [L, SigmaOffset] = Liouvillian(Ham,Gamma,equilibriumState,dt)

n = size(Ham,1);

HamSuOp = kron(eye(n,n),Ham)-kron(Ham.',eye(n,n));
L = -1i*HamSuOp-Gamma;

% Propagation over dt of d(sigma)/dt = L*sigma + Gamma*sigma_eq:
%   sigma(t+dt) = expm(L*dt)*sigma(t) + SigmaOffset
% with SigmaOffset = integral from 0 to dt of expm(L*s)*Gamma*sigma_eq ds.
% Both are obtained from the exponential of an augmented matrix, which
% works also if L is singular (e.g. due to trace conservation).
N = n^2;
A = zeros(N+1);
A(1:N,1:N) = L;
A(1:N,N+1) = Gamma*equilibriumState;
expA = expm(A*dt);
L = expA(1:N,1:N);
SigmaOffset = expA(1:N,N+1);
end


% LoadfromArray  Load an element from an array
%
%   LoadedElement = LoadfromArray(Array,ArrayIndex)
%
%   Input:
%     Array          numeric or cell array, varying only along some of the
%                    dimensions
%     ArrayIndex     vector of indices, one per indirect dimension; indices
%                    beyond the size of Array along a dimension use the
%                    first element along it
%
%   Output:
%     LoadedElement  array element (the content of the cell, for cell arrays)
function LoadedElement = LoadfromArray(Array, ArrayIndex)
nPerDimension = size(Array);
IndexToLoad = ones(1,length(ArrayIndex));
if isscalar(ArrayIndex)
  if ArrayIndex <= nPerDimension(2)
    IndexToLoad = ArrayIndex;
  end
else
  for i = 1 : length(nPerDimension)
    if ArrayIndex(i) <= nPerDimension(i)
      IndexToLoad(i) = ArrayIndex(i);
    end
  end
end
IndexToLoad = num2cell(IndexToLoad);
if iscell(Array)
  LoadedElement = Array{IndexToLoad{:}};
else
  LoadedElement = Array(IndexToLoad{:});
end
end

%-------------------------------------------------------------------------------
% idealPulsePropagators  Propagators of an ideal (instantaneous) pulse
%
%   Prop = idealPulsePropagators(Event,tStart,Relaxation)
%
%   Computes the propagators for all steps of the phase cycle: rotation of
%   all electron spins by the flip angle about an axis in the xy plane,
%   U = expm(-1i*Flip*(cos(phi)*Sx + sin(phi)*Sy)). The angle phi adds the
%   carrier phase at the start time (phase-continuous carrier, as for finite
%   pulses). The propagators are only rebuilt if the flip angles, the
%   phases or the relaxation setting changed.
%
%   Input:
%     Event       ideal pulse event; uses
%       IQ          the pulse, encoded as Flip*exp(1i*phase), one row per
%                   phase cycle step
%       IdealOps    total electron spin operators {Sx,Sy}
%       FrameOffset carrier frequency (GHz) in the simulation frame
%       Relaxation  true if relaxation is on during the event
%       Propagation results of an earlier call
%     tStart      start time of the pulse (µs from the start of the sequence)
%     Relaxation  relaxation structure (not used)
%
%   Output:
%     Prop        structure with the fields
%       Utotal             propagators, cell array with one row per phase
%                          cycle step
%       Ltotal, SigmaOffsetTotal, PhaseTotal   Liouville-space propagators,
%                          zero offsets and [], with relaxation
%       Flip, phi, Relaxation  flip angles, phases and relaxation setting
%                          of these propagators
function Prop = idealPulsePropagators(Event,tStart,Relaxation) %#ok<INUSD>
c = Event.IQ(:,1);
Flip = abs(c);
phi = angle(c) + 2*pi*Event.FrameOffset*1e3*tStart;
Prop = Event.Propagation;
if isfield(Prop,'phi') && isequal(Prop.Flip,Flip) && isequal(Prop.phi,phi) && ...
    Prop.Relaxation==Event.Relaxation
  return
end
Prop = struct;
nPC = numel(c);
Sx = Event.IdealOps{1};
Sy = Event.IdealOps{2};
n = size(Sx,1);
Prop.Utotal = cell(nPC,1);
if Event.Relaxation
  Prop.Ltotal = cell(nPC,1);
  Prop.SigmaOffsetTotal = cell(nPC,1);
  Prop.PhaseTotal = [];
end
for k = 1:nPC
  U = expm(-1i*Flip(k)*(cos(phi(k))*Sx + sin(phi(k))*Sy));
  Prop.Utotal{k,1} = U;
  if Event.Relaxation
    Prop.Ltotal{k,1} = kron(conj(U),U);
    Prop.SigmaOffsetTotal{k,1} = zeros(n*n,1);
  end
end
Prop.Flip = Flip;
Prop.phi = phi;
Prop.Relaxation = Event.Relaxation;
end

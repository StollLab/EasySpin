% sf_engine_fullspace  Full-space engine of saffron
%
%   [y,info] = sf_engine_fullspace(Sys,Exp,Opt,Sim,Orientations,nOrientations,averageOverChi)
%
%   Propagates the density matrix of the full spin system in time (with
%   sf_propagate), for each orientation, and averages over orientations.
%
%   Input:
%     Sys             spin system (single isotopologue)
%     Exp             experiment, parsed by saffron; uses
%       Field           magnetic field (mT)
%       OriWeights      weights of the orientations
%       mwFreq, DetFreq, DetPhase, DetOperator  microwave and detection
%                       frame frequency (GHz), detection phases and operators
%       DetWindow, DetIntegrate, rfPhaseLocked
%     Opt             options, parsed by saffron; uses
%       Relaxation      relaxation on/off, one value or one per element of
%                       Exp.Sequence
%       rfEnhancement   true to include the hyperfine enhancement of RF
%                       pulses
%       crystalSample, nOctants   sample type and grid octants
%     Sim             data computed by saffron (see saffron_single); uses
%       Program         pulse program, from sf_pulseprogram
%       Events          events, with the wave forms of all settings of the
%                       pulses in the phase cycle, from sf_buildevents
%       Vary            indirect dimensions, from sf_buildevents
%       cycleRuns       propagation runs of the phase cycle: settings of
%                       each pulse and signal weight, from phaseCycleRuns
%                       in saffron
%       pathwayOrders   electron coherence orders of the selected pathways,
%                       from sf_pathwayorders in saffron
%       rwaThreshold    largest rotating-wave error of RF pulses
%     Orientations    orientations (phi,theta,chi) in radians, one per row
%     nOrientations   number of orientations
%     averageOverChi  true if the orientations are averaged over the third
%                     Euler angle (powder); used for Sys.initState
%
%   Output:
%     y     signal, [indirect dimensions..., time, detection operator],
%           singleton dimensions removed
%     info  structure with fields
%       transientAxis  time axis of the transient (µs), empty for single
%                      points
%       EventTimes     [start end] of each element of Exp.Sequence (µs), one
%                      row per element, on the time axis of the transient
%       reversedField  "compute" if the field-reversed (antipodal)
%                      orientations of a partial-sphere grid were added,
%                      "none" otherwise

function [y,info] = sf_engine_fullspace(Sys,Exp,Opt,Sim,Orientations,nOrientations,averageOverChi)

info = struct;
Events = Sim.Events;
Vary = Sim.Vary;
cycleRuns = Sim.cycleRuns;
pathwayOrders = Sim.pathwayOrders;
nCycleRuns = numel(cycleRuns);

% A single relaxation setting applies to all events. If the user did not
% give Opt.Relaxation, it depends on the spin system (see saffron_single),
% so sf_buildevents could not set it. Settings per element of Exp.Sequence
% are already in the events.
if isscalar(Opt.Relaxation)
  for iEvent = 1:numel(Events)
    Events{iEvent}.Relaxation = Opt.Relaxation;
  end
end

logmsg(1,'-processing Sys structure------------------------------');

[Sys, Sigma, Det, Events, Relaxation] = sf_propagationsetup(Sys,Exp,Opt,Events);

% Simulation frame: shift by the frame frequency along the total electron
% Sz (the same for all events)
frameShift = Events{1}.FrameShift;  % GHz
shiftedFrame = frameShift~=0;
if shiftedFrame
  logmsg(1,'  using secular Hamiltonian (shifted simulation frame)');
end
Sz_total = 0;
for iSpin = 1:Sys.nElectrons
  Sz_total = Sz_total + sop(Sys.Spins,[iSpin,3]);
end

% Coherence pathway selection: projection onto the electron coherence
% order after each pulse, one propagation run per selected pathway. Each
% propagation run is one run of the phase cycle with one pathway selection;
% sf_propagate computes the propagators once for all runs.
mS = full(diag(Sz_total));
Morder = mS - mS.';
pulseEvents = find(cellfun(@(E)strcmp(E.type,'pulse'),Events));
if isempty(pathwayOrders)
  pathwayOrders = nan(1,numel(pulseEvents));
end
if size(pathwayOrders,1)>1
  pathwayOrders = removeOverlaps(pathwayOrders,unique(round(Morder(:))));
end
nPathwayRuns = size(pathwayOrders,1);
nPulses = numel(pulseEvents);
Projections = cell(nPathwayRuns,nPulses);
for iPathway = 1:nPathwayRuns
  for k = 1:nPulses
    o = pathwayOrders(iPathway,k);
    if isinf(o)  % +1 or -1
      Projections{iPathway,k} = abs(abs(Morder)-1)<1e-10;
    elseif ~isnan(o)
      Projections{iPathway,k} = abs(Morder-o)<1e-10;
    end
  end
end
Runs = struct('rows',{},'factors',{},'Projection',{},'weight',{});
for iCycle = 1:nCycleRuns
  for iPathway = 1:nPathwayRuns
    Runs(end+1).rows = cycleRuns(iCycle).rows; %#ok<AGROW>
    Runs(end).factors = cycleRuns(iCycle).factors;
    Runs(end).Projection = Projections(iPathway,:);
    Runs(end).weight = cycleRuns(iCycle).weight;
  end
end

% User-provided initial state (Sys.initState), set up for each orientation
% (variables used in the parfor loop are defined in all cases)
userInitState = ~isempty(Sys.initState);
initStateBasis = '';
rho_M = [];
keep = true(Sys.nStates);
if userInitState
  if any(Opt.Relaxation)
    error('Sys.initState cannot be combined with relaxation in saffron.');
  end
  initStateBasis = Sys.initState{2};
  if strcmp(initStateBasis,'uncoupled')
    % molecular-frame state, rotated to the lab frame for each orientation
    rho_M = initstate(Sys);
  end
  % The orientational grid of a powder has only two angles (phi,theta), with
  % the third Euler angle chi set to zero. Rotating the molecule by chi
  % about the field is equivalent to shifting the phase of all microwave
  % pulses by -chi, and, with a secular Hamiltonian in a shifted frame, to
  % rotating the initial state and the detection operator about z by the
  % electron rotation exp(-1i*chi*Sz). An element rho(i,j) contributes with
  % exp(1i*p*chi), p = mS(i)-mS(j) the electron coherence order, so the chi
  % average keeps only the elements with p = 0. This is exact in a shifted
  % frame for microwave-only sequences. RF pulses commute with the
  % rotation, apart from their field direction, which is averaged over
  % separately (see sf_rfaverage).
  if averageOverChi
    keep = abs(mS-mS.')<1e-10;
  end
end

% Field-reversed orientations, for partial-sphere powder grids. These grids
% assume that the field directions n and -n in the molecular frame give the
% same signal. Where this does not hold (see fieldReversal):
% - "compute": the antipodal orientation of each grid point is added, with
%   half the weight (cost x2). The third Euler angle chi of a partner is
%   that of its grid point, since the signal of a powder does not depend on
%   it (see above, and sf_rfaverage).
% - "timeeven": only the initial state differs, and its time-odd part
%   cancels between n and -n. The time-even part of the state,
%   (rho + Theta*rho/Theta)/2, gives the average at no extra cost.
% The subspace engine treats the same cases, with partners or with the
% averaged weights of n and -n (see sf_engine_subspace).
partialSphereGrid = ~Opt.crystalSample && isfield(Opt,'nOctants') && Opt.nOctants~=8;
reversal = "none";
if partialSphereGrid
  reversal = fieldReversal(Sys,~isempty(Relaxation),Orientations,keep);
end
timeEvenPart = reversal=="timeeven";
Uy = [];
if timeEvenPart
  Uy = sf_spinrotation(Sys.Spins,[0 pi 0]);  % rotation by pi about y, Theta = Uy*K
  logmsg(1,'  partial-sphere grid: time-even part of the initial state');
end
if reversal=="compute"
  Orientations = [Orientations; Orientations(:,1)+pi, pi-Orientations(:,2), Orientations(:,3)];
  Exp.OriWeights = [Exp.OriWeights(:).' Exp.OriWeights(:).']/2;
  nOrientations = 2*nOrientations;
  logmsg(1,'  partial-sphere grid: %d field-reversed orientations added',nOrientations/2);
end
info.reversedField = "none";
if reversal=="compute", info.reversedField = "compute"; end

% RF pulses, [] if there are none
rf = sf_rfsetup(Sys,Exp,Opt,Events,Vary,averageOverChi,Sim.rwaThreshold);

rawSignals = cell(1,nOrientations);
timeAxis = cell(1,nOrientations);
eventTimes = cell(1,nOrientations);
minWeight = ones(1,nOrientations);
minOverlap = ones(1,nOrientations);
rfResults = cell(1,nOrientations);

logmsg(1,'-starting orientation loop-----------------------------');
logmsg(1,'  propagating %d orientations, %d phase cycle run(s), %d pathway run(s)',...
  nOrientations,nCycleRuns,nPathwayRuns);
Field = Exp.Field;

% A parallel pool only pays off for several orientations (starting one
% takes seconds), so a single orientation runs without one.
if nOrientations>1, maxWorkers = Inf; else, maxWorkers = 0; end

% Report progress. The workers signal each completed orientation to the client,
% since they finish them out of order.
showProgress = logmsg>=1 && nOrientations>1;
progressQueue = [];
if showProgress
  reportprogress(nOrientations,true);  % reset counter
  progressQueue = parallel.pool.DataQueue;
  afterEach(progressQueue,@(~)reportprogress(nOrientations,false));
end

parfor (iOrientation = 1 : nOrientations, maxWorkers)

  Sys_L = rotatesystem(Sys,Orientations(iOrientation,:)); % mol->lab frame

  Ham = ham(Sys_L,Field*[0 0 1]);  % lab frame

  if shiftedFrame
    [Ham,mSweights] = sf_secularham(Ham,Sys.Spins,Sys.nElectrons);  % high-field approximation
    minWeight(iOrientation) = min(mSweights);
  end

  % Initial state in the lab frame
  Sigma_ = Sigma;
  if userInitState
    switch initStateBasis
      case 'uncoupled'
        U = sf_spinrotation(Sys.Spins,Orientations(iOrientation,:));
        Sigma_ = U'*rho_M*U;
      case 'eigen'
        Sigma_ = initstate(Sys_L,Ham);
      case 'zerofield'
        Sigma_ = initstate(Sys_L);
    end
    if timeEvenPart  % in place of the field-reversed orientation
      Sigma_ = (Sigma_ + Uy*conj(Sigma_)*Uy')/2;
    end
    Sigma_(~keep) = 0;
  end

  Ham = Ham - frameShift*1e3*Sz_total;  % simulation frame (MHz)

  % Relaxation superoperator, in the product basis and in the eigenbasis V
  % of Ham (the latter for the nuclear RF frame)
  Relaxation_ = Relaxation;
  if ~isempty(Relaxation_)
    [Relaxation_.Gamma,minOverlap(iOrientation),Relaxation_.GammaEigen,Relaxation_.V] = ...
      sf_relaxationsuperoperator(Sys,Ham);
    if isempty(Relaxation_.equilibriumState)
      Relaxation_.equilibriumState = Sigma_;
    end
  end

  if isempty(rf)
    [tAx,sig,~,~,~,evT] = sf_propagate(Sigma_,Ham,Det,Events,Relaxation_,Vary,Runs);
  else
    SysE_L = [];
    if ~isempty(rf.SysE), SysE_L = rotatesystem(rf.SysE,Orientations(iOrientation,:)); end
    P = struct('Sigma',Sigma_,'Ham',Ham,'Det',Det,'Events',{Events},...
      'Relaxation',Relaxation_,'Vary',Vary,'Runs',Runs);
    [tAx,sig,evT,rfResults{iOrientation}] = sf_rfaverage(Sys_L,SysE_L,P,rf);
  end
  timeAxis{iOrientation} = tAx;
  rawSignals{iOrientation} = sig;
  eventTimes{iOrientation} = evT;

  if showProgress, send(progressQueue,iOrientation); end
end

if min(minWeight)<0.9
  warning(['The electron spin states are strongly mixed (smallest weight in an ' ...
    'mS manifold: %0.2f). The high-field approximation used in the shifted ' ...
    'simulation frame can be inaccurate. Use Opt.SimFreq = 0 to simulate in ' ...
    'the lab frame.'],min(minWeight));
end
[info.rfRWAError,info.nRFDirections] = reportRFAverage(rf,[rfResults{:}]);
relaxationMatrix = ~isscalar(Sys.T1) || ~isscalar(Sys.T2);
if relaxationMatrix && min(minOverlap)<0.5
  warning(['The eigenstates are strongly mixed (smallest overlap with a product ' ...
    'state: %0.2f). The assignment of the relaxation times in Sys.T1 and Sys.T2 ' ...
    'to transitions is ambiguous.'],min(minOverlap));
end

timeAxis = timeAxis{1};

% Integrate signal over orientations
Signal = 0;
for iOrientation = 1 : nOrientations
  Signal = Signal + rawSignals{iOrientation}*Exp.OriWeights(iOrientation);
end

% Arrange as [indirect dimensions..., time, detection operator]
nPts = [Sim.Program.Dims.nPoints 1];
nDet = numel(Det.Ops);
nTime = numel(Signal)/prod(nPts)/nDet;
Signal = reshape(Signal,[prod(nPts) nDet nTime]);
Signal = permute(Signal,[1 3 2]);  % [points, time, det]

% detected time points of the first acquisition (from the start of the sequence)
if iscell(timeAxis)
  tDetected = timeAxis{1};
else
  tDetected = reshape(timeAxis,[],size(timeAxis,ndims(timeAxis)));
  tDetected = tDetected(1,:);
end

integrateEchoes = isfield(Exp,'DetIntegrate') && Exp.DetIntegrate && nTime>1;
if integrateEchoes
  % integral over the whole sequence, including the pulses (trapezoidal
  % rule); sf_propagate has already integrated over a detection window
  Signal = trapz(tDetected,Signal,2);
  nTime = 1;
end

y = reshape(Signal,[nPts nTime nDet 1]);
y = squeezeSignal(y);

% Transient axis
if nTime>1
  if isnumeric(Exp.DetWindow)
    info.transientAxis = Exp.DetWindow(1) + (tDetected - tDetected(1));
  else
    info.transientAxis = tDetected;  % whole sequence, from its start
  end
else
  info.transientAxis = [];
end

% Start and end of each element of Exp.Sequence, on the time axis of the
% transient: from the start of the sequence for DetWindow = 'sequence',
% from the end of the sequence otherwise. Events appended for the
% detection window are left out; the last of them starts at DetWindow(1).
isPulse = Sim.Program.isPulse;
nElements = numel(isPulse);
evT = eventTimes{1};
if isnumeric(Exp.DetWindow)
  tEndSequence = evT(end,1) - Exp.DetWindow(1);
  evT = evT(1:nElements,:) - tEndSequence;
  if ~isPulse(end)
    evT(end,2) = 0;  % the last delay, shortened or extended by DetWindow(1)
  end
else
  evT = evT(1:nElements,:);
end
info.EventTimes = evT;

end


%===============================================================================
% removeOverlaps  Replace overlapping pathway selections by separate pathways
%
%   orders = removeOverlaps(orders,allOrders)
%
%   Each row of orders is propagated separately and the signals are added, so
%   a pathway selected by two rows would count twice. If any rows overlap,
%   the selections are expanded into fully specified pathways, each listed
%   once. Selections without overlap are returned unchanged.
%
%   Input:
%     orders     electron coherence order after each pulse (NaN = any, Inf =
%                +1 or -1), one row per selection and one column per pulse
%     allOrders  all electron coherence orders of the spin system, column
%
%   Output:
%     orders     selections without overlap
function orders = removeOverlaps(orders,allOrders)
expanded = zeros(0,size(orders,2));
for r = 1:size(orders,1)
  rowPathways = zeros(1,0);
  for k = 1:size(orders,2)
    o = orders(r,k);
    if isnan(o)
      values = allOrders;
    elseif isinf(o)
      values = [-1; +1];
    else
      values = o;
    end
    rowPathways = [repelem(rowPathways,numel(values),1) repmat(values,size(rowPathways,1),1)];
  end
  expanded = [expanded; rowPathways]; %#ok<AGROW>
end
distinct = unique(expanded,'rows');
if size(distinct,1)<size(expanded,1)
  orders = distinct;
end
end


%===============================================================================
% reportRFAverage  Log the results of the RF averages, warn if not converged
%
%   [rwaError,nDirections] = reportRFAverage(rf,results)
%
%   Input:
%     rf           RF pulse setup, from sf_rfsetup, [] without RF pulses
%     results      results of sf_rfaverage (output res), structure array over
%                  the orientations
%
%   Output:
%     rwaError     largest error of the rotating-wave approximation of the RF
%                  pulses, also where they were stepped (0 without nuclear RF
%                  frame)
%     nDirections  largest number of RF field directions
function [rwaError,nDirections] = reportRFAverage(rf,results)
rwaError = 0;
nDirections = 1;
if isempty(rf), return; end

rwaError = max([results.rwaError]);
nDirections = max([results.nDirections]);
nPhases = max([results.nPhases]);
if rf.shiftedFrame
  logmsg(1,'  RF pulses: largest relative error of the rotating-wave approximation %0.2g',rwaError);
  isStepped = [results.nStepped]>0;
  if any(isStepped)
    logmsg(1,'  RF pulses stepped (error too large) at some points in %d of %d orientations',...
      sum(isStepped),numel(results));
  end
end
if nPhases>rf.nPhases
  logmsg(1,'  random RF phase: up to %d phases (counter-rotating RF field)',nPhases);
end
if ~all([results.phaseConverged])
  warning(['The average over the random RF phase did not converge with %d phases ' ...
    '(very strong RF field at low frequencies). The result can be inaccurate.'],nPhases);
end
if rf.averageDirections
  logmsg(1,'  RF field direction: average over up to %d directions',nDirections);
end
if ~all([results.directionConverged])
  warning(['The average over the RF field direction did not converge with %d directions. ' ...
    'The result can be inaccurate.'],nDirections);
end
end


%===============================================================================
% squeezeSignal  Remove singleton dimensions of the signal
%
%   y = squeezeSignal(y)
%
%   Input:
%     y  signal array
%
%   Output:
%     y  signal array without singleton dimensions; 1D results are row
%        vectors
function y = squeezeSignal(y)
sz = size(y);
sz(sz==1) = [];
if isempty(sz)
  y = y(1);
elseif isscalar(sz)
  y = reshape(y,1,sz);
else
  y = reshape(y,sz);
end
end

%===============================================================================
% fieldReversal  How to include the field direction -n of partial grids
%
%   reversal = fieldReversal(Sys,relaxation,Orientations,keep)
%
%   Reversing the field is time reversal: H(-n) = Theta*H(n)/Theta, with
%   Theta = Uy*K (K: complex conjugation, Uy: rotation of all spins by pi
%   about y), since the zero-field terms are time-even and the Zeeman terms
%   time-odd. For one S = 1/2 electron without static nuclear terms (Q of
%   nuclei with I >= 1, nn), the secular Hamiltonian of each nucleus in the
%   two mS manifolds can also be made real, by a rotation of the nucleus
%   about the field, since its two quantization axes and the field lie in
%   one plane. Together, the two symmetries give the same signal at n and
%   at -n for states that are invariant under both: -Sz, functions of the
%   Hamiltonian (eigenstate populations), and time-even electron-only
%   states. A time-odd electron-only state (e.g. a polarization along a
%   molecular axis) is the time-reversed state at -n, so n and -n together
%   give the signal of its time-even part (rho + Theta*rho/Theta)/2 at n.
%   Otherwise, the orientations -n are needed: with Q or nn, with initial
%   states that have a nuclear part, and with equilibrium states
%   (Sys.eqState) that are not diagonal.
%   With S > 1/2 (zero-field splitting) or several electrons (ee), the
%   electron levels tilt the nuclear quantization axes out of that plane,
%   but the differences between n and -n are small: below 1e-5 of the
%   modulation for S = 1, D = 3000 MHz and 1H with A = 20 MHz at 250 mT, and
%   1e-5 for two electrons with ee = 300 MHz. They are neglected, as in
%   the subspace engine, whose first-order nuclear Hamiltonians do not
%   have them. In the lab frame (Opt.SimFreq = 0), the non-secular terms
%   break the second symmetry slightly, as they do for the chi = 0 grid.
%
%   Input:
%     Sys           spin system, validated
%     relaxation    true if relaxation is on (for Sys.eqState)
%     Orientations  orientations (phi,theta,chi) of the grid
%     keep          elements of the initial state kept by the chi average
%
%   Output:
%     reversal      "none": n and -n give the same signal
%                   "timeeven": use the time-even part of the initial state
%                   "compute": add the orientations -n
function reversal = fieldReversal(Sys,relaxation,Orientations,keep)

reversal = "compute";

% Static nuclear terms. For I = 1/2, I*Q*I is a constant.
if Sys.nNuclei>0
  nRows = size(Sys.Q,1)/Sys.nNuclei;  % 1 (principal values) or 3 (matrix)
  for iNuc = find(Sys.I>=1)
    if any(any(Sys.Q((iNuc-1)*nRows+(1:nRows),:))), return; end
  end
  if isfield(Sys,'nn') && ~isempty(Sys.nn) && any(Sys.nn(:)), return; end
end

if relaxation && isfield(Sys,'eqState') && ~isempty(Sys.eqState) && ~isdiag(Sys.eqState)
  return
end

reversal = "none";
if isempty(Sys.initState), return; end
state = Sys.initState{1};
basis = Sys.initState{2};
if isvector(state), state = diag(state); end
if strcmp(basis,'eigen')
  % populations of the eigenstates are functions of the Hamiltonian
  if ~isdiag(state), reversal = "compute"; end
  return
end
electronOnly = size(state,1)==prod(2*Sys.S+1);
if ~electronOnly || (strcmp(basis,'zerofield') && Sys.nNuclei>0)
  % nuclear part (a 'zerofield' state includes the hyperfine couplings at
  % zero field)
  reversal = "compute";
  return
end

% Electron-only state: its time-even part must also be real in the lab
% frame after the chi average (keep), at all orientations. This is
% automatic for one electron, where the kept elements are diagonal. For
% several electrons, an antisymmetric correlation (S1 x S2) gives imaginary
% flip-flop elements.
SysE = Sys;
if Sys.nNuclei>0
  SysE = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
  SysE = nucspinrmv(SysE,1:Sys.nNuclei);
  SysE.processed = false;
  [SysE,err] = validatespinsys(SysE);
  error(err);
end
rho = initstate(SysE);
Uy = sf_spinrotation(SysE.Spins,[0 pi 0]);
rhoEven = (rho + Uy*conj(rho)*Uy')/2;
tol = 1e-10*norm(rho,1);
if norm(rho-rhoEven,1)>tol, reversal = "timeeven"; end
if Sys.nElectrons>1
  nNucStates = Sys.nStates/size(rho,1);
  keepE = keep(1:nNucStates:end,1:nNucStates:end);  % electron part of the mask
  for iOri = 1:size(Orientations,1)
    U = sf_spinrotation(SysE.Spins,Orientations(iOri,:));
    rhoL = U'*rhoEven*U;
    if norm(imag(rhoL(keepE)),1)>tol
      reversal = "compute";
      return
    end
  end
end

end

%===============================================================================
% rotatesystem  Transform a spin system from the molecular to the lab frame
%
%   Sys_L = rotatesystem(Sys_M,angles_M2L)
%
%   Input:
%     Sys_M       spin system in the molecular frame
%     angles_M2L  Euler angles [phi theta chi] (radians) of the
%                 transformation from the molecular frame to the lab frame
%
%   Output:
%     Sys_L       spin system with all tensor frames (gFrame, AFrame, ...)
%                 relative to the lab frame
function Sys_L = rotatesystem(Sys_M,angles_M2L)

Sys_L = Sys_M;

R_M2L = erot(angles_M2L);  % molecular frame -> lab frame
R_L2M = R_M2L.'; % lab frame -> molecular frame

tensors = {'g', 'A', 'Q', 'D', 'ee', 'nn', 'sigma'};
tensors2rotate = tensors(isfield(Sys_M,tensors));

for t = 1:numel(tensors2rotate)
  tFrame_ = [tensors2rotate{t} 'Frame'];
  ang_M2T = Sys_M.(tFrame_);
  ang_L2T = zeros(size(ang_M2T));
  for iRow = 1:size(ang_M2T,1)
    for iCol = 1:size(ang_M2T,2)/3
      colidx = 3*(iCol-1)+1:3*iCol;
      R_M2T = erot(ang_M2T(iRow,colidx)); % molecular frame -> tensor eigenframe
      R_L2T = R_M2T*R_L2M;  % lab frame -> tensor eigenframe
      ang_L2T(iRow,colidx) = eulang(R_L2T);
    end
  end
  Sys_L.(tFrame_) = ang_L2T;
end

end

%===============================================================================
% Counts and reports the completed orientations of the parallel loop
function reportprogress(nOrientations,reset)

persistent nCompleted

if reset
  nCompleted = 0;
  return
end

nCompleted = nCompleted + 1;
if mod(nCompleted,ceil(nOrientations/10))==0
  logmsg(1,'  %d/%d orientations completed',nCompleted,nOrientations);
end

end

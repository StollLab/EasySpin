% sf_rfaverage  Signal of an orientation, averaged over the RF field
%
%   [t,sig,evT,res] = sf_rfaverage(Sys_L,SysE_L,P,rf)
%
%   Propagates a pulse sequence with RF pulses for one orientation (full-space
%   engine of saffron), averaged over the direction of the RF field and over
%   the random phase of the RF carrier.
%
%   RF field direction: in crystals, the RF field is along y(Lab). In
%   powders, the signal is averaged over the direction n = cos(chi)*x(Lab) +
%   sin(chi)*y(Lab) in the plane perpendicular to the static field, chi in
%   [0,rf.chiRange) (see sf_rfdirectionaverage). The same direction is used
%   for all RF pulses (one coil). The microwave pulse propagators are
%   computed for the first direction and kept for the others. With a
%   phase-locked RF, the rotation about the field also averages over the
%   RF phase seen by the nuclei.
%
%   RF phase: the average is exact with rf.nPhases phases if all RF pulses
%   use the rotating-wave approximation (see sf_rfsetup). Otherwise, the
%   number of phases is increased until the average converges.
%
%   In a shifted frame, the RF pulses are propagated in the nuclear RF
%   frame (see sf_rfframe), and stepped in the shifted microwave frame
%   instead at the points where the rotating-wave error exceeds the
%   threshold (rf.rwaThreshold). This is exact, since the RF operator has
%   electron coherence order 0 and is the same in that frame. The stepped
%   points are chosen once for all directions, from the largest error over
%   them, so that the signal is a smooth function of the direction, as the
%   average needs: a choice per direction would switch between the two
%   methods from one direction to the next and change the signal by up to
%   the rotating-wave error there.
%
%   Input:
%     Sys_L     spin system in the lab frame, validated
%     SysE_L    rf.SysE in the lab frame, [] if rf.SysE is empty
%     P         structure with the inputs of sf_propagate: Sigma, Ham, Det,
%               Events, Relaxation, Vary, Runs; Relaxation, if not empty,
%               with the additional fields V and GammaEigen (eigenbasis of
%               Ham, and the relaxation superoperator in it, from
%               sf_relaxationsuperoperator)
%     rf        RF pulse setup, from sf_rfsetup
%
%   Output:
%     t, sig, evT  time axis, averaged signal and event times, see
%                  sf_propagate
%     res          structure with fields
%       rwaError            largest error of the rotating-wave approximation
%                           over the directions (0 in the lab frame)
%       nStepped            number of stepped RF pulse points
%       nPhases             largest number of RF phases
%       phaseConverged      false if an average over the phase did not
%                           converge
%       nDirections         number of RF field directions
%       directionConverged  false if the average over the direction did not
%                           converge

function [t,sig,evT,res] = sf_rfaverage(Sys_L,SysE_L,P,rf)

res = struct('rwaError',0,'nStepped',0,'nPhases',1,'phaseConverged',true,...
  'nDirections',1,'directionConverged',true);

% RF operators of the RF field directions: the plane of x(Lab) and y(Lab)
% in powders, y(Lab) in crystals
[X0x,X0y] = rfOperators(Sys_L,SysE_L,rf);
if rf.averageDirections
  X0 = {X0x,X0y};
else
  X0 = {X0y};
end

% Nuclear RF frame and stepped RF pulse points, the same for all directions
Xp = cell(size(X0));
adaptivePhases = true;
if rf.shiftedFrame
  if isempty(P.Relaxation)
    V = sf_eigenbasis(P.Ham);
  else
    V = P.Relaxation.V;
  end
  [rfFrame,err,Xp] = sf_rfframe(P.Ham,V,X0,Sys_L.Spins,Sys_L.nElectrons,rf.drive);
  stepped = err>rf.rwaThreshold;
  if ~isempty(P.Relaxation)
    rfFrame.Gamma = P.Relaxation.GammaEigen;
    rfFrame.equilibriumState = V'*P.Relaxation.equilibriumState*V;
  end
  for k = 1:numel(rf.rfEvents)
    iEvent = rf.rfEvents(k);
    P.Events{iEvent}.rfFrame = rfFrame;
    % one value per wave form in Vary, read by sf_propagate per point
    P.Events{iEvent}.rfStepped = reshape(stepped(rf.driveRows{k}),size(rf.driveRows{k}));
  end
  res.rwaError = max(err);
  res.nStepped = sum(stepped);
  adaptivePhases = any(stepped);
end

if ~rf.averageDirections
  P = setRFOperator(P,rf,X0{1},Xp{1});
  [t,sig,evT,res.nPhases,res.phaseConverged] = rfPhaseAverage(P,rf,adaptivePhases);
  return
end

[sig,res.nDirections,res.directionConverged] = sf_rfdirectionaverage(@directionSignal,rf.chiRange);

  % signal for the RF field direction chi; sets t and evT, updates res, and
  % keeps the pulse propagators in P (setRFOperator resets those of the RF
  % pulses)
  function s = directionSignal(chi)
    P = setRFOperator(P,rf,cos(chi)*X0{1} + sin(chi)*X0{2},cos(chi)*Xp{1} + sin(chi)*Xp{2});
    [t,s,evT,nPhases,converged,Eout] = rfPhaseAverage(P,rf,adaptivePhases);
    res.nPhases = max(res.nPhases,nPhases);
    res.phaseConverged = res.phaseConverged && converged;
    for iE = rf.pulseEvents
      P.Events{iE}.Propagation = Eout{iE}.Propagation;
    end
  end

end

% setRFOperator  Set the RF operator X0 (MHz/mT) of all RF pulses, and its
% rotating-wave part Xp in the nuclear RF frame (not used in the lab frame)
function P = setRFOperator(P,rf,X0,Xp)
for iEvent = rf.rfEvents
  P.Events{iEvent}.xOp = 2*X0;
  if rf.shiftedFrame, P.Events{iEvent}.rfFrame.Xp = Xp; end
  P.Events{iEvent}.Propagation = [];  % of another RF operator
end
end


%===============================================================================
% rfOperators  RF excitation operators for fields along x(Lab) and y(Lab)
%
%   [X0x,X0y] = rfOperators(Sys_L,SysE_L,rf)
%
%   An RF field B2 (mT) along n = cos(chi)*x(Lab) + sin(chi)*y(Lab) adds
%   B2*(cos(chi)*X0x + sin(chi)*X0y) to the Hamiltonian:
%   - without enhancement: the nuclear Zeeman interaction (with gnscale and
%     chemical shielding), X0 = -n*mu_n
%   - with enhancement, lab frame: the full magnetic moment, X0 =
%     -n*(mu_e + mu_n). This includes the hyperfine enhancement exactly.
%   - with enhancement, secular Hamiltonian (shifted frame): -n*mu_n plus
%     the hyperfine enhancement to first order in 1/nu_e. The RF field
%     varies slowly compared with the electron Larmor frequency, so it
%     tilts the electron spin within its mS manifold by b*dS (see
%     sf_spintilt), which changes the hyperfine field at each nucleus by
%     dS*A. The operator is sum over electrons e and components k of
%     dS_ek (x) HF_ek, with the hyperfine field operators HF_ek on the
%     nuclei, from H_hf = sum S_ek (x) HF_ek. The tilt is computed for the
%     electron-only Hamiltonian (Zeeman, zero-field, electron-electron
%     terms), in the electron states of the secular Hamiltonian, i.e. the
%     eigenstates projected onto their mS manifold as in sf_secularham
%     (dSsec from sf_spintilt). So the operator has no electron coherence,
%     and its elements within each manifold are those between the
%     eigenstates (the tilt of <S> for S = 1/2), as in the subspace engine.
%     Left out: with an anisotropic g, the RF field has a component along
%     the electron quantization axis, -n*mu_e within the mS manifolds
%     (mS*(q.'*g.'*n)*muB/h for S = 1/2, with the quantization axis q). It
%     modulates the electron Zeeman frequencies at the RF frequency. For
%     S = 1/2 it is constant within each manifold, so it does not change
%     populations or nuclear coherences, only electron coherences during
%     RF pulses. The lab frame includes it. It is left out because the
%     rotating-wave error estimate (sf_rfframe) would count it and step the
%     RF pulses also where it has no effect (ENDOR with populations during
%     the RF pulse), about ten times slower for Cu(II) with strong RF.
%
%   Input:
%     Sys_L, SysE_L   see sf_rfaverage
%     rf              RF pulse setup; uses Field, shiftedFrame, enhancement
%
%   Output:
%     X0x, X0y     RF operators (MHz/mT), full matrices in the product basis
function [X0x,X0y] = rfOperators(Sys_L,SysE_L,rf)
[muxN,muyN,~] = ham_nz(Sys_L);
X0x = -full(muxN);
X0y = -full(muyN);
if ~rf.enhancement, return; end
if ~rf.shiftedFrame
  [muxE,muyE,~] = ham_ez(Sys_L);
  X0x = X0x - full(muxE);
  X0y = X0y - full(muyE);
  return
end

% Tilt of the electron spins, in the electron-only spin system
[H0e,muxE,muyE,muzE] = ham(SysE_L);
He = H0e - rf.Field*muzE;
nElectrons = SysE_L.nElectrons;
Sops = cell(1,3*nElectrons);
Szf = 0;
for e = 1:nElectrons
  for k = 1:3
    Sops{3*(e-1)+k} = full(sop(SysE_L.Spins,[e,k]));
  end
  Szf = Szf + Sops{3*e};
end
[~,dSx] = sf_spintilt(He,-muxE,Sops,Szf);
[~,dSy] = sf_spintilt(He,-muyE,Sops,Szf);

% Hyperfine field operators HF_ek = Tr_e[(S_ek (x) 1)*H_hf]/Tr(S_ek^2), and
% the enhancement operators
nE = size(He,1);
nN = size(X0x,1)/nE;
for e = 1:nElectrons
  Hhf = full(ham_hf(Sys_L,e));
  for k = 1:3
    Sek = Sops{3*(e-1)+k};
    M = kron(Sek,eye(nN))*Hhf;
    HF = 0;
    for i = 1:nE
      idx = (i-1)*nN+(1:nN);
      HF = HF + M(idx,idx);
    end
    HF = HF/real(trace(Sek*Sek));
    X0x = X0x + kron(dSx{3*(e-1)+k},HF);
    X0y = X0y + kron(dSy{3*(e-1)+k},HF);
  end
end
end


%===============================================================================
% rfPhaseAverage  Signal averaged over the random phase of the RF carrier
%
%   [t,sig,evT,nPhases,converged,Eout] = rfPhaseAverage(P,rf,adaptive)
%
%   Propagates with the RF carrier phases 2*pi*j/rf.nPhases, j = 0, 1, ...,
%   added to all RF pulses (see rfPhaseRuns), and averages the signals.
%   With adaptive = true, the number of phases is doubled, adding the
%   phases halfway between the earlier ones, until the averages over
%   nPhases and 2*nPhases phases differ by less than phaseTolerance
%   relative to the largest signal. The average over the doubled number of
%   phases is returned.
%
%   Input:
%     P            inputs of sf_propagate, see sf_rfaverage, with the RF
%                  operators and, in a shifted frame, the nuclear RF frame
%                  (rfFrame) and the stepped points (rfStepped) in the RF
%                  pulse events
%     rf           RF pulse setup; uses rfEvents, pulseEvents, nPhases (1:
%                  single phase, no average)
%     adaptive     true to double the number of phases until the average
%                  converges
%
%   Output:
%     t, sig, evT  time axis, signal and event times, from sf_propagate
%     nPhases      number of phases used
%     converged    false if the adaptive average did not converge
%     Eout         events with the pulse propagators of the last run
function [t,sig,evT,nPhases,converged,Eout] = rfPhaseAverage(P,rf,adaptive)
nPhases = rf.nPhases;
converged = true;
if nPhases==1
  [t,sig,evT,Eout] = propagate(P);
  return
end
phases = 2*pi*(0:nPhases-1)/nPhases;
[t,sig,evT,Eout] = propagate(rfPhaseRuns(P,rf,phases));
if ~adaptive || isempty(sig)
  return
end
phaseTolerance = 1e-4;
maxPhases = 64*nPhases;
while true
  % Phases halfway between the earlier ones. The pulse propagators are
  % kept (they are rebuilt only where the wave form changed); other fields
  % of the events are reset, since sf_propagate changes event lengths.
  for iEvent = rf.pulseEvents
    P.Events{iEvent}.Propagation = Eout{iEvent}.Propagation;
  end
  [~,sigNew,~,Eout] = propagate(rfPhaseRuns(P,rf,phases+pi/nPhases));
  sigDoubled = (sig+sigNew)/2;
  change = max(abs(sigDoubled(:)-sig(:)));
  sig = sigDoubled;
  nPhases = 2*nPhases;
  phases = 2*pi*(0:nPhases-1)/nPhases;
  if change<=phaseTolerance*max(abs(sig(:)))
    break
  end
  if nPhases>=maxPhases
    converged = false;
    break
  end
end
end

% propagate  Call sf_propagate with the fields of P as inputs
function [t,sig,evT,Events] = propagate(P)
[t,sig,~,~,Events,evT] = sf_propagate(P.Sigma,P.Ham,P.Det,P.Events,P.Relaxation,P.Vary,P.Runs);
end


%===============================================================================
% rfPhaseRuns  Events and propagation runs for several RF carrier phases
%
%   P = rfPhaseRuns(P,rf,phases)
%
%   The settings of each RF pulse (rows of IQ and PhaseCycle, also for the
%   points of the indirect dimensions in Vary) are repeated for each phase
%   phi in phases, the settings of phase j following those of phase j-1:
%   - RF pulses in the nuclear RF frame (rfFrame): the phases are passed in
%     rfPhases. The propagator of each setting is computed once, for the
%     phase 0, and rotated about G for each phase (see rfFramePropagators
%     in sf_propagate), which stepped pulses cannot do: they get copies of
%     their wave forms, multiplied by exp(1i*phi), there.
%   - otherwise, the wave forms are multiplied by exp(1i*phi) here.
%   The signal is averaged over the phases, with weights 1/numel(phases):
%   - one RF pulse: the states after the pulse are averaged over its
%     settings for all phases within each run (see sf_propagate)
%   - several RF pulses: one run per phase, in which all RF pulses use the
%     settings of that phase, since they share the phase of the carrier
%
%   Input:
%     P            inputs of sf_propagate, see rfPhaseAverage
%     rf           RF pulse setup; uses rfEvents, rfPulses, shiftedFrame
%     phases       RF carrier phases (radians)
%
%   Output:
%     P            with the settings and runs of all phases in Events, Vary
%                  and Runs
function P = rfPhaseRuns(P,rf,phases)
nPhases = numel(phases);
phaseFactors = exp(1i*phases(:));
nRF = numel(rf.rfPulses);
nSettings = zeros(1,nRF);
for k = 1:nRF
  iEvent = rf.rfEvents(k);
  iPulse = rf.rfPulses(k);
  PC = P.Events{iEvent}.PhaseCycle;
  nSettings(k) = size(PC,1);
  P.Events{iEvent}.PhaseCycle = repmat(PC,nPhases,1) + repelem(phases(:),nSettings(k),size(PC,2));
  if rf.shiftedFrame
    P.Events{iEvent}.rfPhases = phases(:);
    continue
  end
  P.Events{iEvent}.IQ = kron(phaseFactors,P.Events{iEvent}.IQ);
  if ~isempty(P.Vary) && ~isempty(P.Vary.Pulses{iPulse})
    P.Vary.Pulses{iPulse}.IQs = cellfun(@(IQ) kron(phaseFactors,IQ),P.Vary.Pulses{iPulse}.IQs,'UniformOutput',false);
  end
end

Runs = P.Runs;
if nRF==1
  p = rf.rfPulses;
  for r = 1:numel(Runs)
    Runs(r).rows{p} = reshape(Runs(r).rows{p}(:) + (0:nPhases-1)*nSettings,[],1);
    Runs(r).factors{p} = repmat(Runs(r).factors{p}(:),nPhases,1)/nPhases;
  end
else
  RunsPhases = repmat(Runs(:),1,nPhases);
  for r = 1:numel(Runs)
    for j = 1:nPhases
      for k = 1:nRF
        p = rf.rfPulses(k);
        RunsPhases(r,j).rows{p} = Runs(r).rows{p} + (j-1)*nSettings(k);
      end
      RunsPhases(r,j).weight = Runs(r).weight/nPhases;
    end
  end
  Runs = reshape(RunsPhases.',1,[]);
end
P.Runs = Runs;
end

% sf_engine_subspace  Subspace engine of saffron
%
%   [y,info] = sf_engine_subspace(Sys,Exp,Opt,Sim,Orientations)
%
%   Simulates a pulse EPR signal as a sum over electron coherence transfer
%   pathways, in the nuclear subspaces of the electron spin manifolds. This
%   generalizes the formalism of Mims to arbitrary sequences:
%     W. B. Mims, Phys. Rev. B 5, 2409 (1972), doi:10.1103/PhysRevB.5.2409
%
%   Input:
%     Sys           validated spin system (single isotopologue)
%     Exp           experiment, parsed by saffron; uses
%       Field         magnetic field (mT)
%       mwFreq        microwave carrier frequency (GHz), optional
%       OriWeights    weights of the orientations, sum 1
%       and the fields used by sf_parsesequence, for point-by-point dimensions
%     Opt           options, parsed by saffron; uses
%       ProductRule, Transitions, OriThreshold, OffsetTolerance, Expand,
%       Binning, IdealPulses, Relaxation, rfEnhancement
%                     see the saffron documentation
%       crystalSample, nOctants   sample type and grid octants
%     Sim           data computed by saffron (see saffron_single); uses
%       Program       pulse program, from sf_pulseprogram
%       seq           parsed sequence, from sf_parsesequence. To get the
%                     signals of the pathways separately (transients that
%                     are not binned), it has the additional field
%                     outputPathways: their electron coherence orders, one
%                     row per pathway
%       shfNuclei     indices of the nuclei in the nuclear subspaces, from
%                     subspaceNuclei (saffron_single)
%       rfGammaRef    gyromagnetic ratio (MHz/mT) for nominal RF flip
%                     angles, empty if there is no magnetic nucleus
%       rwaThreshold  largest rotating-wave error of RF pulses
%     Orientations  orientations (phi,theta,chi) in radians, one per row
%
%   Output:
%     y     signal, with one array dimension per indirect dimension
%           (Exp.Dim1, Exp.Dim2, ...), then the transient time (if any),
%           normalized and phased (Exp.DetPhase). With seq.outputPathways,
%           the pathways are an additional first dimension.
%     info  structure with fields
%       transientAxis         time axis of the transient (µs), empty for
%                             single points and integrated signals
%       decayRates            decay rates (1/µs) of the pathway groups, for
%                             processing; empty for ENDOR
%       ProductRule           true if the product rule was used
%       reversedField         handling of field-reversed partners: "none",
%                             "compute", "conj" or "conjtranspose"
%       nSkippedOrientations  number of orientations without excitation
%       nEntries              number of entries (see below)
%       binnedDims            dimensions binned in the frequency domain
%                             (the other delay dimensions are stepped)
%       nOffsets              largest number of resonance offsets in the
%                             average over the inhomogeneous line (1: no
%                             line, or the exact average for ideal pulses)
%       nRFDirections, rfRWAError   number of RF field directions and
%                             largest rotating-wave error of the RF pulse
%                             (ENDOR only, see endorSweep)
%
%   Physics (see the saffron documentation and the redesign notes):
%   - Each excited EPR transition (b -> a) is a two-level electron system.
%     The nuclear sub-Hamiltonians of the two manifolds use the expectation
%     value <S> of the electron spin (high-field approximation). Their
%     eigenvectors Va and Vb give the overlap matrix M = Va'*Vb. Without
%     nuclear-nuclear couplings, the eigenstates are products of those of
%     the nuclei.
%   - Initial state: -Sz, or an electron-only state (Sys.initState), with
%     equal populations of the nuclear sublevels. Each transition enters
%     with the population difference of its two levels (in E.w).
%   - Ideal microwave pulses give pathway prefactors (sf_parsesequence);
%     rectangular pulses are exact 2n x 2n propagators at each resonance
%     offset. Shaped pulses, also user-defined waveforms, are trains of short
%     rotations and free evolutions (shapedPulsePropagator). Free evolution
%     is a diagonal phase factor.
%   - Linearly incremented delays: each interval gets longer by a fixed
%     amount per step (incrementation scheme, seq.incScheme). Along a
%     binned dimension, the signal
%     of each pathway is a sum of exponentials, binned in the frequency
%     domain (sf_peaks) and Fourier transformed. Along a stepped dimension,
%     the delays are fixed at each point and the signal is computed point
%     by point (Opt.Binning, chooseBinning).
%   - Transient detection: the spins evolve freely, so the detection time
%     is a linearly incremented delay after the last pulse, the last
%     dimension of seq. If no dimension is binned, the transient is
%     computed directly from the electron coherence at the start of the
%     detection window (transientSignal).
%   - Echo integration (Exp.DetIntegrate): the integral over the detection
%     window is computed analytically, as part of the detection operator at
%     the start of the window (detectionOperator).
%   - Inhomogeneous line (Sys.lwAnisoG): a Gaussian distribution of
%     resonance offsets per entry, with 1/e half width sigma. With ideal
%     pulses, the offset enters a pathway only as a phase over its net
%     electron coherence time Tnet, and the average over the line is
%     exp(-(pi*sigma*Tnet)^2). This is used wherever the signal is neither
%     binned nor integrated (single points, product rule, ENDOR).
%     Otherwise, the average uses the trapezoid rule (offsetQuadrature).
%   - RF pulses (ENDOR, one rectangular pulse in an electron population
%     interval): the RF pulse propagates the nuclear state within the
%     manifold, averaged over the RF phase. The RF operator is the nuclear
%     Zeeman interaction and, by default, the hyperfine enhancement
%     (Opt.rfEnhancement), with the RF field B2 (Pulse.B2, or nominal from
%     Pulse.Flip). The RF propagator is computed in a frame that rotates
%     at the RF frequency (rotating-wave approximation), chosen at each RF
%     frequency so that the transitions near resonance are driven. Without
%     nuclear-nuclear couplings, it is the Kronecker product of the
%     propagators of the nuclei. In powders, the signal is averaged over
%     the RF field direction in the plane perpendicular to the static field
%     (see endorSweep).
%   - Relaxation: exp(-t/T2) for intervals with electron coherence and
%     exp(-t/T1) for intervals with electron populations, over the delays
%     with relaxation on (Opt.Relaxation, one value or one per element of
%     Exp.Sequence); none during pulses.
%
%   Data structures of the local functions:
%     E  entries, one per excited EPR transition and orientation (and
%        reversed field), with n nuclear states and nE entries
%       nE                number of entries
%       w                 weight of each entry (orientation weight, selection
%                         weight, population difference of the initial
%                         state)
%       dE0               EPR resonance offset from Exp.mwFreq (MHz)
%       lw                inhomogeneous FWHM (MHz)
%       ori               orientation index
%       rev               true for field-reversed partners (the second half
%                         of the entries, if present)
%       moment            transition moments |<a|S+|b>|, empty: all 1
%       Ea{s}, Eb{s}      nuclear energies (MHz) of manifolds a and b, one
%                         cell per subspace s, n x nE
%       M{s}              overlap matrices Va'*Vb, n x n x nE
%       rf                factors of the nuclear space for the RF pulse
%                         (ENDOR only): one per nucleus without
%                         nuclear-nuclear couplings, otherwise the whole
%                         space; structure array with fields (last
%                         dimension: manifolds a and b)
%         E                 energies (MHz), nk x nE x 2
%         Ox, Oy            RF operators (MHz/mT) for an RF field along the
%                           lab axes xL and yL, in the eigenbases,
%                           nk x nk x nE x 2 (rfOperator)
%       offCenter, offWidth   center and FWHM (MHz) of the resonance offset
%                         distribution of the excited spin packets
%       offsetTolerance   error target of the average over this
%                         distribution (Opt.OffsetTolerance), see
%                         offsetQuadrature
%     Ed  data of K entries of one subspace, from entrySlice
%       Ea, Eb            nuclear energies (MHz), n x K
%       Ea3, Eb3          same, n x 1 x K
%       M, Mt             overlap matrices and their conjugate transposes,
%                         n x n x K
%       Det               detection operator, n x n x K: M, or its integral
%                         over the detection window (detectionOperator)
%       w, dE0, offCenter, offWidth, moment   as in E, 1 x K
%       n, K              number of nuclear states and of entries
%       original          position of the original entry of a field-reversed
%                         partner in this slice, 0 if not present, 1 x K

function [y,info] = sf_engine_subspace(Sys,Exp,Opt,Sim,Orientations)

seq = Sim.seq;
nOrientations = size(Orientations,1);
info = struct;
info.transientAxis = seq.transientAxis;
transient = ~isempty(seq.transientAxis);
integrateSignal = seq.tIntegrate>0;
separatePathways = isfield(seq,'outputPathways');

% Relaxation times (0 or not given: no relaxation)
T1 = 0; T2 = 0;
if isfield(Sys,'T1') && ~isempty(Sys.T1)
  if numel(Sys.T1)~=1
    error('The subspace engine does not support transition-selective relaxation times (Sys.T1). Use Opt.Method = ''fullspace''.');
  end
  T1 = Sys.T1;
end
if isfield(Sys,'T2') && ~isempty(Sys.T2)
  if numel(Sys.T2)~=1
    error('The subspace engine does not support transition-selective relaxation times (Sys.T2). Use Opt.Method = ''fullspace''.');
  end
  T2 = Sys.T2;
end
if T1<0 || T2<0 || ~isreal(T1) || ~isreal(T2)
  error('T1 and T2 in Sys.T1 and Sys.T2 must be positive, in microseconds.');
end
if T1==0, T1 = Inf; end
if T2==0, T2 = Inf; end
if ~any(Opt.Relaxation)
  T1 = Inf; T2 = Inf;
end
relaxation = ~isinf(T1) || ~isinf(T2);

isENDOR = any(seq.kind==2);
rfEnhancement = Opt.rfEnhancement;

% Nuclei included in the nuclear subspaces
%-------------------------------------------------------------------------------
% (selected by saffron, see subspaceNuclei; the others are in the core system)
shfNuclei = Sim.shfNuclei;

% Nuclear-nuclear couplings (Sys.nn): coupled pairs and their tensors in
% the molecular frame. Coupled nuclei are in the nuclear subspace, since
% the core system cannot hold these couplings.
nnPairs = zeros(0,2);
nnTensors = {};
if Sys.nNuclei>=2 && any(Sys.nn(:))
  allPairs = nchoosek(1:Sys.nNuclei,2);
  for iPair = 1:size(allPairs,1)
    if Sys.fullnn
      J = Sys.nn(3*(iPair-1)+(1:3),:);
    else
      J = diag(Sys.nn(iPair,:));
    end
    if ~any(J(:)), continue; end
    R_nn2M = erot(Sys.nnFrame(iPair,:)).';  % nn frame -> molecular frame
    nnPairs(end+1,:) = allPairs(iPair,:); %#ok<AGROW>
    nnTensors{end+1} = R_nn2M*J*R_nn2M.'; %#ok<AGROW>
  end
end
twoElectronManifolds = Sys.nElectrons==1 && Sys.S==1/2 && numel(shfNuclei)==Sys.nNuclei;

% Product rule: exact for ideal pulses and S = 1/2, but it needs a Fourier
% transform per entry, pathway and nucleus. Benchmarks (2026-11-03) found
% it slower than the full nuclear space in most cases, and it adds binning
% errors, so it is used only on request (Opt.ProductRule = true).
if ~isfield(Opt,'ProductRule') || isempty(Opt.ProductRule) || strcmp(Opt.ProductRule,'auto')
  productRule = false;
else
  productRule = logical(Opt.ProductRule);
  if productRule && (seq.finitePulses || isENDOR)
    error('Opt.ProductRule requires ideal pulses and no RF pulses.');
  end
  if productRule && transient
    error('Opt.ProductRule cannot be used with transient detection (Exp.DetWindow).');
  end
  if productRule && integrateSignal
    % the integral of a product is not the product of the integrals
    error('Opt.ProductRule cannot be used with echo integration (Exp.DetIntegrate).');
  end
  if productRule && ~isempty(nnPairs)
    error('Opt.ProductRule requires independent nuclei and cannot be used with nuclear-nuclear couplings (Sys.nn).');
  end
end
if numel(shfNuclei)<=1, productRule = false; end
info.ProductRule = productRule;

% Nuclear sub-Hamiltonians, as factors of the subspaces
%-------------------------------------------------------------------------------
% Without nuclear-nuclear couplings, the nuclear Hamiltonian of each
% manifold is a sum over the nuclei, so its eigenstates are products of
% those of the nuclei, and so is the RF propagator: the nuclear space has
% one factor per nucleus. With couplings, it is a single factor. With the
% product rule, each subspace holds one nucleus.
NucHams = nuclearHamiltonians(Sys,shfNuclei,isempty(nnPairs),nnPairs,nnTensors);
if productRule, factorHams = num2cell(NucHams); else, factorHams = {NucHams}; end
nSubSpaces = numel(factorHams);

% Electronic core system (not needed for S = 1/2 with all nuclei)
if ~twoElectronManifolds
  % all nn-coupled nuclei are in the nuclear subspace, so the core system
  % has no nuclear-nuclear couplings
  coreSys = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
  coreSys = nucspinrmv(coreSys,shfNuclei);
  coreSys.processed = false;
  coreSys.lw = 0;
  [H0,mux,muy,muz] = ham(coreSys);
  Sx = sop(coreSys,[1,1]);
  Sy = sop(coreSys,[1,2]);
  Sz = sop(coreSys,[1,3]);
else
  g = Sys.g;
  if ~Sys.fullg
    Rg = erot(Sys.gFrame).';
    g = Rg*diag(g)*Rg.';
  end
end

% Initial state (Sys.initState): an electron-only state, expanded with equal
% populations of the nuclear sublevels (sf_selectengine rejects states with
% a nuclear part). Only the populations of the two levels of each EPR
% transition enter, as the weight rho_bb - rho_aa of the transition; for
% -Sz, this is <a|Sz|a> - <b|Sz|b>. These populations of the eigenstates
% do not change when the molecule is rotated about the field (third Euler
% angle chi), while the coherences rho_ab between the two levels average
% out over chi in powders (sf_selectengine rejects crystals). The
% full-space engine instead removes all coherences between different
% electron mS from the state, which is the same with its secular
% Hamiltonian, whose eigenstates have pure mS along the field. The two
% differ by the deviation of the eigenstates from pure mS: to first order
% in D/nu_e for S > 1/2, and for S = 1/2 with anisotropic g by the factor
% q.zL, the cosine of the angle between the quantization axis q and the
% field. Eigenstates ('eigen' basis) are those of the electron
% Hamiltonian without hyperfine couplings, to first order as in the
% nuclear sub-Hamiltonians. The states are in the molecular frame, with
% the trace of the electron state divided by the number of nuclear
% states, as in the full-space engine.
userInitState = ~isempty(Sys.initState);
if userInitState
  SysE = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
  SysE = nucspinrmv(SysE,1:Sys.nNuclei);
  SysE.processed = false;
  [SysE,err] = validatespinsys(SysE);
  error(err);
  nNucStates = prod(2*Sys.I+1);
  % 'eigen': the state depends on the field direction, through the
  % eigenstates of the electron Hamiltonian H0e - B*mu.zL; otherwise it is
  % the same state rhoE at all orientations
  eigenBasis = strcmp(Sys.initState{2},'eigen');
  if eigenBasis
    [H0e,muxE,muyE,muzE] = ham(SysE);
  else
    rhoE = initstate(SysE)/nNucStates;
  end
end

OrientationSelection = isfield(Exp,'mwFreq') && ~isempty(seq.ExciteWidth);
if ~isfield(Opt,'OriThreshold'), Opt.OriThreshold = 0.005; end
if ~isfield(Sys,'lwAnisoG'), Sys.lwAnisoG = [0 0 0]; end
lwAnisoG = Sys.lwAnisoG(:).'.*[1 1 1];

% Field-reversed orientations, for partial-sphere powder grids. Reversing
% the field direction keeps the nuclear energies and conjugates the overlap
% matrices, M -> conj(M). Without static nuclear terms (Q, nn), M can be
% made real for each nucleus, and the reversed orientations give the same
% signal. With them, the reversed partners are needed (see
% fieldReversalShortcut below). The shortcut is checked on the parsed
% sequence, i.e. with the pulses and delays of Exp.Sequence as given,
% without the changes of the point-by-point (kind 3) dimensions. These can
% break the symmetry (e.g. a changed delay), so with them the partners are
% computed.
% An initial state can also differ between n and -n (time-odd states, e.g.
% an electron polarization along a molecular axis): the weights of the
% reversed orientations are computed (reversedWeights). The shortcuts need
% equal weights, so with an initial state they are chosen once the weights
% are known (below). The full-space engine treats the same cases (fieldReversal
% in sf_engine_fullspace).
% The shortcuts are checked on the total signal and might not hold for
% individual pathways, so with separate pathways the partners are computed.
% They do not hold in general away from the echo maximum, so the partners
% are also computed for integrated signals.
partialSphereGrid = ~Opt.crystalSample && isfield(Opt,'nOctants') && Opt.nOctants~=8;
hasStaticTerms = any(arrayfun(@(N)any(N.Hstatic(:)~=0),[factorHams{:}]));
reversedWeights = partialSphereGrid && userInitState;
shortcutAllowed = ~seq.finitePulses && ~isENDOR && ~any(seq.kind==3) && ...
  ~separatePathways && ~integrateSignal;
reversedField = "none";
if partialSphereGrid && hasStaticTerms
  reversedField = "compute";
  if shortcutAllowed && ~userInitState
    reversedField = fieldReversalShortcut(seq);
  end
end

% Entries: one per excited EPR transition and orientation (and reversed
% field), with nuclear energies and overlap matrices of all subspaces
%-------------------------------------------------------------------------------
E = struct;
E.w = zeros(1,0);            % weight (orientation, selection, population difference)
E.dE0 = zeros(1,0);          % EPR resonance offset from mwFreq (MHz)
E.lw = zeros(1,0);           % inhomogeneous FWHM (MHz)
E.ori = zeros(1,0);
E.rev = false(1,0);
E.moment = [];               % transition moments |<a|S+|b>|, empty: all 1 (S = 1/2)
if twoElectronManifolds
  zL = zeros(3,nOrientations); xL = zL; yL = zL;
  for iOri = 1:nOrientations
    [xL(:,iOri),yL(:,iOri),zL(:,iOri)] = erot(Orientations(iOri,:),'rows');
  end
  % Zeeman term bmagn*B*zL.'*g*S: the electron spin is quantized along
  % g.'*zL (also for a non-symmetric g)
  geff = g.'*zL;
  geffNorm = sqrt(sum(geff.^2,1));
  nuEPR = geffNorm*bmagn*Exp.Field/1e3/planck/1e6;  % MHz
  lwInh = sqrt(sum((lwAnisoG(:).*zL).^2,1));
  if OrientationSelection
    lw2 = lwInh.^2 + seq.ExciteWidth^2;
    oriSel = exp(-4*log(2)*(nuEPR-1000*Exp.mwFreq).^2./lw2)./sqrt(1+lwInh.^2/seq.ExciteWidth^2);
  else
    oriSel = ones(1,nOrientations);
  end
  keepOri = oriSel>=Opt.OriThreshold;
  info.nSkippedOrientations = sum(~keepOri);
  oriList = find(keepOri);
  nE = numel(oriList);
  E.w = Exp.OriWeights(oriList).*oriSel(oriList);
  if userInitState
    % levels a and b: electron spin along +q and -q (q = geff/|geff|), so
    % that rho_bb - rho_aa = -2*Re(trace(rho*(q.S))); the reversed
    % orientation -n has -q. The eigenstates of the 'eigen' basis are the
    % two levels themselves, so their weight is the same at all
    % orientations, and at -n.
    Sops = {full(sop(1/2,'x')),full(sop(1/2,'y')),full(sop(1/2,'z'))};
    wRev = E.w;
    for k = 1:nE
      iOri = oriList(k);
      q = geff(:,iOri)/geffNorm(iOri);
      qS = q(1)*Sops{1} + q(2)*Sops{2} + q(3)*Sops{3};
      if eigenBasis
        if k==1
          zL1 = zL(:,iOri);
          rho = initstate(SysE,H0e-Exp.Field*(zL1(1)*muxE+zL1(2)*muyE+zL1(3)*muzE))/nNucStates;
          dPop = -2*real(trace(rho*qS));
        end
        E.w(k) = E.w(k)*dPop;
        wRev(k) = wRev(k)*dPop;
      else
        E.w(k) = E.w(k)*(-2)*real(trace(rhoE*qS));
        wRev(k) = wRev(k)*2*real(trace(rhoE*qS));
      end
    end
  end
  if isfield(Exp,'mwFreq')
    E.dE0 = nuEPR(oriList) - 1000*Exp.mwFreq;
  else
    E.dE0 = zeros(1,nE);
  end
  E.lw = lwInh(oriList);
  E.ori = oriList;
  E.rev = false(1,nE);
  % field direction, and <S> in manifolds a (+q/2) and b (-q/2)
  zE = zL(:,oriList);
  SA = geff(:,oriList)./geffNorm(oriList)/2;
  SB = -SA;
  if isENDOR
    xE = xL(:,oriList); yE = yL(:,oriList);
    % Tilt of <S> (+q/2 in manifold a, -q/2 in b) by an RF field (per mT)
    % along xL (rows 1-3) and yL (rows 4-6), for the hyperfine enhancement
    % (see rfOperator): the quantization axis q = geff/|geff| turns toward
    % g.'*n (n: RF field direction), first order in 1/nu_e (see sf_spintilt)
    dSa = zeros(6,nE);
    if rfEnhancement
      q = geff(:,oriList)./geffNorm(oriList);
      gx = g.'*xE; gy = g.'*yE;
      dqx = (gx - q.*sum(q.*gx,1))./(geffNorm(oriList)*Exp.Field);
      dqy = (gy - q.*sum(q.*gy,1))./(geffNorm(oriList)*Exp.Field);
      dSa = [dqx; dqy]/2;
    end
    dSb = -dSa;
  end
else
  % General electron system: transitions from the core Hamiltonian. Each
  % transition b -> a (a above b) is a two-level system. Its microwave
  % coupling is the co-rotating field component, as in the full-space
  % engine (rotating-wave approximation): the nutation frequency is
  % nu1*|<a|S+|b>|, with S+ in the lab frame. The initial state -Sz gives
  % the population difference <a|Sz|a> - <b|Sz|b>. Ideal pulses (only
  % S = 1/2 here, with nuclei in the core system) use the nominal flip
  % angle, since |<a|S+|b>| = 1 for the allowed transitions up to the
  % hyperfine mixing in the core system.
  % With an initial state, the core system holds the state of the electron
  % and the core nuclei. The eigenstates at the reversed orientation -n are
  % the time-reversed ones, Theta*|a>, with Theta = Uy*K (K: complex
  % conjugation, Uy = exp(-1i*pi*Sy) of all spins), since the zero-field
  % Hamiltonian is time-even and the Zeeman terms are time-odd. Their
  % populations of the state rho at -n are those of conj(Uy'*rho*Uy) in
  % the eigenstates at n.
  if userInitState
    nCoreNuc = size(H0,1)/prod(2*Sys.S+1);
    if reversedWeights
      SyTotal = 0;
      for iSpin = 1:1+Sys.nNuclei-numel(shfNuclei)
        SyTotal = SyTotal + sop(coreSys,[iSpin,2]);
      end
      Uy = expm(-1i*pi*full(SyTotal));
    end
    if ~eigenBasis
      % the same state at all orientations
      rhoCore = kron(rhoE,eye(nCoreNuc));
      if reversedWeights, rhoCoreRev = conj(Uy'*rhoCore*Uy); end
    end
  end
  rows = {};
  wRev = zeros(1,0);  % weights at -n (reversedWeights)
  for iOri = 1:nOrientations
    [xLab_M,yLab_M,zLab_M] = erot(Orientations(iOri,:),'rows');
    muzL = zLab_M(1)*mux + zLab_M(2)*muy + zLab_M(3)*muz;
    H = H0 - Exp.Field*muzL;
    [eV,eE] = eig(H);
    eE = real(diag(eE));
    SpLab = (xLab_M(1)+1i*yLab_M(1))*Sx + (xLab_M(2)+1i*yLab_M(2))*Sy + (xLab_M(3)+1i*yLab_M(3))*Sz;
    transMoment = abs(eV'*SpLab*eV);  % |<a|S+|b>|
    selWeight = transMoment;
    maxMoment = max(transMoment(:));
    lwInh2 = sum((lwAnisoG(:).*zLab_M(:)).^2);
    if OrientationSelection
      lw2 = lwInh2 + seq.ExciteWidth^2;
      dE = eE - eE.' - Exp.mwFreq*1e3;
      selWeight = selWeight.*exp(-4*log(2)*dE.^2/lw2)/sqrt(1+lwInh2/seq.ExciteWidth^2);
    end
    selWeight(selWeight<Opt.OriThreshold*maxMoment) = 0;
    if isfield(Opt,'Transitions') && ~isempty(Opt.Transitions)
      nStates = size(H,1);
      if any(Opt.Transitions(:)>nStates)
        error('Opt.Transitions out of range - only values between 1 and %d are valid.',nStates);
      end
      rmvTransition = true(size(H));
      for tr_ = 1:size(Opt.Transitions,1)
        tr = Opt.Transitions(tr_,:);
        rmvTransition(tr(1),tr(2)) = false;
        rmvTransition(tr(2),tr(1)) = false;
      end
      selWeight(rmvTransition) = 0;
    end
    [v,u,wSel] = find(tril(selWeight,-1));
    % Tilt of the electron spin by an RF field (per mT) along xL and yL, for
    % the hyperfine enhancement of RF pulses (see rfOperator)
    if isENDOR && rfEnhancement && ~isempty(u)
      Szf = zLab_M(1)*Sx + zLab_M(2)*Sy + zLab_M(3)*Sz;
      dSx = sf_spintilt(H,-(xLab_M(1)*mux + xLab_M(2)*muy + xLab_M(3)*muz),{Sx,Sy,Sz},Szf);
      dSy = sf_spintilt(H,-(yLab_M(1)*mux + yLab_M(2)*muy + yLab_M(3)*muz),{Sx,Sy,Sz},Szf);
      dSops = [dSx dSy];
    end
    if userInitState && eigenBasis && ~isempty(u)
      % initial state in the core system, from the eigenstates of the
      % electron Hamiltonian at this orientation and, time-reversed, at the
      % reversed one (field -zL)
      muzE_L = zLab_M(1)*muxE + zLab_M(2)*muyE + zLab_M(3)*muzE;
      rhoCore = kron(initstate(SysE,H0e-Exp.Field*muzE_L)/nNucStates,eye(nCoreNuc));
      if reversedWeights
        rhoCoreRev = kron(initstate(SysE,H0e+Exp.Field*muzE_L)/nNucStates,eye(nCoreNuc));
        rhoCoreRev = conj(Uy'*rhoCoreRev*Uy);
      end
    end
    for iT = 1:numel(u)
      b = u(iT); a = v(iT);
      vecA = eV(:,a); vecB = eV(:,b);
      SA = real([vecA'*Sx*vecA; vecA'*Sy*vecA; vecA'*Sz*vecA]);
      SB = real([vecB'*Sx*vecB; vecB'*Sy*vecB; vecB'*Sz*vecB]);
      if userInitState
        dPop = real(vecB'*rhoCore*vecB - vecA'*rhoCore*vecA);
        if reversedWeights
          dPopRev = real(vecB'*rhoCoreRev*vecB - vecA'*rhoCoreRev*vecA);
          wRev(end+1) = Exp.OriWeights(iOri)*wSel(iT)*dPopRev; %#ok<AGROW>
        end
      else
        dPop = zLab_M(:).'*(SA-SB);  % population difference from -Sz
      end
      dSA = zeros(6,1); dSB = zeros(6,1);
      if isENDOR && rfEnhancement
        for c = 1:6
          dSA(c) = real(vecA'*dSops{c}*vecA);
          dSB(c) = real(vecB'*dSops{c}*vecB);
        end
      end
      rows(end+1,:) = {iOri, Exp.OriWeights(iOri)*wSel(iT)*dPop, eE(a)-eE(b), ...
        sqrt(lwInh2), SA, SB, zLab_M, transMoment(a,b), dSA, dSB, xLab_M, yLab_M}; %#ok<AGROW>
    end
  end
  nE = size(rows,1);
  info.nSkippedOrientations = nOrientations - numel(unique([rows{:,1}]));
  E.w = [rows{:,2}];
  E.moment = [rows{:,8}];  % transition moments |<a|S+|b>|
  if isfield(Exp,'mwFreq')
    E.dE0 = [rows{:,3}] - 1000*Exp.mwFreq;
  else
    E.dE0 = zeros(1,nE);
  end
  E.lw = [rows{:,4}];
  E.ori = [rows{:,1}];
  E.rev = false(1,nE);
  % field direction, and <S> in the two levels of each transition
  zE = reshape([rows{:,7}],3,nE);
  SA = reshape([rows{:,5}],3,nE);
  SB = reshape([rows{:,6}],3,nE);
  if isENDOR
    xE = reshape([rows{:,11}],3,nE); yE = reshape([rows{:,12}],3,nE);
    dSa = reshape([rows{:,9}],6,nE); dSb = reshape([rows{:,10}],6,nE);
  end
end

% Nuclear eigenstates of the entries in manifolds a and b, with the
% electron spin expectation values SA and SB, per factor of each subspace.
% The eigenstates of a subspace are the products of those of its factors:
% their energies add, and their overlap matrices M = Va'*Vb multiply
% (kron). For ENDOR, the factors keep their energies and the RF operators
% in their eigenbases (E.rf).
B = Exp.Field*zE;
E.rf = struct('E',{},'Ox',{},'Oy',{});
for s = 1:nSubSpaces
  n = 1;
  Ea = zeros(1,nE); Eb = Ea; M = ones(1,1,nE);
  for k = 1:numel(factorHams{s})
    N = factorHams{s}(k);
    nk = size(N.Hnzz,1);
    Eak = zeros(nk,nE); Ebk = Eak; Vak = zeros(nk,nk,nE); Vbk = Vak;
    for e = 1:nE
      Hnuc = B(1,e)*N.Hnzx + B(2,e)*N.Hnzy + B(3,e)*N.Hnzz + N.Hstatic;
      Ha = Hnuc + SA(1,e)*N.Hhfx + SA(2,e)*N.Hhfy + SA(3,e)*N.Hhfz;
      Hb = Hnuc + SB(1,e)*N.Hhfx + SB(2,e)*N.Hhfy + SB(3,e)*N.Hhfz;
      [Vak(:,:,e),ea] = eig((Ha+Ha')/2,'vector');
      [Vbk(:,:,e),eb] = eig((Hb+Hb')/2,'vector');
      Eak(:,e) = real(ea); Ebk(:,e) = real(eb);
    end
    Ea = reshape(reshape(Eak,nk,1,nE) + reshape(Ea,1,n,nE),n*nk,nE);
    Eb = reshape(reshape(Ebk,nk,1,nE) + reshape(Eb,1,n,nE),n*nk,nE);
    M = kronPages(M,pagemtimes(Vak,'ctranspose',Vbk,'none'));
    n = n*nk;
    if isENDOR
      E.rf(k).E = cat(3,Eak,Ebk);
      % RF field along xL and along yL, in manifolds a and b
      E.rf(k).Ox = cat(4,rfOperator(N,xE,dSa(1:3,:),Vak),rfOperator(N,xE,dSb(1:3,:),Vbk));
      E.rf(k).Oy = cat(4,rfOperator(N,yE,dSa(4:6,:),Vak),rfOperator(N,yE,dSb(4:6,:),Vbk));
    end
  end
  E.Ea{s} = Ea; E.Eb{s} = Eb; E.M{s} = M;
end

% Field-reversed partners, computed explicitly (M -> conj(M)). With
% an initial state, the reversed orientations have their own weights
% wRev. Without partners (no static nuclear terms), both orientations give
% the same signal per unit weight, so the weights are averaged. With equal
% weights (time-even states, e.g. populations of eigenstates), the
% shortcuts apply as without initial state.
if ~reversedWeights, wRev = E.w; end
wScale = max([abs(E.w) abs(wRev) 0]);
if reversedWeights && reversedField=="none"
  E.w = (E.w + wRev)/2;
  wRev = E.w;
elseif reversedWeights && shortcutAllowed && all(abs(wRev-E.w)<=1e-12*wScale)
  reversedField = fieldReversalShortcut(seq);
end
info.reversedField = reversedField;

% Entries without weight do not contribute: transitions between levels with
% equal populations of the initial state, and orientations whose weights at
% n and -n cancel (time-odd states, without partners). At least one entry
% is kept.
if userInitState && nE>0
  keep = abs(E.w)>1e-12*wScale | abs(wRev)>1e-12*wScale;
  if ~any(keep), keep(1) = true; end
  if ~all(keep)
    rowFields = intersect(fieldnames(E),{'w','dE0','lw','ori','rev','moment'});
    for iField = 1:numel(rowFields)
      fld = rowFields{iField};
      if ~isempty(E.(fld)), E.(fld) = E.(fld)(:,keep); end
    end
    wRev = wRev(keep);
    for s = 1:nSubSpaces
      E.Ea{s} = E.Ea{s}(:,keep);
      E.Eb{s} = E.Eb{s}(:,keep);
      E.M{s} = E.M{s}(:,:,keep);
    end
    for k = 1:numel(E.rf)
      E.rf(k).E = E.rf(k).E(:,keep,:);
      E.rf(k).Ox = E.rf(k).Ox(:,:,keep,:);
      E.rf(k).Oy = E.rf(k).Oy(:,:,keep,:);
    end
    nE = nnz(keep);
  end
end

if reversedField=="compute"
  E.w = [E.w wRev]/2;
  E.dE0 = [E.dE0 E.dE0];
  E.lw = [E.lw E.lw];
  E.ori = [E.ori E.ori];
  E.rev = [false(1,nE) true(1,nE)];
  if ~isempty(E.moment), E.moment = [E.moment E.moment]; end
  for s = 1:nSubSpaces
    E.Ea{s} = [E.Ea{s} E.Ea{s}];
    E.Eb{s} = [E.Eb{s} E.Eb{s}];
    E.M{s} = cat(3,E.M{s},conj(E.M{s}));
  end
  % The nuclear eigenstates of a partner are the time-reversed ones, and the
  % RF operator is odd under time reversal (linear in the nuclear spins), so
  % its matrix elements change to -conj
  for k = 1:numel(E.rf)
    E.rf(k).E = [E.rf(k).E E.rf(k).E];
    E.rf(k).Ox = cat(3,E.rf(k).Ox,-conj(E.rf(k).Ox));
    E.rf(k).Oy = cat(3,E.rf(k).Oy,-conj(E.rf(k).Oy));
  end
  nE = 2*nE;
end
E.nE = nE;
info.nEntries = nE;

% Resonance offsets of the excited spin packets of each entry: a Gaussian
% distribution with FWHM from Sys.lwAnisoG, around the resonance offset
% dE0. With ideal pulses and an excitation window of FWHM W
% (Opt.IdealPulses), the excited packets follow the product of line and
% window, with center dE0*W^2/(lw^2+W^2) and FWHM lw*W/sqrt(lw^2+W^2) (the
% window weight is in E.w). With finite pulses, the pulses select the
% packets from the whole line.
if ~seq.finitePulses && OrientationSelection
  W2 = seq.ExciteWidth^2;
  E.offCenter = E.dE0.*W2./(E.lw.^2+W2);
  E.offWidth = E.lw*seq.ExciteWidth./sqrt(E.lw.^2+W2);
else
  E.offCenter = E.dE0;
  E.offWidth = E.lw;
end
% The average over the distribution is computed for each parsed sequence,
% with the number of offsets that its timing needs (offsetQuadrature)
E.offsetTolerance = Opt.OffsetTolerance;

% Simulation
%-------------------------------------------------------------------------------
Rel.T1 = T1; Rel.T2 = T2; Rel.on = relaxation;

% Linear delay increments (kind 1): binned in the frequency domain or
% stepped point by point, per dimension (Opt.Binning)
if ~isfield(Opt,'Binning') || isempty(Opt.Binning), Opt.Binning = 'auto'; end
nStates = max([1 cellfun(@(Ea)size(Ea,1),E.Ea)]);
binnedDims = chooseBinning(Opt.Binning,seq,nStates,E.nE,productRule);
seq.binned = binnedDims(seq.kind1Dims);
info.binnedDims = find(binnedDims);
if separatePathways && any(binnedDims)
  error('Opt.separate = ''pathways'' cannot be used with binning. Use Opt.Binning = ''auto'' or false.');
end
expandFactor = 6;  % 2^expandFactor buffer expansion for binning
if sum(seq.binned)==2
  expandFactor = 2;
  if transient && seq.binned(end)
    % Transients oscillate at the resonance offsets, much faster than the
    % nuclear modulation, and need finer bins: 4, or less to keep the
    % buffer below 2^25 elements (0.5 GB)
    nPointsBinned = prod(seq.nPointsInc(seq.binned));
    expandFactor = max(2,min(4,floor(log2(2^25/nPointsBinned)/2)));
  end
end
if isfield(Opt,'Expand') && ~isempty(Opt.Expand), expandFactor = Opt.Expand; end

kind3 = find(seq.kind==3);
if isempty(kind3), seq = pulseSteps(seq,E,Exp); end

if isENDOR
  % RF field amplitude B2 (mT): given, or nominal from the flip angle for
  % the reference nucleus (Sim.rfGammaRef)
  rfPulse = seq.Pulse(seq.isRF);
  if ~isempty(rfPulse.B2)
    rf.B2 = rfPulse.B2;
  elseif ~isempty(Sim.rfGammaRef)
    rf.B2 = rfPulse.Flip/(2*pi*rfPulse.tp*Sim.rfGammaRef);
  else
    error('RF pulses need B2 (in mT), or a nucleus to define a nominal flip angle.');
  end
  rf.tp = rfPulse.tp;
  rf.averageDirections = ~Opt.crystalSample;
  rf.rwaThreshold = Sim.rwaThreshold;
  [y,nOffsets,info.nRFDirections,info.rfRWAError] = endorSweep(E,seq,rf);
  rates = [];
else
  if isempty(kind3)
    [y,rates,nOffsets] = pathwaySignal(E,seq,Rel,productRule,expandFactor);
  else
    % Point-by-point dimensions: pulse program at each point, with the
    % other dimensions
    keepDims = setdiff(1:numel(seq.kind),kind3);
    Expk = Exp;
    if ~isempty(seq.echoOrders), Expk.Pathways = seq.echoOrders; end
    if transient, Expk.DetTimeStep = seq.dt(end); end  % the same at all points
    nPts = seq.nPoints(kind3);
    yk = cell([nPts 1]);
    nOffsets = 1;
    for iPt = 1:prod(nPts)
      sub = cell(1,numel(kind3));
      [sub{:}] = ind2sub([nPts 1],iPt);
      Programk = sf_programpoint(Sim.Program,kind3,[sub{:}]);
      [seqk,reasons] = sf_parsesequence(Expk,Programk,Opt.IdealPulses,Opt.Relaxation);
      if ~isempty(reasons)
        error('The subspace engine cannot simulate point %d: %s.',iPt,strjoin(reasons,', '));
      end
      seqk.binned = binnedDims(keepDims(seqk.kind1Dims));
      seqk = pulseSteps(seqk,E,Exp);
      if separatePathways, seqk.outputPathways = seq.outputPathways; end
      [yk{iPt},rates,nOffk] = pathwaySignal(E,seqk,Rel,productRule,expandFactor);
      yk{iPt} = toDetectionFrame(yk{iPt},seqk);
      nOffsets = max(nOffsets,nOffk);
    end
    % Assemble: kind-1 dims (and separate pathways) first, then kind-3 dims,
    % then permute
    k1 = seq.kind1Dims;
    sz1 = seq.nPoints(k1);
    if separatePathways
      k1(end+1) = numel(seq.kind)+1;
      sz1(end+1) = size(seq.outputPathways,1);
    end
    Y = zeros(prod(sz1),prod(nPts));
    for iPt = 1:prod(nPts)
      Y(:,iPt) = yk{iPt}(:);
    end
    y = reshape(Y,[sz1 nPts 1 1]);
    perm = [k1 kind3];
    [~,inv] = sort(perm);
    if numel(perm)>1
      y = permute(y,[inv numel(perm)+1:max(3,numel(perm)+1)]);
    end
  end
end
if isvector(y) && ~isscalar(y) && ~separatePathways, y = y(:).'; end
info.decayRates = rates;
info.nOffsets = nOffsets;
if nOffsets>1
  logmsg(1,'  average over the inhomogeneous line: %d resonance offsets (Opt.OffsetTolerance = %g)',...
    nOffsets,E.offsetTolerance);
end

% Detection phase, field-reversed partners, normalization
y = y*exp(-1i*seq.DetPhase);
switch reversedField
  case "conj"
    y = real(y);
  case "conjtranspose"
    y = (y + y')/2;
end

% With kind-3 dimensions, this is done above for each point
if isempty(kind3), y = toDetectionFrame(y,seq); end

% Separate pathways: from the last to the first dimension
if separatePathways
  nDims = numel(seq.nPoints);
  y = permute(y,[nDims+1 1:nDims]);
end

% Normalization: echo amplitude Tr(S+*rho)/Tr(S+'*S+) for the initial state
% -Sz, as in the full-space engine. Each transition contributes with its
% population difference times its transition moment (in E.w), and
% Tr(S+'*S+) = prod(2I+1)*(2/3)*S*(S+1)*(2S+1), which is prod(2I+1) for S = 1/2.
S = Sys.S;
y = y/(prod(2*Sys.I+1)*(4*S*(S+1)*(2*S+1))/6);

end


%===============================================================================
% toDetectionFrame  Transform the signal to the detection frame (Exp.DetFreq)
%
%   y = toDetectionFrame(y,seq)
%
%   The signal is computed in the frame rotating at Exp.mwFreq. In a frame
%   rotating at DetFreq, the detected -1 coherence has the phase factor
%   exp(-2i*pi*(DetFreq-mwFreq)*t), with t the time from the start of the
%   sequence to the detection point. The factor is the same for all
%   orientations and field-reversed partners.
%
%   Input:
%     y    signal over the dimensions of seq, see pathwaySignal
%     seq  parsed sequence without kind-3 dimensions; uses detOffset,
%          tLength, tLengthChange, nPoints, outputPathways
%
%   Output:
%     y    signal in the detection frame
function y = toDetectionFrame(y,seq)
if seq.detOffset==0, return; end
t = seq.tLength;
for d = 1:numel(seq.nPoints)
  t = t + reshape(seq.tLengthChange{d},[ones(1,d-1) seq.nPoints(d) 1]);
end
phaseFactor = exp(-2i*pi*seq.detOffset*t);
if ~isfield(seq,'outputPathways'), phaseFactor = reshape(phaseFactor,size(y)); end
y = y.*phaseFactor;
end


%===============================================================================
% nuclearHamiltonians  Build the nuclear sub-Hamiltonians
%
%   NucHams = nuclearHamiltonians(Sys,shfNuclei,perNucleus,nnPairs,nnTensors)
%
%   Without nuclei in the subspace (no nuclei in the spin system, or all of
%   them in the core system), there are no nuclear sub-Hamiltonians, and the
%   nuclear subspace has a single state: each EPR transition is a plain
%   two-level system.
%
%   Input:
%     Sys          validated spin system
%     shfNuclei    indices of the nuclei in the nuclear subspaces
%     perNucleus   true: one element per nucleus; false: one element for
%                  the space of all nuclei
%     nnPairs      nucleus indices of the coupled pairs, nPairs x 2
%     nnTensors    molecular-frame nn tensor (3x3, MHz) of each pair, cell
%                  array
%
%   Output:
%     NucHams  structure array (see perNucleus), with fields
%       Hnzx, Hnzy, Hnzz  nuclear Zeeman terms (MHz/mT) along the molecular
%                         axes, with chemical shielding (sigma) and gnscale,
%                         as in ham_nz
%       Hhfx, Hhfy, Hhfz  hyperfine terms (MHz) per unit of the electron
%                         spin expectation value along the molecular axes
%       Hstatic           terms (MHz) that depend neither on the field nor
%                         on the electron state: nuclear quadrupole (Q) and
%                         nuclear-nuclear couplings (nn)
function NucHams = nuclearHamiltonians(Sys,shfNuclei,perNucleus,nnPairs,nnTensors)

NucHams = struct('Hnzx',{},'Hnzy',{},'Hnzz',{},'Hhfx',{},'Hhfy',{},'Hhfz',{},'Hstatic',{});
I = Sys.I(shfNuclei);
if ~perNucleus
  dim = prod(2*I+1);
  z = zeros(dim);
  NucHams(1) = struct('Hnzx',z,'Hnzy',z,'Hnzz',z,'Hhfx',z,'Hhfy',z,'Hhfz',z,'Hstatic',z);
end
for ii = 1:numel(shfNuclei)
  iNuc = shfNuclei(ii);
  if perNucleus
    Ix = sop(I(ii),[1,1]); Iy = sop(I(ii),[1,2]); Iz = sop(I(ii),[1,3]);
    s = ii;
    z = zeros(size(Ix));
    NucHams(s) = struct('Hnzx',z,'Hnzy',z,'Hnzz',z,'Hhfx',z,'Hhfy',z,'Hhfz',z,'Hstatic',z);
  else
    Ix = sop(I,[ii,1]); Iy = sop(I,[ii,2]); Iz = sop(I,[ii,3]);
    s = 1;
  end
  Ix = full(Ix); Iy = full(Iy); Iz = full(Iz);
  % Nuclear Zeeman interaction -gn*muN*B*sigma*I, with the chemical
  % shielding tensor sigma (1 = no shielding) in the molecular frame
  if Sys.fullsigma
    sigma = Sys.sigma((iNuc-1)*3+(1:3),:);
  else
    R_CS2M = erot(Sys.sigmaFrame(iNuc,:)).';
    sigma = R_CS2M*diag(Sys.sigma(iNuc,:))*R_CS2M.';
  end
  pre = -Sys.gn(iNuc)*Sys.gnscale(iNuc)*nmagn/1e3/planck/1e6;  % MHz/mT
  NucHams(s).Hnzx = NucHams(s).Hnzx + pre*(sigma(1,1)*Ix + sigma(1,2)*Iy + sigma(1,3)*Iz);
  NucHams(s).Hnzy = NucHams(s).Hnzy + pre*(sigma(2,1)*Ix + sigma(2,2)*Iy + sigma(2,3)*Iz);
  NucHams(s).Hnzz = NucHams(s).Hnzz + pre*(sigma(3,1)*Ix + sigma(3,2)*Iy + sigma(3,3)*Iz);
  if Sys.fullA
    A = Sys.A((iNuc-1)*3+(1:3),:);
  else
    if isfield(Sys,'AFrame')
      R_A2M = erot(Sys.AFrame(iNuc,:)).';
    else
      R_A2M = eye(3);
    end
    A = R_A2M*diag(Sys.A(iNuc,:))*R_A2M.';
    A = (A+A.')/2;
  end
  NucHams(s).Hhfx = NucHams(s).Hhfx + A(1,1)*Ix + A(1,2)*Iy + A(1,3)*Iz;
  NucHams(s).Hhfy = NucHams(s).Hhfy + A(2,1)*Ix + A(2,2)*Iy + A(2,3)*Iz;
  NucHams(s).Hhfz = NucHams(s).Hhfz + A(3,1)*Ix + A(3,2)*Iy + A(3,3)*Iz;
  if Sys.I(iNuc)>=1
    if Sys.fullQ
      Q = Sys.Q((iNuc-1)*3+(1:3),:);
    else
      if isfield(Sys,'QFrame')
        R_Q2M = erot(Sys.QFrame(iNuc,:)).';
      else
        R_Q2M = eye(3);
      end
      Q = R_Q2M*diag(Sys.Q(iNuc,:))*R_Q2M.';
      Q = (Q+Q.')/2;
    end
    NucHams(s).Hstatic = NucHams(s).Hstatic + ...
      Ix*(Q(1,1)*Ix + Q(1,2)*Iy + Q(1,3)*Iz) + ...
      Iy*(Q(2,1)*Ix + Q(2,2)*Iy + Q(2,3)*Iz) + ...
      Iz*(Q(3,1)*Ix + Q(3,2)*Iy + Q(3,3)*Iz);
  end
end

% Nuclear-nuclear couplings I1*nn*I2, the same in both electron manifolds.
% The caller ensures that all coupled nuclei are in shfNuclei and that
% perNucleus is false.
for iPair = 1:size(nnPairs,1)
  J = nnTensors{iPair};
  i1 = find(shfNuclei==nnPairs(iPair,1));
  i2 = find(shfNuclei==nnPairs(iPair,2));
  for c1 = 1:3
    I1 = full(sop(I,[i1,c1]));
    for c2 = 1:3
      NucHams(1).Hstatic = NucHams(1).Hstatic + J(c1,c2)*I1*full(sop(I,[i2,c2]));
    end
  end
end
end


%===============================================================================
% pathwaySignal  Signal over the linearly incremented dimensions (kind 1)
%
%   [y,rates,nOff] = pathwaySignal(E,seq,Rel,productRule,expandFactor)
%
%   Sums the signal over all entries, resonance offsets and pathways. Along
%   the binned dimensions (seq.binned), the peaks of each pathway are binned
%   in the frequency domain (sf_peaks) and Fourier transformed. Along the
%   stepped dimensions, the signal is computed point by point: at each
%   point, the incremented delays have fixed lengths (steppedSignal). A
%   transient without binned dimensions is computed by transientSignal. With
%   ideal pulses, the average over the inhomogeneous line is exact where
%   the signal is neither binned nor integrated (stepped points, product
%   rule), see the header of sf_engine_subspace.
%
%   Input:
%     E             entries, see the header of sf_engine_subspace
%     seq           parsed sequence, from sf_parsesequence, with the field
%                   binned (true for each binned kind-1 dimension)
%     Rel           relaxation, with fields T1, T2 (µs, Inf: no relaxation)
%                   and on (true/false)
%     productRule   true: multiply the signals of the nuclear subspaces
%     expandFactor  the binning buffers are 2^expandFactor times longer
%                   than the signal, along each binned dimension
%
%   Output:
%     y      signal: scalar (no increments), row vector (1 dimension) or
%            array with one array dimension per kind-1 dimension; with
%            separate pathways, see transientSignal
%     rates  distinct decay rates (1/µs) of the pathways, one row per group
%            of pathways and one column per kind-1 dimension
%     nOff   number of resonance offsets (largest over the points)
function [y,rates,nOff] = pathwaySignal(E,seq,Rel,productRule,expandFactor)

nOff = 1;
N = seq.N;
nP = seq.nPathways;
nDims = numel(seq.kind1Dims);

% Relaxation: fixed decay factor per pathway and decay rates per dimension;
% pathways with the same rates share a buffer. Only delays with relaxation
% on (Opt.Relaxation) contribute: tRelax, and incSchemeRelax for the
% incremented delays. The decay rate along a dimension is the sum of the
% rates of the incremented intervals, each weighted with how fast it gets
% longer.
coh = seq.co~=0;
rateInt = zeros(nP,N);
if Rel.on
  rateInt(coh) = 1/Rel.T2;
  rateInt(~coh) = 1/Rel.T1;
end
fixedDecay = exp(-rateInt*seq.tRelax.');
pRates = rateInt*seq.incSchemeRelax;
[rates,~,group] = unique(pRates,'rows');
nGroups = size(rates,1);
pref = seq.pathwayprefactor(:).*fixedDecay;

% Decay rate (1/µs) of the detected electron coherence, for the integral over
% the detection window (detectionOperator)
seq.detDecayRate = 0;
if Rel.on && seq.detRelaxed, seq.detDecayRate = 1/Rel.T2; end

% Transient without binned dimensions
if ~isempty(seq.transientAxis) && ~any(seq.binned)
  [y,nOff] = transientSignal(E,seq,pref,pRates);
  return
end

% Finite pulses, only stepped dimensions: a transient with a single point.
% This computes the pulse propagators once for all points.
if seq.finitePulses && nDims>0 && ~any(seq.binned)
  s = seq;
  s.kind1Dims(end+1) = numel(seq.kind)+1;
  s.incScheme(:,end+1) = (1:N).'==N;
  s.incSchemeRelax(:,end+1) = 0;
  s.dt(end+1) = 0;
  s.nPointsInc(end+1) = 1;
  s.binned(end+1) = false;
  [y,nOff] = transientSignal(E,s,pref,[pRates zeros(nP,1)]);
  if nDims==1, y = y(:).'; end
  return
end

% Stepped dimensions: point by point, with fixed delays at each point
if any(~seq.binned) && ~productRule
  [y,nOff] = steppedSignal(E,seq,Rel,expandFactor);
  return
end

% Binned dimensions: incremented intervals and their incrementation scheme
incIntervals = find(any(seq.incScheme~=0,2)).';
incScheme = seq.incScheme(incIntervals,:);

% Buffers
if nDims>0
  nPointsF = 2^expandFactor*seq.nPointsInc;
  if nDims==1, siz = [1 nPointsF]; else, siz = nPointsF; end
end

nSub = numel(E.Ea);
[t0,tStep] = netCoherenceTimes(seq);
sigma = E.offWidth/(2*sqrt(log(2)));  % 1/e half width of the line (MHz)
if productRule
  % per pathway and subspace, time domain products, per entry
  y = 0;
  stepped = ~any(seq.binned);
  for e = 1:E.nE
    for p = 1:nP
      td_ = 1;
      for s = 1:nSub
        Ed = entrySlice(E,s,e);
        % the electron resonance offset enters once (ideal pulses only)
        if s==1, Ed = addOffsets(Ed,Ed.offCenter); end
        if stepped
          % point by point, with fixed delays at each point
          td1 = zeros([seq.nPointsInc 1 1]);
          for iPt = 1:numel(td1)
            sk = fixDelays(seq,1:nDims,stepsAtPoint(seq.nPointsInc,iPt));
            [~,D] = evaluatePathways(Ed,sk,p,[]);
            td1(iPt) = trace(D);
          end
          if nDims==1, td1 = td1.'; end
          if s==1, td1 = td1*pref(p)*E.w(e); end
          td_ = td_.*td1;
          continue
        end
        [G,D,BL,BR] = evaluatePathways(Ed,seq,p,[]);
        if s==1, G = G*pref(p)*E.w(e); end
        buff = complex(zeros(siz));  % sf_peaks adds to it in place
        sf_peaks(buff,seq.dt,incScheme,seq.idxFreeL(p,incIntervals),seq.idxFreeR(p,incIntervals),...
          Ed.Ea,Ed.Eb,G,D,BL{:},BR{:});
        if nDims==1
          td1 = ifft(buff)*numel(buff);
          td1 = td1(1:seq.nPointsInc);
        else
          td1 = ifft2(buff)*numel(buff);
          td1 = td1(1:seq.nPointsInc(1),1:seq.nPointsInc(2));
        end
        td_ = td_.*td1;
      end
      % exact average over the inhomogeneous line (ideal pulses), with the
      % net electron coherence time Tnet at each point
      Tnet = t0(p);
      if nDims>0, Tnet = Tnet + tStep(p,1)*(0:seq.nPointsInc(1)-1); end
      if nDims>1, Tnet = Tnet.' + tStep(p,2)*(0:seq.nPointsInc(2)-1); end
      td_ = td_.*exp(-(pi*sigma(e)*Tnet).^2);
      td_ = applyDecay(td_,rates(group(p),:),seq);
      y = y + td_;
    end
  end
  return
end

% Without product rule: one subspace
if nDims>0
  % complex buffers, one per group; sf_peaks adds to them in place
  buffers = cell(1,nGroups);
  for iG = 1:nGroups
    buffers{iG} = complex(zeros(siz));
  end
else
  yScalar = zeros(1,nGroups);
end

n = size(E.Ea{1},1);
chunk = max(1,floor(4e6/n^2));
% Average over the inhomogeneous line: exact for ideal pulses at a single
% point (exp(-(pi*sigma*Tnet)^2) per pathway and entry), unless the signal
% is integrated, since Tnet changes during detection; otherwise over the
% offsets from offsetQuadrature. With ideal pulses, refocused pathways
% do not depend on the offset: they are evaluated once, with weight 1.
exactLineAverage = ~seq.finitePulses && nDims==0 && seq.tIntegrate==0;
if exactLineAverage
  offsets = 0; offsetWeights = 1;
else
  [offsets,offsetWeights] = offsetQuadrature(seq,E.offWidth,E.offsetTolerance);
end
nOff = numel(offsets);
offsetFree = ~seq.finitePulses & refocusedPathways(seq);
chunks = entryChunks(E,chunk);
for iChunk = 1:numel(chunks)
  ec = chunks{iChunk};
  Ed0 = entrySlice(E,1,ec);
  for iOff = 1:nOff
    Ed = addOffsets(Ed0,Ed0.offCenter + offsets(iOff)*sigma(ec));
    if seq.tIntegrate>0, Ed.Det = detectionOperator(Ed,seq); end
    if seq.finitePulses
      PulseSub = finitePulsePropagators(Ed,seq);
    else
      PulseSub = [];
    end
    memo = struct('keys',{{}},'vals',{{}});
    for p = 1:nP
      if offsetFree(p)
        if iOff>1, continue; end
        wOff = 1;
      else
        wOff = offsetWeights(iOff);
      end
      [G,D,BL,BR,memo] = evaluatePathways(Ed,seq,p,PulseSub,memo);
      wp = pref(p)*wOff*reshape(Ed.w,1,1,[]);
      if exactLineAverage
        wp = wp.*reshape(exp(-(pi*sigma(ec)*t0(p)).^2),1,1,[]);
      end
      if nDims==0
        % no increments: G is the identity, signal = trace(D)
        v = sum(diag3(D).*reshape(wp,1,[]),'all');
        yScalar(group(p)) = yScalar(group(p)) + v;
      else
        G = G.*wp;
        iG = group(p);
        buff = buffers{iG};  % shares its data with buffers{iG}
        % manifolds of the incremented free evolutions of this pathway, and
        % the transfer matrices between them, for one entry at a time
        iL = seq.idxFreeL(p,incIntervals); iR = seq.idxFreeR(p,incIntervals);
        ML = cell(1,numel(BL)); MR = cell(1,numel(BR));
        for k = 1:numel(ec)
          for m = 1:numel(BL)
            ML{m} = BL{m}(:,:,k);
            MR{m} = BR{m}(:,:,k);
          end
          sf_peaks(buff,seq.dt,incScheme,iL,iR,Ed.Ea(:,k),Ed.Eb(:,k),G(:,:,k),D(:,:,k),ML{:},MR{:});
        end
      end
    end
  end
end

% Inverse Fourier transform, decays
if nDims==0
  y = sum(yScalar);
  return
end
y = 0;
for iG = 1:nGroups
  buff = buffers{iG};
  if nDims==1
    td_ = ifft(buff)*numel(buff);
    td_ = td_(1:seq.nPointsInc);
  else
    td_ = ifft(buff,[],1);
    td_ = ifft(td_(1:seq.nPointsInc(1),:),[],2);
    td_ = td_(:,1:seq.nPointsInc(2))*numel(buff);
  end
  y = y + applyDecay(td_,rates(iG,:),seq);
end

end

%-------------------------------------------------------------------------------
% chooseBinning  Binned or stepped computation of each kind-1 dimension
%
%   binnedDims = chooseBinning(OptBinning,seq,nStates,nEntries,productRule)
%
%   Along a binned dimension, the peaks of each pathway are binned in the
%   frequency domain (sf_peaks). With K incremented intervals, a pathway
%   has nStates^(2K) peaks per entry, independent of the number of points.
%   Along a stepped dimension, the signal is computed point by point, with
%   fixed delays at each point (steppedSignal); this is exact and costs a
%   pathway evaluation per point.
%
%   With 'auto', no dimension is binned if all kind-1 dimensions together
%   have at most 64 points (exact, cheap), or if there is a transient: it
%   oscillates at the resonance offsets, for which binning is inaccurate
%   (errors up to 10%), and transientSignal is exact and fast. Otherwise,
%   of the possible choices (binningProblem), the one with the smallest
%   estimated run time is used (binningCost).
%
%   Input:
%     OptBinning   Opt.Binning: 'auto', true or false for all kind-1
%                  dimensions, or one true/false per dimension of the
%                  experiment (Exp.nPoints), then the transient (if any)
%     seq          parsed sequence
%     nStates      number of nuclear states (largest subspace)
%     nEntries     number of entries
%     productRule  true: product rule
%
%   Output:
%     binnedDims   true for each binned dimension of the experiment, 1 x
%                  numel(seq.kind)
function binnedDims = chooseBinning(OptBinning,seq,nStates,nEntries,productRule)

nDimsExp = numel(seq.kind);
kind1 = seq.kind1Dims;
binnedDims = false(1,nDimsExp);

if ischar(OptBinning) || isstring(OptBinning)
  if ~strcmp(OptBinning,'auto')
    error('Opt.Binning must be ''auto'', true, false, or one true/false per dimension.');
  end
  % few points, or a transient: no binning (exact)
  if prod(seq.nPointsInc)<=64 || ~isempty(seq.transientAxis), return; end
  % all choices of binned kind-1 dimensions
  best = Inf;
  for c = 0:2^numel(kind1)-1
    binned = logical(bitget(c,1:numel(kind1)));
    if ~isempty(binningProblem(seq,binned,productRule)), continue; end
    cost = binningCost(seq,binned,nStates,nEntries);
    if cost<best
      best = cost;
      binnedDims(:) = false;
      binnedDims(kind1(binned)) = true;
    end
  end
  return
end

% user choice: one value for all kind-1 dimensions, or one per dimension
if ~(islogical(OptBinning) || isnumeric(OptBinning)) || ...
    ~(isscalar(OptBinning) || numel(OptBinning)==nDimsExp)
  error('Opt.Binning must be ''auto'', true, false, or one true/false per dimension (%d).',nDimsExp);
end
if isscalar(OptBinning)
  binnedDims(kind1) = logical(OptBinning);
else
  binnedDims = logical(OptBinning(:).');
  notDelays = find(binnedDims & seq.kind~=1);
  if ~isempty(notDelays)
    error('Opt.Binning: dimension %d does not change delays linearly and cannot be binned.',notDelays(1));
  end
end
msg = binningProblem(seq,binnedDims(kind1),productRule);
if ~isempty(msg)
  error('Opt.Binning: %s.',msg);
end

end

%-------------------------------------------------------------------------------
% binningProblem  Why a choice of binned dimensions is not possible
%
%   msg = binningProblem(seq,binned,productRule)
%
%   Binning is limited to 2 dimensions and to K <= 4 incremented intervals
%   (nStates^(2K) peaks per pathway and entry). With the product rule, all
%   dimensions are binned or none.
%
%   Input:
%     seq          parsed sequence
%     binned       true for each binned kind-1 dimension
%     productRule  true: product rule
%
%   Output:
%     msg          the reason, '' if the choice is possible
function msg = binningProblem(seq,binned,productRule)
msg = '';
K = sum(any(seq.incScheme(:,binned)~=0,2));
if sum(binned)>2
  msg = 'at most 2 dimensions can be binned';
elseif K>4
  msg = sprintf(['binning is limited to 4 incremented intervals, but the binned ' ...
    'dimensions change %d intervals; compute a dimension point by point (false)'],K);
elseif productRule && any(binned) && ~all(binned)
  msg = 'with Opt.ProductRule, all dimensions must be binned or all computed point by point';
end
end

%-------------------------------------------------------------------------------
% binningCost  Estimated run time of a choice of binned dimensions
%
%   cost = binningCost(seq,binned,nStates,nEntries)
%
%   Model of the run time of pathwaySignal per pathway. The signal is
%   evaluated once for each point of the stepped dimensions (once if none
%   is stepped):
%   - evaluating the pathway: cPoint + nEntries*(cEntry0 + cEntry*nStates^3)
%     (matrix products of the transfer matrices)
%   - with binned dimensions, in addition: cBin (Fourier transform) and,
%     per entry, cCall + cPeak*nStates^(2K) for K binned intervals
%   The constants were fitted to saffron run times (2026-11-13; 1D and 2D
%   ESEEM, HYSCORE, Carr-Purcell and 2D-CP with 1 to 4 protons; MATLAB
%   R2024b, Windows). Only their ratios matter for the choice. The model
%   picks the faster method wherever the two differ by more than about 2x.
%
%   Input:
%     seq       parsed sequence
%     binned    true for each binned kind-1 dimension
%     nStates   number of nuclear states
%     nEntries  number of entries
%
%   Output:
%     cost      estimated run time per pathway (s)
function cost = binningCost(seq,binned,nStates,nEntries)
cPoint = 8e-4;    % s, evaluating a pathway at a point
cEntry0 = 7e-6;   % s, per entry
cEntry = 7e-9;    % s, per entry and nStates^3
cBin = 1e-3;      % s, Fourier transform of the binned buffer
cCall = 1.2e-5;   % s, one sf_peaks call (one entry)
cPeak = 8e-9;     % s, one peak
K = sum(any(seq.incScheme(:,binned)~=0,2));
perPoint = cPoint + nEntries*(cEntry0 + cEntry*nStates^3);
if any(binned)
  perPoint = perPoint + cBin + nEntries*(cCall + cPeak*nStates^(2*K));
end
cost = prod(seq.nPointsInc(~binned))*perPoint;
end

%-------------------------------------------------------------------------------
% steppedSignal  Signal along the stepped kind-1 dimensions, point by point
%
%   [y,nOff] = steppedSignal(E,seq,Rel,expandFactor)
%
%   At each point along the stepped dimensions, the incremented delays have
%   fixed lengths, so the sequence is an ordinary one with only the binned
%   dimensions left. Its signal over the binned dimensions is computed by
%   pathwaySignal. Exact along the stepped dimensions.
%
%   Input:
%     E, seq, Rel, expandFactor   see pathwaySignal
%
%   Output:
%     y     signal, with one array dimension per kind-1 dimension, row
%           vector for a single dimension
%     nOff  number of resonance offsets (largest over the points)
function [y,nOff] = steppedSignal(E,seq,Rel,expandFactor)

stepDims = find(~seq.binned);
nPointsStep = seq.nPointsInc(stepDims);
y = zeros([seq.nPointsInc 1 1]);
at = repmat({':'},1,numel(seq.nPointsInc));  % position in y: all binned points
nOff = 1;
for iPt = 1:prod(nPointsStep)
  k = stepsAtPoint(nPointsStep,iPt);
  s = fixDelays(seq,stepDims,k);
  [yPt,~,nOffPt] = pathwaySignal(E,s,Rel,false,expandFactor);
  at(stepDims) = num2cell(k+1);
  y(at{:}) = yPt;
  nOff = max(nOff,nOffPt);
end
if isscalar(seq.nPointsInc), y = y.'; end  % row vector

end

%-------------------------------------------------------------------------------
% transientSignal  Transient after the last pulse
%
%   [y,nOff] = transientSignal(E,seq,pref,pRates)
%
%   After the last pulse, the density matrix block rho between the manifolds
%   b and a (electron coherence order -1) evolves freely: its element (i,j)
%   oscillates with the energy difference Eb(i)-Ea(j). Detection of S+, with
%   the overlaps M(j,i) = <a_j|b_i>, gives
%
%     V(t) = sum_ij rho(i,j)*M(j,i)*exp(-2i*pi*(Eb(i)-Ea(j))*t)
%
%   with t from the start of the detection window. This is exact. The pulses
%   and delays before the window are evaluated once for all t.
%
%   Other incremented delays have a fixed length at each of their points.
%   The propagators of the pulses and the free evolution during detection
%   do not depend on them, and are computed once for all points.
%
%   Average over the inhomogeneous line: with ideal pulses, it is
%   exp(-(pi*sigma*Tnet)^2) for a pathway with the net electron coherence
%   time Tnet at t. With finite pulses, rho depends on the resonance offset,
%   and the sum is over the offsets from offsetQuadrature.
%
%   Echo integration (seq.tIntegrate) with finite pulses uses a transient
%   with a single point (see pathwaySignal), with the operator from
%   detectionOperator instead of M.
%
%   During detection, all pathways evolve in the same way, except for this
%   decay with Tnet. So the rho of pathways with equal Tnet are added up
%   before detection (all pathways, if there is no such decay). To get the
%   signals of the pathways separately (seq.outputPathways), only the rho of
%   pathways with the same coherence orders are added up. These pathways
%   differ in the alpha and beta populations.
%
%   Input:
%     E, seq   see pathwaySignal; the transient is the last kind-1
%              dimension of seq
%     pref     amplitude of each pathway at the first point, with the
%              relaxation until the start of the window, nPathways x 1
%     pRates   decay rates (1/µs) of each pathway, nPathways x nDims
%
%   Output:
%     y     signal, with one array dimension per kind-1 dimension, row
%           vector for a single dimension. With seq.outputPathways, these
%           pathways are an additional last dimension.
%     nOff  number of resonance offsets
function [y,nOff] = transientSignal(E,seq,pref,pRates)

separatePathways = isfield(seq,'outputPathways');
if separatePathways, nOutputs = size(seq.outputPathways,1); else, nOutputs = 1; end

nT = seq.nPointsInc(end);
t = (0:nT-1)*seq.dt(end);  % detection times (µs), from the start of the window
sigma = E.offWidth/(2*sqrt(log(2)));  % 1/e half width of the line (MHz)

if seq.finitePulses
  [offsets,offsetWeights] = offsetQuadrature(seq,E.offWidth,E.offsetTolerance);
else
  offsets = 0; offsetWeights = 1;
end
nOff = numel(offsets);
lineDecay = ~seq.finitePulses && any(sigma>0);  % decay with Tnet

% At each point of the other dimensions: sequence with fixed delays,
% pathway amplitudes with relaxation until the start of the window, and
% groups of pathways with equal net coherence time Tnet at this start, or
% one group per output pathway
stepDims = 1:numel(seq.nPointsInc)-1;
nPointsStep = seq.nPointsInc(stepDims);
nPts = prod(nPointsStep);
[t0,tStep] = netCoherenceTimes(seq);
points = cell(1,nPts);
for iPt = 1:nPts
  k = stepsAtPoint(nPointsStep,iPt);
  s = fixDelays(seq,stepDims,k);
  s.amplitude = pref.*exp(-pRates(:,stepDims)*(k.*seq.dt(stepDims)).');
  if separatePathways
    [~,s.group] = ismember(seq.co,seq.outputPathways,'rows');
    s.Tnet = seq.outputPathways*s.t.';  % coherence orders times evolution times
  elseif lineDecay
    [s.Tnet,~,s.group] = uniquetol(t0 + tStep(:,stepDims)*k.',1e-12);
  else
    s.Tnet = 0;  % not used
    s.group = ones(seq.nPathways,1);
  end
  points{iPt} = s;
end

y = zeros(nPts,nT,nOutputs);
n = size(E.Ea{1},1);
chunks = entryChunks(E,max(1,floor(2e6/(n*max(n,nT)))));
for iChunk = 1:numel(chunks)
  ec = chunks{iChunk};
  Ed0 = entrySlice(E,1,ec);
  Ed0 = addOffsets(Ed0,Ed0.offCenter);
  w = reshape(Ed0.w,1,1,[]);
  sigma_ = reshape(sigma(ec),1,1,[]);

  % free evolution of the two manifolds during detection (n x nT x K), at
  % the center of the line
  evolveA = exp(+2i*pi*Ed0.Ea3.*t);
  evolveB = exp(-2i*pi*Ed0.Eb3.*t);

  for iOff = 1:nOff
    offset = offsets(iOff)*sigma_;  % MHz, from the center of the line
    Ed = addOffsets(Ed0,offset(:).');
    PulseSub = [];
    if seq.finitePulses, PulseSub = finitePulsePropagators(Ed,seq); end
    offsetPhase = exp(2i*pi*offset.*t);  % the offset shifts all Eb-Ea by -offset
    if seq.tIntegrate>0, Ed.Det = detectionOperator(Ed,seq); end
    overlap = permute(Ed.Det,[2 1 3]);  % M(j,i), or its integral

    for iPt = 1:nPts
      s = points{iPt};
      rho = cell(1,numel(s.Tnet));  % one per group of pathways
      rho(:) = {0};
      memo = [];
      contributing = find(s.amplitude~=0).';  % some vanish at some points
      for p = contributing
        [rhop,~,~,~,memo] = evaluatePathways(Ed,s,p,PulseSub,memo);
        rho{s.group(p)} = rho{s.group(p)} + s.amplitude(p)*rhop;
      end
      for g = unique(s.group(contributing)).'
        V = sum(evolveB.*pagemtimes(rho{g}.*overlap,evolveA),1);  % 1 x nT x K
        V = w.*V.*offsetPhase;
        if lineDecay
          % the detected coherence has order -1, so Tnet decreases with t
          V = V.*exp(-(pi*sigma_.*(s.Tnet(g)-t)).^2);
        end
        if separatePathways, iOut = g; else, iOut = 1; end
        y(iPt,:,iOut) = y(iPt,:,iOut) + offsetWeights(iOff)*sum(V,3);
      end
    end
  end
end

% Relaxation of the detected electron coherence, the same for all pathways
y = y.*exp(-pRates(1,end)*t);

if separatePathways
  y = reshape(y,[seq.nPointsInc nOutputs]);
elseif numel(stepDims)>1
  y = reshape(y,seq.nPointsInc);
end

end

%-------------------------------------------------------------------------------
% fixDelays  Sequence at a point along some kind-1 dimensions
%
%   s = fixDelays(seq,dims,k)
%
%   Lengthens the intervals by k steps along the kind-1 dimensions dims and
%   removes these dimensions: in s, the delays at this point are ordinary
%   delays with fixed lengths.
%
%   Input:
%     seq   parsed sequence
%     dims  kind-1 dimensions (indices into seq.kind1Dims)
%     k     number of steps along each of them, 0-based
%
%   Output:
%     s     sequence with fixed delays along dims
function s = fixDelays(seq,dims,k)
s = seq;
stepTime = k(:).*seq.dt(dims).';  % time (µs) along each dimension
s.t = seq.t + (seq.incScheme(:,dims)*stepTime).';
s.tRelax = seq.tRelax + (seq.incSchemeRelax(:,dims)*stepTime).';
keep = setdiff(1:numel(seq.kind1Dims),dims);
s.kind1Dims = seq.kind1Dims(keep);
s.incScheme = seq.incScheme(:,keep);
s.incSchemeRelax = seq.incSchemeRelax(:,keep);
s.dt = seq.dt(keep);
s.nPointsInc = seq.nPointsInc(keep);
if isfield(seq,'binned'), s.binned = seq.binned(keep); end
end

%-------------------------------------------------------------------------------
% stepsAtPoint  Number of steps along each dimension at a point of a grid
%
%   k = stepsAtPoint(nPoints,iPt)
%
%   Input:
%     nPoints  number of points along each dimension
%     iPt      linear index of the point (1-based, first dimension fastest)
%
%   Output:
%     k        number of steps along each dimension, 0-based, row vector
function k = stepsAtPoint(nPoints,iPt)
k = cell(1,numel(nPoints));
if isempty(k), k = zeros(1,0); return; end
[k{:}] = ind2sub([nPoints 1],iPt);
k = [k{:}]-1;
end

%-------------------------------------------------------------------------------
% applyDecay  Apply relaxation decays along the incremented dimensions
%
%   td = applyDecay(td,rate,seq)
%
%   Input:
%     td    time-domain signal, row vector (1 dimension) or matrix (2 dimensions)
%     rate  decay rate (1/µs) of each dimension
%     seq   parsed sequence; uses dt, nPointsInc
%
%   Output:
%     td    signal with the decays applied
function td = applyDecay(td,rate,seq)
if all(rate==0), return; end
if numel(seq.nPointsInc)==1
  td = td.*exp(-rate(1)*seq.dt(1)*(0:seq.nPointsInc-1));
else
  d1 = exp(-rate(1)*seq.dt(1)*(0:seq.nPointsInc(1)-1)).';
  d2 = exp(-rate(2)*seq.dt(2)*(0:seq.nPointsInc(2)-1));
  td = td.*(d1*d2);
end
end

%-------------------------------------------------------------------------------
% entrySlice  Extract the data of some entries for one subspace
%
%   Ed = entrySlice(E,s,ec)
%
%   Input:
%     E   entries, see the header of sf_engine_subspace
%     s   subspace index
%     ec  entry indices
%
%   Output:
%     Ed  data of the entries, in page form (n x 1 x K, n x n x K), see the
%         header of sf_engine_subspace
function Ed = entrySlice(E,s,ec)
K = numel(ec);
n = size(E.Ea{s},1);
Ed.Ea = E.Ea{s}(:,ec);
Ed.Eb = E.Eb{s}(:,ec);
Ed.Ea3 = reshape(Ed.Ea,n,1,K);
Ed.Eb3 = reshape(Ed.Eb,n,1,K);
Ed.M = E.M{s}(:,:,ec);
Ed.Mt = pagectranspose(Ed.M);
Ed.Det = Ed.M;
Ed.w = E.w(ec);
Ed.dE0 = E.dE0(ec);
Ed.offCenter = E.offCenter(ec);
Ed.offWidth = E.offWidth(ec);
if isempty(E.moment)
  Ed.moment = [];
else
  Ed.moment = E.moment(ec);
end
Ed.n = n;
Ed.K = K;
% For field-reversed partners (E.rev, appended after the original entries):
% position of the original entry in this slice, 0 if not present
Ed.original = zeros(1,K);
rev = E.rev(ec);
if any(rev)
  [found,loc] = ismember(ec(rev)-E.nE/2,ec);
  idx = find(rev);
  Ed.original(idx(found)) = loc(found);
end
end

%-------------------------------------------------------------------------------
% entryChunks  Divide the entries into chunks
%
%   chunks = entryChunks(E,chunkSize)
%
%   Field-reversed partners go into the same chunk as their original
%   entries.
%
%   Input:
%     E          entries, see the header of sf_engine_subspace
%     chunkSize  maximum number of entries per chunk
%
%   Output:
%     chunks     cell array of vectors of entry indices
function chunks = entryChunks(E,chunkSize)
if any(E.rev)
  nOriginal = E.nE/2;
  chunkSize = max(1,floor(chunkSize/2));
  starts = 1:chunkSize:nOriginal;
  chunks = cell(1,numel(starts));
  for c = 1:numel(starts)
    ec = starts(c):min(starts(c)+chunkSize-1,nOriginal);
    chunks{c} = [ec ec+nOriginal];
  end
else
  starts = 1:chunkSize:E.nE;
  chunks = cell(1,numel(starts));
  for c = 1:numel(starts)
    chunks{c} = starts(c):min(starts(c)+chunkSize-1,E.nE);
  end
end
end

%-------------------------------------------------------------------------------
% addOffsets  Shift entry energies by their electron resonance offsets
%
%   Ed = addOffsets(Ed,offsets)
%
%   Gives the entry data in the frame rotating at Exp.mwFreq. Free evolution
%   and pulses both use the shifted energies.
%
%   Input:
%     Ed       entry data, from entrySlice
%     offsets  electron resonance offset of each entry (MHz, including the
%              offset within the inhomogeneous line), 1 x K
%
%   Output:
%     Ed       entry data, with the energies of the two manifolds shifted
%              by +offsets/2 (a) and -offsets/2 (b)
function Ed = addOffsets(Ed,offsets)
Ed.Ea = Ed.Ea + offsets/2;
Ed.Eb = Ed.Eb - offsets/2;
Ed.Ea3 = reshape(Ed.Ea,Ed.n,1,Ed.K);
Ed.Eb3 = reshape(Ed.Eb,Ed.n,1,Ed.K);
end

%-------------------------------------------------------------------------------
% refocusedPathways  Find the pathways that refocus at the detection point
%
%   refocused = refocusedPathways(seq)
%
%   A pathway refocuses at the detection point, for every point of the
%   incremented delays, if it has zero net electron coherence time over the
%   free evolution (also during RF pulses) and in each incremented
%   dimension. With ideal pulses, its signal does not depend on the
%   resonance offset. If the signal is integrated over a detection window,
%   no pathway is refocused during the whole window.
%
%   Input:
%     seq        parsed sequence; uses t, tIntegrate and the fields used by
%                netCoherenceTimes
%
%   Output:
%     refocused  true for each refocused pathway, nPathways x 1
function refocused = refocusedPathways(seq)
[t0,tStep] = netCoherenceTimes(seq);
refocused = abs(t0)<=1e-12*max([1 seq.t]) & all(tStep==0,2) & seq.tIntegrate==0;
end

%-------------------------------------------------------------------------------
% netCoherenceTimes  Net electron coherence time of each pathway
%
%   [t0,tStep] = netCoherenceTimes(seq)
%
%   The net electron coherence time of a pathway is the sum of the free
%   evolution times (also during RF pulses), each multiplied by the
%   electron coherence order of its interval. It changes linearly with the
%   increments of the incremented delays.
%
%   Input:
%     seq    parsed sequence; uses co, t, isRF, Pulse, incScheme, dt, nPointsInc
%
%   Output:
%     t0     net coherence time (µs) at the first point, nPathways x 1
%     tStep  change (µs) per increment, nPathways x nDims
function [t0,tStep] = netCoherenceTimes(seq)
tFree = seq.t + seq.isRF.*[seq.Pulse.tp];
t0 = seq.co*tFree(:);
nDims = numel(seq.nPointsInc);
tStep = zeros(numel(t0),nDims);
for d = 1:nDims
  tStep(:,d) = seq.co*seq.incScheme(:,d)*seq.dt(d);
end
end

%-------------------------------------------------------------------------------
% offsetQuadrature  Offsets and weights for the average over the EPR line
%
%   [x,w] = offsetQuadrature(seq,offWidth,tol)
%
%   Gives the resonance offsets and weights for averaging the signal over
%   the inhomogeneous EPR line, with as few offsets as the accuracy tol
%   allows for the timing of the sequence. If the signal
%   does not depend on the offset (no inhomogeneous line, or ideal pulses
%   with all pathways refocused at the detection point), it gives a single
%   offset.
%
%   Method: the offsets of each entry have a Gaussian distribution,
%   offCenter + x*sigma with weight exp(-x^2), where sigma =
%   offWidth/(2*sqrt(log(2))) is the 1/e half width. The trapezoid rule
%   samples x over |x| <= X with step h. X and h are chosen so that each of
%   the two errors is of the order of tol times the signal amplitude:
%   - Truncation: the weight beyond X is erfc(X), so X = erfcinv(tol).
%   - Aliasing: the step h*sigma (MHz) adds copies of the signal of each
%     pathway at net electron coherence times shifted by 1/(h*sigma). The
%     signal extends over |t| <= Teff, the longest net coherence time of
%     the free evolution plus the total length of the finite pulses (whose
%     propagators vary with the offset on the scale of 1/tp). The decay
%     exp(-(pi*sigma*t)^2) of the line widens this to Teff + c/(pi*sigma),
%     with c = sqrt(log(1/tol)). So h <= 1/(sigma*Teff + c/pi), for the
%     largest sigma.
%
%   Input:
%     seq       parsed sequence; uses finitePulses, isRF, Pulse, nPointsInc,
%               tIntegrate and the fields used by netCoherenceTimes
%     offWidth  FWHM (MHz) of the offset distribution of each entry, 1 x nE
%     tol       error target (Opt.OffsetTolerance)
%
%   Output:
%     x    offsets in units of sigma, 1 x nOff
%     w    weights, 1 x nOff, sum 1
function [x,w] = offsetQuadrature(seq,offWidth,tol)
sigma = max([offWidth 0])/(2*sqrt(log(2)));  % largest 1/e half width (MHz)
offsetDependent = seq.finitePulses | ~refocusedPathways(seq);
if sigma==0 || ~any(offsetDependent)
  x = 0; w = 1;
  return
end

% Net electron coherence time of each pathway: from t0 at the first point,
% it changes linearly by dT over the range of each incremented dimension,
% so its extremes are tMin and tMax
[t0,tStep] = netCoherenceTimes(seq);
t0 = t0(offsetDependent);
dT = tStep(offsetDependent,:).*(seq.nPointsInc(:).'-1);
tMin = t0 + sum(min(dT,0),2) - seq.tIntegrate;  % decreases during detection (order -1)
tMax = t0 + sum(max(dT,0),2);
tp = [seq.Pulse.tp];
Teff = max(abs([tMin; tMax])) + sum(tp(~seq.isRF & ~[seq.Pulse.ideal]));

% Trapezoid rule
X = erfcinv(tol);
c = sqrt(log(1/tol));
nHalf = ceil(X*(sigma*Teff + c/pi));  % from h <= 1/(sigma*Teff + c/pi)
x = linspace(-X,X,2*nHalf+1);
w = exp(-x.^2);
w([1 end]) = w([1 end])/2;
w = w/sum(w);  % offset-independent signals exact (error erfc(X) otherwise)
end

%-------------------------------------------------------------------------------
% finitePulsePropagators  Sub-propagators of the finite microwave pulses
%
%   PulseSub = finitePulsePropagators(Ed,seq)
%
%   A pulse with frequency offset f (Pulse.Frequency) from Exp.mwFreq is
%   static in the frame rotating at mwFreq + f, where the Hamiltonian is
%   Hp = H0 - f*Sz + pulse term, with the pulse phase referenced to the
%   start of the pulse (as in pulse.m). The propagator is computed in that
%   frame and transformed back to the frame rotating at mwFreq, in which the
%   free evolution and the detection are computed:
%   U = exp(-2i*pi*f*tp*Sz)*exp(-2i*pi*Hp*tp). Without pulse term (Flip = 0),
%   this is the free evolution exp(-2i*pi*H0*tp). Shaped pulses are computed
%   directly in the frame rotating at mwFreq (shapedPulsePropagator).
%
%   Input:
%     Ed        entry data, with the energies including the resonance
%               offsets (see addOffsets)
%     seq       parsed sequence, from pulseSteps; uses N, isRF, Pulse
%
%   Output:
%     PulseSub  sub-propagators for all entries, n x n x K, in a cell array
%               with one row per interval and one column per block (1 = aa,
%               2 = bb, 3 = ab, 4 = ba); empty for RF and ideal pulses
function PulseSub = finitePulsePropagators(Ed,seq)
N = seq.N;
n = Ed.n; K = Ed.K;
PulseSub = cell(N,4);
idxa = 1:n; idxb = n+1:2*n;
Szdiag = [ones(n,1); -ones(n,1)]/2;
for i = 1:N
  if seq.isRF(i) || seq.Pulse(i).ideal, continue; end
  if seq.Pulse(i).shaped
    PulseSub(i,:) = shapedPulsePropagator(Ed,seq.Pulse(i).nu1,seq.Pulse(i).dt);
    continue
  end
  tp = seq.Pulse(i).tp;
  % nutation frequency of each transition (MHz): pulse amplitude times the
  % transition moment |<a|S+|b>| (1 for S = 1/2 with all nuclei)
  nu1 = seq.Pulse(i).Flip/(2*pi*tp)*ones(1,K);
  if ~isempty(Ed.moment), nu1 = nu1.*Ed.moment; end
  phaseFactor = exp(-1i*seq.Pulse(i).Phase);
  f = seq.Pulse(i).Frequency;  % MHz, offset from Exp.mwFreq
  % propagators in the frame of the pulse
  U = zeros(2*n,2*n,K);
  for k = 1:K
    j = Ed.original(k);
    if j>0 && isequal(Ed.Ea(:,k),Ed.Ea(:,j)) && isequal(Ed.Eb(:,k),Ed.Eb(:,j))
      % Field-reversed partner: its pulse Hamiltonian is conj(Hp) = Hp.' of
      % the original entry, so its propagator is the transpose
      U(:,:,k) = U(:,:,j).';
      continue
    end
    Hp = [diag(Ed.Ea(:,k)), Ed.M(:,:,k)*nu1(k)/2; Ed.Mt(:,:,k)*nu1(k)/2, diag(Ed.Eb(:,k))];
    Hp = Hp - diag(f*Szdiag);
    [V,lam] = eig((Hp+Hp')/2,'vector');
    U(:,:,k) = (V.*exp(-2i*pi*tp*lam.'))*V';
  end
  % back to the frame rotating at Exp.mwFreq: exp(-2i*pi*f*tp*Sz)*U, for
  % all entries (after the transposes of the field-reversed partners, whose
  % pulse-frame propagators are the transposes)
  if f~=0
    U = exp(-2i*pi*f*tp*Szdiag).*U;
  end
  PulseSub{i,1} = U(idxa,idxa,:);
  PulseSub{i,2} = U(idxb,idxb,:);
  PulseSub{i,3} = U(idxa,idxb,:)*phaseFactor;
  PulseSub{i,4} = U(idxb,idxa,:)*conj(phaseFactor);
end
end

%-------------------------------------------------------------------------------
% shapedPulsePropagator  Sub-propagators of a shaped microwave pulse
%
%   Blocks = shapedPulsePropagator(Ed,nu1,dt)
%
%   In the frame rotating at Exp.mwFreq, the Hamiltonian during the pulse is
%   H = H0 + H1(t), with H0 diagonal and H1 = Re(nu1)*Sx + Im(nu1)*Sy, where
%   the electron spin operators connect the nuclear states of the two
%   manifolds via the overlap matrix M. The pulse is divided into steps of
%   length dt, each with the propagator
%
%     exp(-1i*pi*H0*dt) * exp(-2i*pi*H1*dt) * exp(-1i*pi*H0*dt)
%
%   (symmetric splitting, error ~ dt^2). So the pulse is a train of ideal
%   pulses, separated by free evolution. Since M is unitary, the rotation by
%   the flip angle theta = 2*pi*abs(nu1)*dt about the axis with the phase
%   phi = angle(nu1) is known analytically. It has the blocks
%     aa, bb:  cos(theta/2)
%     ab:      -1i*sin(theta/2)*exp(-1i*phi)*M
%     ba:      -1i*sin(theta/2)*exp(+1i*phi)*M'
%   as for ideal pulses (sf_parsesequence).
%
%   Input:
%     Ed      entry data, with the energies including the resonance offsets
%     nu1     microwave field (MHz) at the middle of each step, in the frame
%             rotating at Exp.mwFreq, complex, 1 x nSteps
%     dt      length of the steps (µs)
%
%   Output:
%     Blocks  sub-propagators aa, bb, ab, ba, each n x n x K, 1 x 4 cell array
function Blocks = shapedPulsePropagator(Ed,nu1,dt)

n = Ed.n;
moment = 1;  % transition moments |<a|S+|b>|
if ~isempty(Ed.moment), moment = reshape(Ed.moment,1,1,[]); end

% Free evolution over half a step, in the two manifolds
freeA = exp(-1i*pi*Ed.Ea3*dt);
freeB = exp(-1i*pi*Ed.Eb3*dt);

% Rows of the propagator in manifold a (Ua) and b (Ub), n x 2n x K
Ua = repmat([eye(n) zeros(n)],1,1,Ed.K);
Ub = repmat([zeros(n) eye(n)],1,1,Ed.K);
for k = 1:numel(nu1)
  theta = 2*pi*abs(nu1(k))*dt*moment;
  phi = angle(nu1(k));
  c = cos(theta/2);
  s = -1i*sin(theta/2);

  Ua = freeA.*Ua;
  Ub = freeB.*Ub;
  UaNew = c.*Ua + s*exp(-1i*phi).*pagemtimes(Ed.M,Ub);
  UbNew = c.*Ub + s*exp(+1i*phi).*pagemtimes(Ed.Mt,Ua);
  Ua = freeA.*UaNew;
  Ub = freeB.*UbNew;
end

Blocks = {Ua(:,1:n,:), Ub(:,n+1:end,:), Ua(:,n+1:end,:), Ub(:,1:n,:)};
end

%-------------------------------------------------------------------------------
% pulseSteps  Divide the shaped microwave pulses into steps
%
%   seq = pulseSteps(seq,E,Exp)
%
%   The steps have to resolve the difference between the frequency of the
%   pulse and the resonance frequencies of the spins, and the nutation. The
%   number of steps per period of the sum of the largest frequencies (in
%   the frame rotating at Exp.mwFreq) is 40, with at least 100 steps per pulse
%   (amplitude shapes). For chirp, sech/tanh, Gaussian, sinc and I-BURP
%   pulses, this gives errors of the propagator elements of up to about
%   1e-3. They decrease with the square of the step length.
%
%   Input:
%     seq     parsed sequence; uses Pulse
%     E       entries, see the header of sf_engine_subspace
%     Exp     experiment; uses mwFreq (GHz), optional: sf_parsesequence
%             rejects pulses that need it if it is not given
%
%   Output:
%     seq     parsed sequence, with additional fields for shaped pulses
%       Pulse.nu1  microwave field (MHz) at the middle of each step, in the
%                  frame rotating at Exp.mwFreq, complex, 1 x nSteps
%       Pulse.dt   length of the steps (µs)
function seq = pulseSteps(seq,E,Exp)

shapedPulses = find([seq.Pulse.shaped]);
if isempty(shapedPulses) || E.nE==0, return; end

mwFreq = 0;
if isfield(Exp,'mwFreq'), mwFreq = Exp.mwFreq; end

% Largest resonance offset of the spins from mwFreq (MHz), over the
% inhomogeneous line (see offsetQuadrature) and the nuclear energies
sigma = E.offWidth/(2*sqrt(log(2)));
maxOffset = max(abs(E.offCenter) + erfcinv(E.offsetTolerance)*sigma) + ...
  max(abs(E.Ea{1}(:))) + max(abs(E.Eb{1}(:)));

for k = shapedPulses
  Par = rmfield(seq.Pulse(k).Par,'Channel');
  tp = seq.Pulse(k).tp;

  % Waveform on a fine time grid, and its largest frequency (MHz)
  if isfield(Par,'IQ')
    Par.Phase = 0;  % Pulse.Phase does not apply to user-defined waveforms
    [t,nu1] = sf_mwwaveform(Par,mwFreq,{});
    % frequency from the phase advance between samples, where the field is
    % not close to zero
    freq = angle(conj(nu1(1:end-1)).*nu1(2:end))./(2*pi*diff(t));
    strong = abs(nu1(1:end-1))>0.01*max(abs(nu1));
    maxFreq = max(abs(freq(strong)));
  else
    maxFreq = max(abs(Par.Frequency));
    Par.TimeStep = tp/ceil(1000 + 40*tp*maxFreq);
    [t,nu1] = sf_mwwaveform(Par,mwFreq,{});
  end

  nSteps = max(100,ceil(40*tp*(maxFreq + maxOffset + max(abs(nu1)))));
  dt = tp/nSteps;

  % Field at the middle of each step
  seq.Pulse(k).nu1 = interp1(t,nu1,((1:nSteps)-0.5)*dt,'spline');
  seq.Pulse(k).dt = dt;
end
end

%-------------------------------------------------------------------------------
% evaluatePathways  Evaluate one coherence transfer pathway for all entries
%
%   [G,D,BL,BR,memo] = evaluatePathways(Ed,seq,p,PulseSub)
%   [G,D,BL,BR,memo] = evaluatePathways(Ed,seq,p,PulseSub,memo)
%
%   Operands are diagonal (n x 1 x K) or full (n x n x K). Products of
%   prefixes are shared between pathways (memo).
%
%   Input:
%     Ed        entry data, from entrySlice
%     seq       parsed sequence
%     p         pathway index
%     PulseSub  finite pulse sub-propagators, from finitePulsePropagators;
%               [] for ideal pulses
%     memo      cache of the products of earlier pathways, optional, see
%               memoGet
%
%   Output:
%     G         state before the first incremented delay, n x n x K; empty
%               without incremented delays
%     D         detection operator S+ (integrated over the detection
%               window with seq.tIntegrate), propagated back from the end,
%               n x n x K (without incremented delays, trace(D) is the
%               signal)
%     BL, BR    left and right transfer blocks between consecutive
%               incremented delays, cell arrays of n x n x K arrays
%     memo      updated cache
function [G,D,BL,BR,memo] = evaluatePathways(Ed,seq,p,PulseSub,memo)
if nargin<5 || isempty(memo), memo = struct('keys',{{}},'vals',{{}}); end
N = seq.N;
incIntervals = find(any(seq.incScheme~=0,2)).';
segStart = [1 incIntervals+1];
segEnd = [incIntervals N];
nSeg = numel(segStart);
BL = cell(1,nSeg-2); BR = cell(1,nSeg-2);
G = [];
for iSeg = 1:nSeg
  L = []; R = [];
  keyL = sprintf('L%d:',segStart(iSeg)); keyR = sprintf('R%d:',segStart(iSeg));
  for i = segStart(iSeg):segEnd(iSeg)
    cL = seq.idxPulseL(p,i); cR = seq.idxPulseR(p,i);
    keyL = [keyL char('0'+cL)]; %#ok<AGROW>
    keyR = [keyR char('0'+cR)]; %#ok<AGROW>
    [hit,val] = memoGet(memo,keyL);
    if hit
      L = val;
    else
      L = mulLeft(stepBlock(Ed,seq,PulseSub,i,cL),L);
      memo = memoSet(memo,keyL,L);
    end
    [hit,val] = memoGet(memo,keyR);
    if hit
      R = val;
    else
      R = mulRight(R,stepBlock(Ed,seq,PulseSub,i,cR));
      memo = memoSet(memo,keyR,R);
    end
  end
  if nSeg==1
    % no increments: D = R*Det*L
    D = mulFull(mulFull(R,Ed.Det,Ed.n),L,Ed.n);
    G = [];
  elseif iSeg==1
    G = mulFull(L,R,Ed.n);
  elseif iSeg==nSeg
    D = mulFull(mulFull(R,Ed.Det,Ed.n),L,Ed.n);
  else
    BL{iSeg-1} = toFull(L,Ed.n);
    BR{iSeg-1} = toFull(R,Ed.n);
  end
end
end

%-------------------------------------------------------------------------------
% detectionOperator  Detection operator for echo integration
%
%   Det = detectionOperator(Ed,seq)
%
%   Gives the operator that yields, from the state at the start of the
%   detection window, the integral of the signal over the window (length T).
%   Without integration, it is the overlap matrix M, the block of S+ between
%   the manifolds a and b. During detection, the element (i,j) of the
%   density matrix block between b and a (coherence order -1) evolves with
%   exp(z*t), where
%
%     z = -2i*pi*(Eb(i)-Ea(j)+detOffset) - detDecayRate
%
%   with the detection frame and relaxation, so the integral multiplies
%   M(j,i) by (exp(z*T)-1)/z. This is exact.
%
%   Input:
%     Ed   entry data, with the energies including the resonance offsets
%     seq  parsed sequence; uses tIntegrate, detOffset and detDecayRate (set
%          by pathwaySignal)
%
%   Output:
%     Det  integrated detection operator (µs), n x n x K
function Det = detectionOperator(Ed,seq)
T = seq.tIntegrate;
z = -2i*pi*(permute(Ed.Eb3,[2 1 3]) - Ed.Ea3 + seq.detOffset) - seq.detDecayRate;
integral = (exp(z*T)-1)./z;
small = abs(z*T)<1e-5;  % series expansion, avoids 0/0
integral(small) = T*(1 + z(small)*T/2);
Det = Ed.M.*integral;
end

% memoGet  Look up a value in the cache of evaluatePathways
%
%   [hit,val] = memoGet(memo,key)
%
%   Input:
%     memo  cache, structure with cell array fields keys and vals
%     key   key string, identifying a product of propagator blocks
%
%   Output:
%     hit   true if the key is in the cache
%     val   cached value, empty if the key is not in the cache
function [hit,val] = memoGet(memo,key)
k = find(strcmp(memo.keys,key),1);
hit = ~isempty(k);
if hit, val = memo.vals{k}; else, val = []; end
end

% memoSet  Add a value to the cache of evaluatePathways
%
%   memo = memoSet(memo,key,val)
%
%   Input:
%     memo  cache, see memoGet
%     key   key string
%     val   value to store
%
%   Output:
%     memo  updated cache
function memo = memoSet(memo,key,val)
memo.keys{end+1} = key;
memo.vals{end+1} = val;
end

% stepBlock  Propagator block of one interval
%
%   S = stepBlock(Ed,seq,PulseSub,i,c)
%
%   An interval is a pulse, followed by free evolution over the initial
%   delay. The free evolution is in the manifold of the row index.
%
%   Input:
%     Ed        entry data, from entrySlice
%     seq       parsed sequence; uses t, isRF, Pulse
%     PulseSub  finite pulse sub-propagators, from finitePulsePropagators
%     i         interval index
%     c         block index: 1 = aa, 2 = bb, 3 = ab, 4 = ba
%
%   Output:
%     S         propagator block, diagonal (n x 1 x K) or full (n x n x K)
function S = stepBlock(Ed,seq,PulseSub,i,c)
t = seq.t(i);
if seq.isRF(i)
  t = t + seq.Pulse(i).tp;  % free evolution during the RF pulse
end
switch c
  case {1,3}, f = exp(-2i*pi*Ed.Ea3*t);
  case {2,4}, f = exp(-2i*pi*Ed.Eb3*t);
end
if seq.isRF(i) || seq.Pulse(i).ideal
  switch c
    case {1,2}, S = f;
    case 3, S = f.*Ed.M;
    case 4, S = f.*Ed.Mt;
  end
else
  S = f.*PulseSub{i,c};
end
end

% mulLeft  Compute P*L for stacks of matrices
%
%   X = mulLeft(P,L)
%
%   Input:
%     P  stack of matrices, diagonal (n x 1 x K) or full (n x n x K)
%     L  stack of matrices, empty (identity), diagonal or full
%
%   Output:
%     X  product P*L, diagonal or full
function X = mulLeft(P,L)
if isempty(L), X = P; return; end
if size(P,2)==1 || size(L,2)==1
  if size(L,2)==1 && size(P,2)~=1
    X = P.*permute(L,[2 1 3]);
  else
    X = P.*L;
  end
else
  X = pagemtimes(P,L);
end
end

% mulRight  Compute R*P' for stacks of matrices
%
%   X = mulRight(R,P)
%
%   Input:
%     R  stack of matrices, empty (identity), diagonal (n x 1 x K) or full
%        (n x n x K)
%     P  stack of matrices, diagonal or full
%
%   Output:
%     X  product R*P', diagonal or full
function X = mulRight(R,P)
if size(P,2)==1
  Pt = conj(P);
  if isempty(R), X = Pt; return; end
  if size(R,2)==1
    X = R.*Pt;
  else
    X = R.*permute(Pt,[2 1 3]);
  end
else
  if isempty(R), X = pagectranspose(P); return; end
  if size(R,2)==1
    X = R.*pagectranspose(P);
  else
    X = pagemtimes(R,'none',P,'ctranspose');
  end
end
end

% mulFull  Compute A*B for stacks of matrices, with a full result
%
%   X = mulFull(A,B,n)
%
%   Input:
%     A, B  stacks of matrices, empty (identity), diagonal (n x 1 x K) or
%           full (n x n x K)
%     n     matrix dimension
%
%   Output:
%     X     product A*B, full; empty if both A and B are empty
function X = mulFull(A,B,n)
if isempty(A) && isempty(B), X = []; return; end
if isempty(A), X = toFull(B,n); return; end
if isempty(B), X = toFull(A,n); return; end
if size(A,2)==1 && size(B,2)==1
  X = toFull(A.*B,n);
elseif size(A,2)==1
  X = A.*B;
elseif size(B,2)==1
  X = A.*permute(B,[2 1 3]);
else
  X = pagemtimes(A,B);
end
end

% toFull  Convert a stack of matrices to full form
%
%   X = toFull(A,n)
%
%   Input:
%     A  stack of matrices, empty (identity), diagonal (n x 1 x K) or full
%        (n x n x K)
%     n  matrix dimension
%
%   Output:
%     X  full matrices, n x n x K
function X = toFull(A,n)
if isempty(A)
  X = eye(n);
elseif size(A,2)==1 && n>1
  X = eye(n).*permute(A,[2 1 3]);
else
  X = A;
end
end

% diag3  Diagonals of a stack of matrices
%
%   d = diag3(X)
%
%   Input:
%     X  stack of matrices, n x n x K
%
%   Output:
%     d  diagonals of the matrices, n x K
function d = diag3(X)
n = size(X,1);
K = size(X,3);
X = reshape(X,n*n,K);
d = X(1:n+1:end,:);
end


%===============================================================================
% fieldReversalShortcut  Shortcut for the field-reversed partners
%
%   shortcut = fieldReversalShortcut(seq)
%
%   Determines how to obtain the field-reversed partners of a partial-sphere
%   grid. Reversing the field keeps the energies and turns M into conj(M),
%   so each propagator becomes its transpose (conj(H) = H.' for Hermitian
%   H). The reversed signal is therefore that of the same orientation for
%   the time-reversed sequence, V(-n,seq) = V(n,seq'). If seq' is equivalent
%   to seq (e.g. 2p, 3p, 4p ESEEM with ideal pulses, square HYSCORE), the
%   reversed signal follows from the signal itself. The check evaluates a
%   random small system with M and conj(M) at a few points, without binning.
%
%   Input:
%     seq       parsed sequence, from sf_parsesequence
%
%   Output:
%     shortcut  "conj": the reversed signal is the complex conjugate of the
%               signal; "conjtranspose": it is the conjugate transpose;
%               "compute": the partners have to be computed
function shortcut = fieldReversalShortcut(seq)

shortcut = "compute";
rs = RandStream('mt19937ar','Seed',1);
n = 3;
[Va,~] = qr(randn(rs,n)+1i*randn(rs,n));
[Vb,~] = qr(randn(rs,n)+1i*randn(rs,n));
Ea = sort(randn(rs,n,1)*3);
Eb = sort(randn(rs,n,1)*3);
nDims = numel(seq.kind1Dims);
if nDims==0, return; end
nTest = 4;
pts = randi(rs,8,nTest,nDims)-1;
S = zeros(nTest,2); Ssw = zeros(nTest,2);
for rev = 1:2
  if rev==1, Ma = Va; Mb = Vb; else, Ma = conj(Va); Mb = conj(Vb); end
  Ed.Ea = Ea; Ed.Eb = Eb; Ed.Ea3 = Ea; Ed.Eb3 = Eb;
  Ed.M = Ma'*Mb; Ed.Mt = Ed.M'; Ed.Det = Ed.M; Ed.n = n; Ed.K = 1;
  for it = 1:nTest
    S(it,rev) = pointSignal(Ed,seq,pts(it,:));
    if nDims==2
      Ssw(it,rev) = pointSignal(Ed,seq,pts(it,[2 1]));
    end
  end
end
ph = exp(-1i*seq.DetPhase);
S = S*ph; Ssw = Ssw*ph;
scale = max(abs(S(:)));
if scale==0, return; end
if all(abs(S(:,2)-conj(S(:,1)))<1e-9*scale)
  shortcut = "conj";
elseif nDims==2 && seq.dt(1)==seq.dt(2) && seq.nPointsInc(1)==seq.nPointsInc(2) && ...
    all(abs(Ssw(:,2)-conj(S(:,1)))<1e-9*scale)
  shortcut = "conjtranspose";
end
end

% pointSignal  Signal at one point of the incremented dimensions
%
%   v = pointSignal(Ed,seq,k)
%
%   Evaluates the signal without binning.
%
%   Input:
%     Ed   entry data of a single entry
%     seq  parsed sequence
%     k    number of increments along each incremented dimension, 0-based
%
%   Output:
%     v    signal at this point
function v = pointSignal(Ed,seq,k)
s = fixDelays(seq,1:numel(seq.kind1Dims),k);
v = 0;
for p = 1:seq.nPathways
  [~,D] = evaluatePathways(Ed,s,p,[]);
  v = v + seq.pathwayprefactor(p)*trace(D);
end
end


%===============================================================================
% endorSweep  ENDOR signal as a function of the RF frequency
%
%   [y,nOff,nDirections,rwaError] = endorSweep(E,seq,rf)
%
%   Computes the echo over the RF frequency (kind-2 dimension), for a single
%   rectangular RF pulse in an electron population interval. The nuclear
%   state at the start of the RF pulse, G, and the detection operator
%   propagated back to it, D (with the free evolution during the pulse),
%   are computed once per entry, offset and pathway, in the eigenbasis of
%   the nuclear Hamiltonian H of the manifold. With the propagator U of the
%   RF pulse in the interaction frame of H, the signal is trace(D*U*G*U'),
%   averaged over the random RF phase and, in powders, over the RF field
%   direction n = cos(chi)*xL + sin(chi)*yL perpendicular to the static
%   field (see sf_rfdirectionaverage). Crystals have n = yL, perpendicular
%   to the microwave field along xL.
%
%   The RF field 2*B2*cos(2*pi*F*t)*n acts through the RF operator O(n)
%   (rfOperator). Without nuclear-nuclear couplings, O and the nuclear
%   Hamiltonian are sums over the nuclei, so U is the Kronecker product of
%   the propagators of the nuclei (the factors E.rf); otherwise, the whole
%   nuclear space is one factor. For each entry and manifold (unit), the RF
%   pulse is propagated in a frame that rotates at the RF frequency F, with
%   the rotating-wave approximation (rfPropagators). The frame rotates
%   level k by F*f(k), with integer labels f. The RF field then drives the
%   transitions between levels whose labels differ by 1, and the
%   approximation leaves out all others. The labels are chosen at each F
%   so that the transitions closest to resonance, relative to their
%   strength, are driven (rfLabels), whatever their change of nuclear spin
%   projection (e.g. by 2, through quadrupole mixing). What the frame
%   cannot describe is the absorption of several RF quanta, e.g. two at
%   F = (NMR frequency)/2. Where the error of the left-out terms
%   (rfLabels) exceeds the threshold, endorSweep errors and points to the
%   full-space engine. The labels of the whole nuclear space are the
%   sums of the labels of the factors. The average over the RF phase phi
%   turns U into d.*U.*d' with d = exp(-1i*phi*f), and keeps the products
%   of the elements of U whose label differences are equal.
%
%   Each unit has several terms (G,D), one per pathway and resonance offset.
%   sweepSignal computes the propagators U (rfPropagators) and passes them
%   with the terms to the MEX function sf_rfsignal, which averages over the
%   RF phase and sums over the terms. The entries are processed in blocks,
%   to limit the memory for G, D and U, and the average over the RF field
%   direction converges for each block.
%
%   Input:
%     E             entries, see the header of sf_engine_subspace
%     seq           parsed sequence, from sf_parsesequence
%     rf            RF pulse, with fields
%       B2            RF field amplitude (mT)
%       tp            pulse length (µs)
%       averageDirections  true to average over the RF field direction
%                     (powders), false for the RF field along yL only
%                     (crystals)
%       rwaThreshold  largest rotating-wave error
%
%   Output:
%     y            signal over the RF axis (seq.rfAxis), row vector
%     nOff         number of resonance offsets
%     nDirections  number of RF field directions in the average (largest
%                  over the blocks of entries)
%     rwaError     largest rotating-wave error of the RF pulse
function [y,nOff,nDirections,rwaError] = endorSweep(E,seq,rf)

iRF = find(seq.isRF);
if iRF==1
  error('The RF pulse cannot be the first pulse.');
end
% The RF pulse acts within an electron manifold, so the electron spin must
% be in a population state during it (blocks 1 = aa, 2 = bb, not 3 = ab,
% 4 = ba)
if any(seq.ctp(:,iRF)>2)
  error(['The subspace engine simulates ENDOR only for pathways with electron coherence order 0 ' ...
    'during the RF pulse. Select them with Exp.Pathways (e.g. ''+00-'' for Mims ENDOR), ' ...
    'or use Opt.Method = ''fullspace''.']);
end

% RF frames of the factors (E.rf), for the units of the manifolds that the
% pathways pass during the RF pulse (unit of entry e in manifold m = 1
% (alpha) or 2 (beta): e + (m-1)*nE), with the labels f, and the
% rotating-wave error. The frame of the whole nuclear space leaves out the
% terms that the frames of the factors leave out.
nE = E.nE;
manifolds = unique(seq.ctp(:,iRF)).';
units = reshape((1:nE).' + (manifolds-1)*nE,1,[]);
rfFreqs = seq.rfAxis;  % absolute RF frequencies (MHz)
frames = E.rf;
rwaError = 0;
for k = 1:numel(frames)
  frames(k).E = E.rf(k).E(:,units);
  frames(k).Ox = E.rf(k).Ox(:,:,units);
  frames(k).Oy = E.rf(k).Oy(:,:,units);
  [frames(k).f,err] = rfLabels(frames(k),rfFreqs,rf);
  rwaError = max(rwaError,err);
end
if rwaError>rf.rwaThreshold
  error(['The subspace engine approximates the RF pulse with a relative error of %0.2g (above %g), ' ...
    'since the RF field is too strong for the NMR frequencies. Use a weaker and longer RF pulse, ' ...
    'or Opt.Method = ''fullspace''.'],rwaError,rf.rwaThreshold);
end

% Sequence split at the RF pulse: intervals 1..iRF-1 (state G before the RF
% pulse) and iRF..N (detection D after it). G = state at the end of
% interval iRF-1 (evaluatePathways splits the pathway after each
% incremented interval)
seqG = seq;
seqG.incScheme = zeros(seq.N,1);
seqG.incScheme(iRF-1) = 1;

% Average over the inhomogeneous line: exact for ideal pulses
% (exp(-(pi*sigma*Tnet)^2) per pathway and entry), otherwise over the
% offsets from offsetQuadrature
if seq.finitePulses
  [offsets,offsetWeights] = offsetQuadrature(seq,E.offWidth,E.offsetTolerance);
  Tnet = [];
else
  offsets = 0; offsetWeights = 1;
  Tnet = netCoherenceTimes(seq);
end
nOff = numel(offsets);

% Signal y, and signal without RF pulse (yBaseline), summed over blocks of
% entries. The matrices of a block (G and D for each pathway and offset, U
% for each RF frequency) have at most about 1e6 elements (16 MB). Smaller
% blocks are slower, since the MATLAB functions are called more often.
y = 0;
yBaseline = 0;
nDirections = 1;
converged = true;
n = size(E.Ea{1},1);
nMatrices = 2*nOff*seq.nPathways + numel(rfFreqs);  % per entry
blocks = entryChunks(E,max(1,floor(1e6/(n^2*nMatrices))));
for iBlock = 1:numel(blocks)
  ec = blocks{iBlock};
  [G,D] = rfTerms(E,seqG,iRF,manifolds,ec,offsets,offsetWeights,Tnet);
  for m = 1:numel(manifolds)
    yBaseline = yBaseline + sum(G{m}.*permute(D{m},[2 1 3 4]),'all');  % trace(D*G)
  end
  signal = @(chi) sweepSignal(G,D,frames,ec,nE,chi,rfFreqs,rf);
  if rf.averageDirections
    [yBlock,nDirs,blockConverged] = sf_rfdirectionaverage(signal,pi);
    nDirections = max(nDirections,nDirs);
    converged = converged && blockConverged;
  else
    yBlock = signal(pi/2);  % RF field along yL
  end
  y = y + yBlock;
end
if ~converged
  warning(['The average over the RF field direction did not converge with %d directions. ' ...
    'The result can be inaccurate.'],nDirections);
end

% The RF pulse does not change the echo (up to rounding errors): the ENDOR
% spectrum is flat. This happens for symmetric excitation in Davies ENDOR
% (inversion pulse centered between the two hyperfine lines of a spin-1/2
% nucleus, with no inhomogeneous line width), and at the blind spots of
% Mims ENDOR.
if rf.B2~=0 && yBaseline~=0 && max(abs(y-yBaseline))<=1e-10*abs(yBaseline)
  warning('EasySpin:saffron:ENDORFlat',...
    ['The RF pulse does not change the echo, so the ENDOR spectrum is flat. In Davies ENDOR, ' ...
     'this happens if the inversion pulse inverts the hyperfine lines of the nucleus equally, ' ...
     'e.g. without Exp.mwFreq and Sys.lwAnisoG, where the pulses are centered on the EPR line. ' ...
     'Give an inhomogeneous line width in Sys.lwAnisoG or an off-center Exp.mwFreq. ' ...
     'In Mims ENDOR, it happens at the blind spots (tau = k/A).']);
end
end

%-------------------------------------------------------------------------------
% rfLabels  Labels of the RF frame of each unit at each RF frequency
%
%   [f,rwaError] = rfLabels(frame,rfFreqs,rf)
%
%   The RF field B2*(exp(2i*pi*F*t)+exp(-2i*pi*F*t))*X has the terms
%   B2*X(k,l)*exp(-2i*pi*F*t), resonant at F = E(k)-E(l), and their
%   conjugates. A frame that rotates level k by F*f(k) makes a term static
%   if f(k)-f(l) = 1. The rotating-wave approximation keeps these terms and
%   leaves out the others. The strength of a term is its amplitude relative
%   to its distance from resonance,
%
%     B2*|X(k,l)|/max(|E(k)-E(l)-F|,1/(pi*tp))
%
%   where 1/(pi*tp) is the spectral width of the pulse and |X(k,l)| the
%   largest over the RF field directions. At each RF frequency, the labels
%   keep the strongest terms: the terms are taken in the order of their
%   strength, and each links its two levels with f(k)-f(l) = 1, unless they
%   are linked already through stronger terms (Kruskal's algorithm for a
%   maximum spanning tree). For a single spin-1/2 nucleus, this gives the
%   upper level the label 1 above the lower one, at every RF frequency, so
%   the labels are set directly. The rotating-wave error is the strength of
%   the strongest left-out term (as in sf_rfframe).
%
%   Input:
%     frame    energies E and RF operators Ox, Oy of one factor of the
%              nuclear space, see endorSweep (n x nUnits, n x n x nUnits)
%     rfFreqs  RF frequencies (MHz), positive, 1 x nF
%     rf       RF pulse, see endorSweep
%
%   Output:
%     f         labels, n x nF x nUnits, the same for all RF field directions
%     rwaError  largest rotating-wave error over units and RF frequencies
function [f,rwaError] = rfLabels(frame,rfFreqs,rf)
[n,nU] = size(frame.E);
if rf.averageDirections
  % Largest |X(k,l)| over the directions cos(chi)*xL + sin(chi)*yL: for the
  % elements a and b of Ox and Oy, the square root of the largest eigenvalue
  % of real([a b]'*[a b]) = [p r; r q]
  p = abs(frame.Ox).^2;
  q = abs(frame.Oy).^2;
  r = real(conj(frame.Ox).*frame.Oy);
  Xabs = sqrt((p+q)/2 + sqrt(((p-q)/2).^2 + r.^2));
else
  Xabs = abs(frame.Oy);  % RF field along yL
end
Xabs = reshape(Xabs,n^2,nU);
[k,l] = ndgrid(1:n);  % terms (k,l); those with k = l never link levels
dE = frame.E(k(:),:) - frame.E(l(:),:);

% Single spin-1/2 nucleus: the term (2,1) is the closest to resonance at
% all RF frequencies, since the energies are in ascending order (eig). So
% the labels are always the same. The left-out terms (1,1), (2,2) and (1,2)
% have E(k)-E(l) <= 0, so they are strongest at the lowest RF frequency.
if n==2
  f = repmat([-1;0],1,numel(rfFreqs),nU);
  strength = abs(rf.B2)*Xabs./max(abs(dE-min(rfFreqs)),1/(pi*rf.tp));
  rwaError = max(strength(k(:)<=l(:),:),[],'all');
  return
end

f = zeros(n,numel(rfFreqs),nU);
rwaError = 0;
col = n*(0:nU-1);
for iF = 1:numel(rfFreqs)
  strength = abs(rf.B2)*Xabs./max(abs(dE-rfFreqs(iF)),1/(pi*rf.tp));
  [~,order] = sort(strength,1,'descend');
  fF = zeros(n,nU);
  group = repmat((1:n).',1,nU);  % linked levels share a group
  for t = 1:n^2
    kt = reshape(k(order(t,:)),1,nU) + col;  % linear indices into fF, group
    lt = reshape(l(order(t,:)),1,nU) + col;
    % link the group of level l to that of level k, with f(k)-f(l) = 1
    shifted = group==group(lt) & group~=group(kt);
    fF = fF + shifted.*(fF(kt)-1-fF(lt));
    group = group + shifted.*(group(kt)-group(lt));
  end
  leftOut = fF(k(:),:)-fF(l(:),:)~=1;
  rwaError = max([rwaError; strength(leftOut)]);
  f(:,iF,:) = fF;
end
end

%-------------------------------------------------------------------------------
% rfOperator  RF operator of one factor in its eigenbases
%
%   O = rfOperator(N,dir,dS,V)
%
%   The RF operator (MHz/mT) for an RF field along a direction is the
%   nuclear Zeeman interaction along it (with gnscale and chemical
%   shielding) plus the hyperfine enhancement dS*A*I, from the tilt dS of
%   the electron spin by the RF field. It is linear in the direction, so a
%   field along cos(chi)*xL + sin(chi)*yL has cos(chi)*Ox + sin(chi)*Oy.
%
%   Input:
%     N    nuclear sub-Hamiltonian of the factor, from nuclearHamiltonians
%     dir  RF field direction (unit vector, molecular frame), 3 x nE
%     dS   tilt of the electron spin <S> per mT (molecular frame), 3 x nE;
%          zero without hyperfine enhancement
%     V    nuclear eigenvectors, n x n x nE
%
%   Output:
%     O    RF operator in the eigenbases (MHz/mT), n x n x nE
function O = rfOperator(N,dir,dS,V)
n = size(V,1);
ops = reshape(cat(3,N.Hnzx,N.Hnzy,N.Hnzz,N.Hhfx,N.Hhfy,N.Hhfz),n^2,6);
O = reshape(ops*[dir; dS],n,n,[]);
O = pagemtimes(pagemtimes(V,'ctranspose',O,'none'),V);
end

%-------------------------------------------------------------------------------
% rfTerms  Nuclear state and detection operator at the RF pulse
%
%   [G,D] = rfTerms(E,seqG,iRF,manifolds,ec,offsets,offsetWeights,Tnet)
%
%   See endorSweep. The signal of a unit is the sum of trace(D*U*G*U') over
%   its terms, one per resonance offset and pathway.
%
%   Input:
%     E              entries, see the header of sf_engine_subspace
%     seqG           parsed sequence, split at the RF pulse, see endorSweep
%     iRF            index of the RF pulse
%     manifolds      electron manifolds that the pathways pass during the RF
%                    pulse (1 = alpha, 2 = beta)
%     ec             indices of the entries
%     offsets        resonance offsets, in units of the 1/e half width of
%                    the inhomogeneous line
%     offsetWeights  weights of the offsets
%     Tnet           net electron coherence time (µs) of each pathway, for
%                    the exact average over the line; used only with ideal
%                    pulses
%
%   Output:
%     G    nuclear states at the start of the RF pulse, in the eigenbasis of
%          the nuclear Hamiltonian of the manifold, including the weights of
%          entry, pathway and offset (with ideal pulses, also the exact
%          factor of the inhomogeneous line): cell array over manifolds of
%          n x n x nTerms x numel(ec) arrays
%     D    detection operators propagated back to the start of the RF
%          pulse, same basis and sizes. They include the free evolution
%          during the pulse, since the RF propagator is in the interaction
%          frame of the nuclear Hamiltonian.
function [G,D] = rfTerms(E,seqG,iRF,manifolds,ec,offsets,offsetWeights,Tnet)
n = size(E.Ea{1},1);
nOff = numel(offsets);
sigma = E.offWidth(ec)/(2*sqrt(log(2)));  % 1/e half width of the line (MHz)
G = cell(1,numel(manifolds));
D = G;
for m = 1:numel(manifolds)
  nTerms = nOff*nnz(seqG.ctp(:,iRF)==manifolds(m));
  G{m} = complex(zeros(n,n,nTerms,numel(ec)));
  D{m} = G{m};
end
nFilled = zeros(1,numel(manifolds));
Ed0 = entrySlice(E,1,ec);
for iOff = 1:nOff
  Ed = addOffsets(Ed0,Ed0.offCenter + offsets(iOff)*sigma);
  if seqG.finitePulses
    PulseSub = finitePulsePropagators(Ed,seqG);
  else
    PulseSub = [];
  end
  for p = 1:seqG.nPathways
    [Gp,Dp] = evaluatePathways(Ed,seqG,p,PulseSub);
    wp = seqG.pathwayprefactor(p)*offsetWeights(iOff)*Ed.w;
    if ~seqG.finitePulses
      wp = wp.*exp(-(pi*sigma*Tnet(p)).^2);
    end
    % the term belongs to the manifold that pathway p is in during the RF
    % pulse
    m = find(manifolds==seqG.ctp(p,iRF));
    nFilled(m) = nFilled(m) + 1;
    G{m}(:,:,nFilled(m),:) = Gp.*reshape(wp,1,1,[]);
    D{m}(:,:,nFilled(m),:) = Dp;
  end
end
end

%-------------------------------------------------------------------------------
% sweepSignal  Signal over the RF frequency for one RF field direction
%
%   y = sweepSignal(G,D,frames,ec,nE,chi,rfFreqs,rf)
%
%   Sums the signal trace(D*U*G*U'), averaged over the RF phase, over the
%   terms of all units of a block of entries. U is the propagator of the RF
%   pulse.
%
%   Input:
%     G, D     terms of the units of each electron manifold, from rfTerms
%     frames   RF frames of the factors, structure array, see endorSweep
%     ec       indices of the entries in the block
%     nE       total number of entries (the unit of entry e in the m-th
%              manifold is column e+(m-1)*nE of the frames)
%     chi      RF field direction (radians from xL)
%     rfFreqs  absolute RF frequencies (MHz), row
%     rf       RF pulse, see endorSweep
%
%   Output:
%     y        signal, row over rfFreqs
function y = sweepSignal(G,D,frames,ec,nE,chi,rfFreqs,rf)
y = zeros(1,numel(rfFreqs));
nFactors = numel(frames);
U = cell(1,nFactors);
f = cell(1,nFactors);
for m = 1:numel(G)
  for iFactor = 1:nFactors
    [U{iFactor},f{iFactor}] = rfPropagators(frames(iFactor),chi,ec+(m-1)*nE,rfFreqs,rf);
  end
  y = y + sf_rfsignal(G{m},D{m},U,f);
end
end

%-------------------------------------------------------------------------------
% rfPropagators  RF pulse propagators of units
%
%   [U,f] = rfPropagators(frame,chi,j,rfFreqs,rf)
%
%   At the RF frequency F, with the labels f of the frame (rfLabels), the
%   RF pulse (phase 0) has the Hamiltonian
%
%     H_rot = diag(E0) + B2*X.*(|f(k)-f(l)| == 1),   E0 = E-F*f
%
%   in the eigenbasis of the unit, with the RF operator X along the field
%   direction. Its propagator in the interaction frame of the nuclear
%   Hamiltonian is U = exp(2i*pi*diag(E0)*tp)*exp(-2i*pi*H_rot*tp). For a
%   single spin-1/2 nucleus (n = 2), with H_rot = m*eye(2) + [d c;
%   conj(c) -d] and Omega = sqrt(d^2+|c|^2),
%     U = [a b; -conj(b) conj(a)],
%     a = exp(2i*pi*d*tp)*(cos(2*pi*Omega*tp)-1i*d*s),
%     b = exp(2i*pi*d*tp)*(-1i*c*s),
%   with s = sin(2*pi*Omega*tp)/Omega, for all units and RF frequencies at
%   once. Otherwise, U is computed from the eigenvalues and eigenvectors of
%   H_rot, for each unit and RF frequency.
%
%   Input:
%     frame    RF frame of the factor, see endorSweep
%     chi      RF field direction (radians from xL)
%     j        frame columns of the units
%     rfFreqs  absolute RF frequencies (MHz), row
%     rf       RF pulse, see endorSweep
%
%   Output:
%     U        propagators, n x n x (nF*numel(j)), RF frequencies first
%     f        frame labels, n x nF x numel(j)
function [U,f] = rfPropagators(frame,chi,j,rfFreqs,rf)
tp = rf.tp;
n = size(frame.E,1);
nF = numel(rfFreqs);
nj = numel(j);
f = frame.f(:,:,j);
E0 = reshape(frame.E(:,j),n,1,nj) - rfFreqs.*f;  % n x nF x nj
X = cos(chi)*frame.Ox(:,:,j) + sin(chi)*frame.Oy(:,:,j);
if n==2
  % the labels always differ by 1 (rfLabels), so c is always kept
  d = (E0(1,:,:)-E0(2,:,:))/2;
  c = rf.B2*X(1,2,:);
  Omega = sqrt(d.^2 + abs(c).^2);
  s = sin(2*pi*Omega*tp)./Omega;
  s(Omega==0) = 2*pi*tp;
  ph = exp(2i*pi*d*tp);
  a = ph.*(cos(2*pi*Omega*tp)-1i*d.*s);
  b = ph.*(-1i*c.*s);
  U = reshape([a; -conj(b); b; conj(a)],2,2,[]);  % elements 11, 21, 12, 22
else
  E0 = reshape(E0,n,[]);
  fPages = reshape(f,n,1,nF,nj);
  driven = abs(fPages-pagetranspose(fPages))==1;
  Hrf = rf.B2*reshape(X,n,n,1,nj).*driven;
  U = zeros(n,n,nF*nj);
  for i = 1:nF*nj
    H = diag(E0(:,i)) + Hrf(:,:,i);
    [V,lam] = eig((H+H')/2,'vector');
    U(:,:,i) = exp(2i*pi*E0(:,i)*tp).*((V.*exp(-2i*pi*tp*lam.'))*V');
  end
end
end

%-------------------------------------------------------------------------------
% kronPages  Kronecker product of each pair of pages
%
%   C = kronPages(A,B)
%
%   C(:,:,k) = kron(A(:,:,k),B(:,:,k)) for square pages A (nA x nA x N)
%   and B (nB x nB x N).
function C = kronPages(A,B)
nA = size(A,1);
nB = size(B,1);
C = reshape(reshape(B,nB,1,nB,1,[]).*reshape(A,1,nA,1,nA,[]),nA*nB,nA*nB,[]);
end

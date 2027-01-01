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
%       Transitions, OriThreshold, OffsetTolerance, Expand, Binning,
%       IdealPulses, Relaxation, rfEnhancement, Nuclei
%                     see the saffron documentation
%       crystalSample, nOctants   sample type and grid octants
%     Sim           data computed by saffron (see saffron_single); uses
%       Program       pulse program, from sf_pulseprogram
%       seq           parsed sequence, from sf_parsesequence. To get the
%                     signals of the pathways separately (transients that
%                     are not binned), it has the additional field
%                     outputPathways: their electron coherence orders, one
%                     row per pathway
%       rfGammaRef    gyromagnetic ratio (MHz/mT) for nominal RF flip
%                     angles, empty if there is no magnetic nucleus
%       rwaThreshold  largest rotating-wave error of RF pulses
%     Orientations  orientations (phi,theta,chi) in radians, one per row
%
%   Output:
%     y     signal, with one array dimension per indirect dimension
%           (see sf_pulseprogram), then the transient time (if any),
%           normalized and phased (Exp.DetPhase). With seq.outputPathways,
%           the pathways are an additional first dimension.
%     info  structure with fields
%       transientAxis         time axis of the transient (µs), empty for
%                             single points and integrated signals
%       decayRates            decay rates (1/µs) of the pathway groups, for
%                             processing; empty for ENDOR
%       reversedField         handling of field-reversed partners: "none",
%                             "compute", "conj" or "conjtranspose"
%       nSkippedOrientations  number of orientations without excitation
%       nEntries              number of entries (see below)
%                             If the excitation window of Opt.IdealPulses
%                             changes between points, these two are the
%                             largest numbers over the points.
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
%     detection window (directSignal).
%   - Echo integration (Exp.DetIntegrate): the integral over the detection
%     window is computed analytically, as part of the detection operator at
%     the start of the window (detectionOperator).
%   - Inhomogeneous line (Sys.lwAnisoG): a Gaussian distribution of
%     resonance offsets per entry, with 1/e half width sigma. With ideal
%     pulses, the offset enters a pathway only as a phase over its net
%     electron coherence time Tnet, and the average over the line is
%     exp(-(pi*sigma*Tnet)^2). This is used wherever the signal is neither
%     binned nor integrated (single points, ENDOR).
%     Otherwise, the average uses the trapezoid rule (offsetQuadrature),
%     and pathways whose signal the line has fully dephased are pruned
%     before the calculation (prunePathways). Without binning, the signal
%     of each pathway is also set to zero at the times when the line has
%     dephased it, so the number of offsets does not increase with the
%     length of the transient (directSignal).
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
%        reversed field), with n nuclear states and nE entries, from
%        excitedEntries
%       nE                number of entries
%       w                 weight of each entry (orientation weight, selection
%                         weight, population difference of the initial
%                         state)
%       dE0               EPR resonance offset from Exp.mwFreq (MHz)
%       lw                inhomogeneous FWHM (MHz)
%       rev               true for field-reversed partners (the second half
%                         of the entries, if present)
%       moment            transition moments |<a|S+|b>|
%       Ea, Eb            nuclear energies (MHz) of manifolds a and b, n x nE
%       M                 overlap matrices Va'*Vb, n x n x nE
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
%     Ed  data of K entries, from entrySlice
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
Rel.T1 = T1; Rel.T2 = T2;

isENDOR = any(seq.kind==2);

% Point-by-point dimensions (kind 3): parsed sequence at each point, with the
% other dimensions
kind3 = find(seq.kind==3);
nPts = seq.nPoints(kind3);
seqPoints = {seq};
if ~isempty(kind3)
  Expk = Exp;
  if ~isempty(seq.echoOrders), Expk.Pathways = seq.echoOrders; end
  if transient, Expk.DetTimeStep = seq.dt(end); end  % the same at all points
  seqPoints = cell(1,prod(nPts));
  for iPt = 1:prod(nPts)
    sub = cell(1,numel(kind3));
    [sub{:}] = ind2sub([nPts 1],iPt);
    Programk = sf_programpoint(Sim.Program,kind3,[sub{:}]);
    [seqPoints{iPt},reasons] = sf_parsesequence(Expk,Programk,Opt.IdealPulses,Opt.Relaxation);
    if ~isempty(reasons)
      error('The subspace engine cannot simulate point %d: %s.',iPt,strjoin(reasons,', '));
    end
  end
end

% Entries: excited EPR transitions, with their nuclear eigenstates. They
% depend on the sequence only through the excitation window
% (Opt.IdealPulses), which can change along point-by-point dimensions that
% change pulse lengths. These are the entries for the first point.
% The shortcuts for field-reversed orientations (see excitedEntries) are
% checked on the parsed sequence, which is not possible with point-by-point
% dimensions: their changes can break the symmetry (e.g. a changed delay).
% The shortcuts are checked on the total signal and might not hold for
% individual pathways, and they do not hold in general away from the echo
% maximum (integrated signals).
shortcutAllowed = ~seq.finitePulses && ~isENDOR && isempty(kind3) && ...
  ~separatePathways && ~integrateSignal;
[E,info.nSkippedOrientations,reversedField] = excitedEntries(Sys,Exp,Opt,Orientations,seqPoints{1},Rel,shortcutAllowed);
info.reversedField = reversedField;
info.nEntries = E.nE;

% Simulation
%-------------------------------------------------------------------------------
% Linear delay increments (kind 1): binned in the frequency domain or
% stepped point by point, per dimension (Opt.Binning)
if ~isfield(Opt,'Binning') || isempty(Opt.Binning), Opt.Binning = 'auto'; end
binnedDims = chooseBinning(Opt.Binning,seq,size(E.Ea,1),E.nE);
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
    [y,rates,nOffsets] = pathwaySignal(E,seq,Rel,expandFactor);
  else
    % Point-by-point dimensions
    keepDims = setdiff(1:numel(seq.kind),kind3);
    yk = cell([nPts 1]);
    nOffsets = 1;
    % Points with the same excitation window share the entries E, so they are
    % computed one after another, starting with the window of the first point
    windows = cellfun(@(s)max([s.ExciteWidth 0]),seqPoints);  % 0: no window
    [~,~,windowGroup] = unique(windows,'stable');
    [~,pointOrder] = sort(windowGroup);
    ExciteWidth = seqPoints{1}.ExciteWidth;  % excitation window of the entries E
    for iPt = pointOrder(:).'
      seqk = seqPoints{iPt};
      if ~isequal(seqk.ExciteWidth,ExciteWidth)
        [E,nSkipped,reversedk] = excitedEntries(Sys,Exp,Opt,Orientations,seqk,Rel,shortcutAllowed);
        ExciteWidth = seqk.ExciteWidth;
        info.nSkippedOrientations = max(info.nSkippedOrientations,nSkipped);
        info.nEntries = max(info.nEntries,E.nE);
        if reversedk=="compute", info.reversedField = reversedk; end
      end
      seqk.binned = binnedDims(keepDims(seqk.kind1Dims));
      seqk = pulseSteps(seqk,E,Exp);
      if separatePathways, seqk.outputPathways = seq.outputPathways; end
      [yk{iPt},ratesk,nOffk] = pathwaySignal(E,seqk,Rel,expandFactor);
      if iPt==prod(nPts), rates = ratesk; end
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
% excitedEntries  Excited EPR transitions and their nuclear eigenstates
%
%   [E,nSkipped,reversedField] = excitedEntries(Sys,Exp,Opt,Orientations,...
%                                               seq,Rel,shortcutAllowed)
%
%   Input:
%     Sys, Exp, Opt, Orientations   see sf_engine_subspace
%     seq              parsed sequence, from sf_parsesequence
%     Rel              relaxation, see pathwaySignal
%     shortcutAllowed  true if the signals of field-reversed orientations may
%                      be obtained by a shortcut (fieldReversalShortcut)
%
%   Output:
%     E                entries, see the header of sf_engine_subspace
%     nSkipped         number of orientations without excitation
%     reversedField    handling of field-reversed partners: "none",
%                      "compute", "conj" or "conjtranspose"
%
%   Data structures of this function and the ones it calls:
%     Ori  orientations, one column per orientation
%       xL, yL, zL     lab axes in the molecular frame, 3 x nOrientations
%       w              weight
%       lw             inhomogeneous FWHM (MHz)
%     T    excited EPR transitions b -> a (level a above b), one column per
%          transition and orientation
%       ori            orientation index
%       w              weight: orientation weight, selection weight and
%                      population difference of the initial state
%       wReversed      same, for the reversed field direction -zL
%       nu             transition frequency (MHz)
%       lw             inhomogeneous FWHM (MHz)
%       moment         transition moment |<a|S+|b>|
%       SA, SB         electron spin expectation values <S> of the levels a
%                      and b, in the molecular frame, 3 x nTransitions
%       dSA, dSB       tilt of SA and SB by an RF field (per mT) along xL
%                      (rows 1-3) and yL (rows 4-6), for the hyperfine
%                      enhancement (see rfOperator), 6 x nTransitions; zero
%                      without enhancement
function [E,nSkipped,reversedField] = excitedEntries(Sys,Exp,Opt,Orientations,seq,Rel,shortcutAllowed)

isENDOR = any(seq.kind==2);
if ~isfield(Opt,'OriThreshold'), Opt.OriThreshold = 0.005; end
if ~isfield(Sys,'lwAnisoG'), Sys.lwAnisoG = [0 0 0]; end

% Nuclei in the nuclear subspaces (the others are in the core system)
shfNuclei = sf_subspacenuclei(Sys,Opt,seq.ExciteWidth);
NucHams = nuclearHamiltonians(Sys,shfNuclei);

% FWHM (MHz) of the excitation window (Opt.IdealPulses), empty: no window
exciteWidth = [];
if isfield(Exp,'mwFreq'), exciteWidth = seq.ExciteWidth; end

% Orientations
nOrientations = size(Orientations,1);
Ori.xL = zeros(3,nOrientations); Ori.yL = Ori.xL; Ori.zL = Ori.xL;
for iOri = 1:nOrientations
  [Ori.xL(:,iOri),Ori.yL(:,iOri),Ori.zL(:,iOri)] = erot(Orientations(iOri,:),'rows');
end
Ori.w = Exp.OriWeights(:).';
Ori.lw = sqrt(sum((Sys.lwAnisoG(:).*Ori.zL).^2,1));

% Excited EPR transitions
userInitState = ~isempty(Sys.initState);
initialState = [];
if userInitState, initialState = electronInitialState(Sys); end
rfTilt = isENDOR && Opt.rfEnhancement;
if Sys.nElectrons==1 && Sys.S==1/2 && numel(shfNuclei)==Sys.nNuclei
  T = spinHalfTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt);
else
  T = coreTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt,shfNuclei);
end
nSkipped = nOrientations - numel(unique(T.ori));

% Field-reversed orientations, for partial-sphere powder grids. Reversing
% the field direction keeps the nuclear energies and conjugates the overlap
% matrices, M -> conj(M). Without static nuclear terms (Q, nn), M can be
% made real for each nucleus, and the reversed orientations give the same
% signal per unit weight, so the weights are averaged. With them, the
% reversed partners are needed, or a shortcut (fieldReversalShortcut).
% The weights at n and -n can differ with an initial state (time-odd states,
% e.g. an electron polarization along a molecular axis). The shortcuts need
% equal weights. The full-space engine treats the same cases (fieldReversal
% in sf_engine_fullspace).
partialSphereGrid = ~Opt.crystalSample && isfield(Opt,'nOctants') && Opt.nOctants~=8;
hasStaticTerms = any(arrayfun(@(N)any(N.Hstatic(:)~=0),NucHams));
if ~partialSphereGrid, T.wReversed = T.w; end  % the grid has all orientations
wScale = max([abs(T.w) abs(T.wReversed) 0]);
reversedField = "none";
if partialSphereGrid && hasStaticTerms
  reversedField = "compute";
  if shortcutAllowed && all(abs(T.wReversed-T.w)<=1e-12*wScale)
    reversedField = fieldReversalShortcut(seq,Rel);
  end
else
  T.w = (T.w + T.wReversed)/2;
  T.wReversed = T.w;
end

% Transitions without weight do not contribute: those between levels with
% equal populations of the initial state, and orientations whose weights at
% n and -n cancel (time-odd states, without partners). At least one
% transition is kept.
if userInitState && ~isempty(T.w)
  keep = max(abs(T.w),abs(T.wReversed))>1e-12*wScale;
  if ~any(keep), keep(1) = true; end
  for field = fieldnames(T).'
    T.(field{1}) = T.(field{1})(:,keep);
  end
end

% Entries: transitions with their nuclear eigenstates, and field-reversed
% partners
E = nuclearEigenstates(T,Ori,Exp.Field,NucHams,isENDOR);
E.nE = numel(T.w);
E.w = T.w;
E.dE0 = zeros(1,E.nE);
if isfield(Exp,'mwFreq'), E.dE0 = T.nu - 1000*Exp.mwFreq; end
E.lw = T.lw;
E.moment = T.moment;
E.rev = false(1,E.nE);
if reversedField=="compute", E = addReversedPartners(E,T.wReversed); end

% Resonance offsets of the excited spin packets of each entry: a Gaussian
% distribution with FWHM from Sys.lwAnisoG, around the resonance offset
% dE0. With ideal pulses and an excitation window of FWHM W
% (Opt.IdealPulses), the excited packets follow the product of line and
% window, with center dE0*W^2/(lw^2+W^2) and FWHM lw*W/sqrt(lw^2+W^2) (the
% window weight is in E.w). With finite pulses, the pulses select the
% packets from the whole line.
if ~seq.finitePulses && ~isempty(exciteWidth)
  W2 = exciteWidth^2;
  E.offCenter = E.dE0.*W2./(E.lw.^2+W2);
  E.offWidth = E.lw*exciteWidth./sqrt(E.lw.^2+W2);
else
  E.offCenter = E.dE0;
  E.offWidth = E.lw;
end
% The average over the distribution is computed for each parsed sequence,
% with the number of offsets that its timing needs (offsetQuadrature)
E.offsetTolerance = Opt.OffsetTolerance;

end

%-------------------------------------------------------------------------------
% electronInitialState  Initial state of the electron spin
%
%   initialState = electronInitialState(Sys)
%
%   Sys.initState is an electron-only state, expanded with equal populations
%   of the nuclear sublevels (sf_selectengine rejects states with a nuclear
%   part). Only the populations of the two levels of each EPR transition
%   enter, as the weight rho_bb - rho_aa of the transition; for -Sz, this is
%   <a|Sz|a> - <b|Sz|b>. These populations of the eigenstates do not change
%   when the molecule is rotated about the field (third Euler angle chi),
%   while the coherences rho_ab between the two levels average out over chi
%   in powders (sf_selectengine rejects crystals). The full-space engine
%   instead removes all coherences between different electron mS from the
%   state, which is the same with its secular Hamiltonian, whose eigenstates
%   have pure mS along the field. The two differ by the deviation of the
%   eigenstates from pure mS: to first order in D/nu_e for S > 1/2, and for
%   S = 1/2 with anisotropic g by the factor q.zL, the cosine of the angle
%   between the quantization axis q and the field. Eigenstates ('eigen'
%   basis) are those of the electron Hamiltonian without hyperfine couplings,
%   to first order as in the nuclear sub-Hamiltonians.
%
%   Input:
%     Sys           validated spin system
%
%   Output:
%     initialState  function handle: initialState(B) gives the density matrix
%                   of the electron spin for the field vector B (mT), both in
%                   the molecular frame. Its trace is divided by the number
%                   of nuclear states, as in the full-space engine.
function initialState = electronInitialState(Sys)
SysE = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
SysE = nucspinrmv(SysE,1:Sys.nNuclei);
SysE.processed = false;
[SysE,err] = validatespinsys(SysE);
error(err);
nNucStates = prod(2*Sys.I+1);
if strcmp(Sys.initState{2},'eigen')
  % the state depends on the field, through the eigenstates of the electron
  % Hamiltonian
  [H0,mux,muy,muz] = ham(SysE);
  initialState = @(B)initstate(SysE,H0-B(1)*mux-B(2)*muy-B(3)*muz)/nNucStates;
else
  rho = initstate(SysE)/nNucStates;
  initialState = @(B)rho;
end
end

%-------------------------------------------------------------------------------
% excitationWeight  Weight of transitions in the excitation window
%
%   weight = excitationWeight(dnu,lw,exciteWidth)
%
%   Overlap of the Gaussian inhomogeneous line with the Gaussian excitation
%   window of ideal pulses (Opt.IdealPulses).
%
%   Input:
%     dnu          offset of the transitions from the microwave frequency (MHz)
%     lw           inhomogeneous FWHM (MHz)
%     exciteWidth  FWHM of the excitation window (MHz)
%
%   Output:
%     weight       1 for a narrow line at the center of the window, size of dnu
function weight = excitationWeight(dnu,lw,exciteWidth)
weight = exp(-4*log(2)*dnu.^2./(lw.^2+exciteWidth^2))./sqrt(1+lw.^2/exciteWidth^2);
end

%-------------------------------------------------------------------------------
% spinHalfTransitions  EPR transitions of S = 1/2 with all nuclei in the
%                      nuclear subspaces
%
%   T = spinHalfTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt)
%
%   The Zeeman term is bmagn*B*zL.'*g*S, so the electron spin is quantized
%   along g.'*zL (also for a non-symmetric g), with the unit vector q. The
%   levels a and b have the spin along +q and -q.
%
%   Input:
%     Sys, Exp, Opt   see sf_engine_subspace
%     Ori             orientations, see excitedEntries
%     exciteWidth     FWHM of the excitation window (MHz), empty: no window
%     initialState    from electronInitialState, empty: -Sz
%     rfTilt          true to compute the tilt of the electron spin by an RF
%                     field
%
%   Output:
%     T               excited transitions, see excitedEntries
function T = spinHalfTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt)

g = molecularTensor(Sys.g,Sys.gFrame,Sys.fullg,1);
geff = g.'*Ori.zL;
geffNorm = sqrt(sum(geff.^2,1));
nu = geffNorm*bmagn*Exp.Field/1e3/planck/1e6;  % MHz

selWeight = ones(size(nu));
if ~isempty(exciteWidth)
  selWeight = excitationWeight(nu-1000*Exp.mwFreq,Ori.lw,exciteWidth);
end
ori = find(selWeight>=Opt.OriThreshold);
nT = numel(ori);
geffNorm = geffNorm(ori);
q = geff(:,ori)./geffNorm;

T.ori = ori;
T.w = Ori.w(ori).*selWeight(ori);  % the population difference of -Sz is 1
T.wReversed = T.w;
T.nu = nu(ori);
T.lw = Ori.lw(ori);
T.moment = ones(1,nT);
T.SA = q/2;
T.SB = -q/2;

if ~isempty(initialState)
  % rho_bb - rho_aa = -2*Re(trace(rho*(q.S))); at the reversed orientation,
  % the levels have the opposite spin
  Sx = full(sop(1/2,'x')); Sy = full(sop(1/2,'y')); Sz = full(sop(1/2,'z'));
  for k = 1:nT
    qS = q(1,k)*Sx + q(2,k)*Sy + q(3,k)*Sz;
    B = Exp.Field*Ori.zL(:,ori(k));
    T.w(k) = T.w(k)*(-2)*real(trace(initialState(B)*qS));
    T.wReversed(k) = T.wReversed(k)*2*real(trace(initialState(-B)*qS));
  end
end

% The RF field along n turns the quantization axis q toward g.'*n, first
% order in 1/nu_e (see sf_spintilt)
T.dSA = zeros(6,nT);
if rfTilt
  gx = g.'*Ori.xL(:,ori); gy = g.'*Ori.yL(:,ori);
  dqx = (gx - q.*sum(q.*gx,1))./(geffNorm*Exp.Field);
  dqy = (gy - q.*sum(q.*gy,1))./(geffNorm*Exp.Field);
  T.dSA = [dqx; dqy]/2;
end
T.dSB = -T.dSA;

end

%-------------------------------------------------------------------------------
% coreTransitions  EPR transitions of a general electron system
%
%   T = coreTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt,shfNuclei)
%
%   The transitions are those of the core system: the electron spin and the
%   nuclei that are not in the nuclear subspaces. Each transition b -> a (a
%   above b) is a two-level system. Its microwave coupling is the co-rotating
%   field component, as in the full-space engine (rotating-wave
%   approximation): the nutation frequency is nu1*|<a|S+|b>|, with S+ in the
%   lab frame. The initial state -Sz gives the population difference
%   <a|Sz|a> - <b|Sz|b>. Ideal pulses (only S = 1/2 here, with nuclei in the
%   core system) use the nominal flip angle, since |<a|S+|b>| = 1 for the
%   allowed transitions up to the hyperfine mixing in the core system.
%
%   With an initial state, the core system holds the state of the electron
%   and the core nuclei. The eigenstates at the reversed orientation -n are
%   the time-reversed ones, Theta*|a>, with Theta = Uy*K (K: complex
%   conjugation, Uy = exp(-1i*pi*Sy) of all spins), since the zero-field
%   Hamiltonian is time-even and the Zeeman terms are time-odd. Their
%   populations of the state rho at -n are those of conj(Uy'*rho*Uy) in
%   the eigenstates at n.
%
%   Input:
%     Sys, Exp, Opt, Ori, exciteWidth, initialState, rfTilt
%                     see spinHalfTransitions
%     shfNuclei       indices of the nuclei in the nuclear subspaces
%
%   Output:
%     T               excited transitions, see excitedEntries
function T = coreTransitions(Sys,Exp,Opt,Ori,exciteWidth,initialState,rfTilt,shfNuclei)

% All nn-coupled nuclei are in the nuclear subspaces, so the core system
% has no nuclear-nuclear couplings
coreSys = rmfield(Sys,intersect(fieldnames(Sys),{'nn','nnFrame'}));
coreSys = nucspinrmv(coreSys,shfNuclei);
coreSys.processed = false;
coreSys.lw = 0;
[H0,mux,muy,muz] = ham(coreSys);
Sx = sop(coreSys,[1,1]);
Sy = sop(coreSys,[1,2]);
Sz = sop(coreSys,[1,3]);
along = @(n,X,Y,Z)n(1)*X + n(2)*Y + n(3)*Z;  % component of a vector operator
expval = @(Op,V)real(sum(conj(V).*(Op*V),1));  % <v|Op|v> for each column v of V
nStates = size(H0,1);

if ~isempty(initialState)
  Icore = eye(nStates/(2*Sys.S+1));
  SyTotal = 0;
  for iSpin = 1:1+Sys.nNuclei-numel(shfNuclei)
    SyTotal = SyTotal + sop(coreSys,[iSpin,2]);
  end
  Uy = expm(-1i*pi*full(SyTotal));
end

% Transitions selected by the user (Opt.Transitions, pairs of levels)
allowed = true(nStates);
if isfield(Opt,'Transitions') && ~isempty(Opt.Transitions)
  if any(Opt.Transitions(:)>nStates)
    error('Opt.Transitions out of range - only values between 1 and %d are valid.',nStates);
  end
  allowed = false(nStates);
  allowed(sub2ind([nStates nStates],Opt.Transitions(:,1),Opt.Transitions(:,2))) = true;
  allowed = allowed | allowed.';
end

% Transitions of each orientation, starting from none
none = zeros(1,0);
Tnone = struct('ori',none,'w',none,'wReversed',none,'nu',none,'lw',none,'moment',none,...
  'SA',zeros(3,0),'SB',zeros(3,0),'dSA',zeros(6,0),'dSB',zeros(6,0));
nOrientations = numel(Ori.w);
Tori = repmat(Tnone,1,nOrientations);
for iOri = 1:nOrientations
  xL = Ori.xL(:,iOri); yL = Ori.yL(:,iOri); zL = Ori.zL(:,iOri);
  H = H0 - Exp.Field*along(zL,mux,muy,muz);
  [V,levels] = eig(H);
  levels = real(diag(levels));
  nu = levels - levels.';  % MHz
  moment = abs(V'*(along(xL,Sx,Sy,Sz) + 1i*along(yL,Sx,Sy,Sz))*V);  % |<a|S+|b>|

  selWeight = moment;
  if ~isempty(exciteWidth)
    selWeight = selWeight.*excitationWeight(nu-1000*Exp.mwFreq,Ori.lw(iOri),exciteWidth);
  end
  selWeight(selWeight<Opt.OriThreshold*max(moment(:)) | ~allowed) = 0;
  [a,b,selWeight] = find(tril(selWeight,-1));
  if isempty(a), continue; end
  ab = sub2ind([nStates nStates],a,b);
  Va = V(:,a); Vb = V(:,b);

  t = Tnone;
  t.ori = repmat(iOri,1,numel(a));
  t.nu = nu(ab).';
  t.lw = repmat(Ori.lw(iOri),1,numel(a));
  t.moment = moment(ab).';
  t.SA = [expval(Sx,Va); expval(Sy,Va); expval(Sz,Va)];
  t.SB = [expval(Sx,Vb); expval(Sy,Vb); expval(Sz,Vb)];

  % Population differences
  if isempty(initialState)
    dPop = zL.'*(t.SA-t.SB);
    dPopReversed = dPop;
  else
    B = Exp.Field*zL;
    rho = kron(initialState(B),Icore);
    rhoReversed = conj(Uy'*kron(initialState(-B),Icore)*Uy);
    dPop = expval(rho,Vb) - expval(rho,Va);
    dPopReversed = expval(rhoReversed,Vb) - expval(rhoReversed,Va);
  end
  t.w = Ori.w(iOri)*selWeight.'.*dPop;
  t.wReversed = Ori.w(iOri)*selWeight.'.*dPopReversed;

  % Tilt of the electron spin by an RF field
  t.dSA = zeros(6,numel(a)); t.dSB = t.dSA;
  if rfTilt
    Szf = along(zL,Sx,Sy,Sz);
    dS = [sf_spintilt(H,-along(xL,mux,muy,muz),{Sx,Sy,Sz},Szf) ...
          sf_spintilt(H,-along(yL,mux,muy,muz),{Sx,Sy,Sz},Szf)];
    for c = 1:6
      t.dSA(c,:) = expval(dS{c},Va);
      t.dSB(c,:) = expval(dS{c},Vb);
    end
  end
  Tori(iOri) = t;
end

% Transitions of all orientations
T = Tnone;
for field = fieldnames(T).'
  T.(field{1}) = [Tnone.(field{1}) Tori.(field{1})];
end

end

%-------------------------------------------------------------------------------
% nuclearEigenstates  Nuclear eigenstates in the two levels of EPR transitions
%
%   E = nuclearEigenstates(T,Ori,Field,NucHams,isENDOR)
%
%   The nuclear sub-Hamiltonians of the manifolds a and b use the electron
%   spin expectation values T.SA and T.SB. The eigenstates of the nuclear
%   space are the products of those of its factors: their energies add, and
%   their overlap matrices M = Va'*Vb multiply (kron). For ENDOR, the factors
%   keep their energies and the RF operators in their eigenbases.
%
%   Input:
%     T, Ori    transitions and orientations, see excitedEntries
%     Field     magnetic field (mT)
%     NucHams   sub-Hamiltonians of the factors, from nuclearHamiltonians
%     isENDOR   true to compute the data for the RF pulse
%
%   Output:
%     E         structure with the fields Ea, Eb, M and rf of the entries,
%               see the header of sf_engine_subspace
function E = nuclearEigenstates(T,Ori,Field,NucHams,isENDOR)
nE = numel(T.ori);
B = Field*Ori.zL(:,T.ori);
xL = Ori.xL(:,T.ori); yL = Ori.yL(:,T.ori);
E.Ea = zeros(1,nE); E.Eb = zeros(1,nE); E.M = ones(1,1,nE);
E.rf = struct('E',{},'Ox',{},'Oy',{});
n = 1;
for k = 1:numel(NucHams)
  N = NucHams(k);
  nk = size(N.Hnzz,1);
  Eak = zeros(nk,nE); Ebk = Eak; Vak = zeros(nk,nk,nE); Vbk = Vak;
  for e = 1:nE
    Hnuc = B(1,e)*N.Hnzx + B(2,e)*N.Hnzy + B(3,e)*N.Hnzz + N.Hstatic;
    Ha = Hnuc + T.SA(1,e)*N.Hhfx + T.SA(2,e)*N.Hhfy + T.SA(3,e)*N.Hhfz;
    Hb = Hnuc + T.SB(1,e)*N.Hhfx + T.SB(2,e)*N.Hhfy + T.SB(3,e)*N.Hhfz;
    [Vak(:,:,e),ea] = eig((Ha+Ha')/2,'vector');
    [Vbk(:,:,e),eb] = eig((Hb+Hb')/2,'vector');
    Eak(:,e) = real(ea); Ebk(:,e) = real(eb);
  end
  E.Ea = reshape(reshape(Eak,nk,1,nE) + reshape(E.Ea,1,n,nE),n*nk,nE);
  E.Eb = reshape(reshape(Ebk,nk,1,nE) + reshape(E.Eb,1,n,nE),n*nk,nE);
  E.M = kronPages(E.M,pagemtimes(Vak,'ctranspose',Vbk,'none'));
  n = n*nk;
  if isENDOR
    E.rf(k).E = cat(3,Eak,Ebk);
    % RF field along xL and along yL, in manifolds a and b
    E.rf(k).Ox = cat(4,rfOperator(N,xL,T.dSA(1:3,:),Vak),rfOperator(N,xL,T.dSB(1:3,:),Vbk));
    E.rf(k).Oy = cat(4,rfOperator(N,yL,T.dSA(4:6,:),Vak),rfOperator(N,yL,T.dSB(4:6,:),Vbk));
  end
end
end

%-------------------------------------------------------------------------------
% addReversedPartners  Add the field-reversed partners of all entries
%
%   E = addReversedPartners(E,wReversed)
%
%   The partners have the same energies as the original entries, and the
%   conjugate overlap matrices, M -> conj(M). Their nuclear eigenstates are
%   the time-reversed ones, and the RF operator is odd under time reversal
%   (linear in the nuclear spins), so its matrix elements change to -conj.
%
%   Input:
%     E          entries, see the header of sf_engine_subspace
%     wReversed  weights at the reversed orientations, 1 x nE
%
%   Output:
%     E          entries, followed by their partners
function E = addReversedPartners(E,wReversed)
E.w = [E.w wReversed]/2;
E.rev = [E.rev ~E.rev];
for field = {'dE0','lw','moment','Ea','Eb'}
  E.(field{1}) = [E.(field{1}) E.(field{1})];
end
E.M = cat(3,E.M,conj(E.M));
for k = 1:numel(E.rf)
  E.rf(k).E = [E.rf(k).E E.rf(k).E];
  E.rf(k).Ox = cat(3,E.rf(k).Ox,-conj(E.rf(k).Ox));
  E.rf(k).Oy = cat(3,E.rf(k).Oy,-conj(E.rf(k).Oy));
end
E.nE = 2*E.nE;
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
%   NucHams = nuclearHamiltonians(Sys,shfNuclei)
%
%   Without nuclear-nuclear couplings, the nuclear Hamiltonian of each
%   manifold is a sum over the nuclei, so its eigenstates are products of
%   those of the nuclei, and so is the RF propagator: the nuclear space has
%   one factor per nucleus. With couplings, it is a single factor.
%
%   Without nuclei in the subspace (no nuclei in the spin system, or all of
%   them in the core system), there are no nuclear sub-Hamiltonians, and the
%   nuclear subspace has a single state: each EPR transition is a plain
%   two-level system.
%
%   Input:
%     Sys          validated spin system
%     shfNuclei    indices of the nuclei in the nuclear subspaces
%
%   Output:
%     NucHams  structure array, one element per factor, with fields
%       Hnzx, Hnzy, Hnzz  nuclear Zeeman terms (MHz/mT) along the molecular
%                         axes, with chemical shielding (sigma) and gnscale,
%                         as in ham_nz
%       Hhfx, Hhfy, Hhfz  hyperfine terms (MHz) per unit of the electron
%                         spin expectation value along the molecular axes
%       Hstatic           terms (MHz) that depend neither on the field nor
%                         on the electron state: nuclear quadrupole (Q) and
%                         nuclear-nuclear couplings (nn)
function NucHams = nuclearHamiltonians(Sys,shfNuclei)

% Nuclei of each factor
nnCoupled = Sys.nNuclei>=2 && any(Sys.nn(:));
if nnCoupled
  factors = {shfNuclei};
else
  factors = num2cell(shfNuclei);
end

NucHams = struct('Hnzx',{},'Hnzy',{},'Hnzz',{},'Hhfx',{},'Hhfy',{},'Hhfz',{},'Hstatic',{});
for k = 1:numel(factors)
  nuclei = factors{k};
  I = Sys.I(nuclei);
  z = zeros(prod(2*I+1));
  N = struct('Hnzx',z,'Hnzy',z,'Hnzz',z,'Hhfx',z,'Hhfy',z,'Hhfz',z,'Hstatic',z);
  for ii = 1:numel(nuclei)
    iNuc = nuclei(ii);
    Ix = full(sop(I,[ii,1])); Iy = full(sop(I,[ii,2])); Iz = full(sop(I,[ii,3]));
    % Nuclear Zeeman interaction -gn*muN*B*sigma*I, with the chemical
    % shielding tensor sigma (1 = no shielding)
    sigma = molecularTensor(Sys.sigma,Sys.sigmaFrame,Sys.fullsigma,iNuc);
    pre = -Sys.gn(iNuc)*Sys.gnscale(iNuc)*nmagn/1e3/planck/1e6;  % MHz/mT
    N.Hnzx = N.Hnzx + pre*(sigma(1,1)*Ix + sigma(1,2)*Iy + sigma(1,3)*Iz);
    N.Hnzy = N.Hnzy + pre*(sigma(2,1)*Ix + sigma(2,2)*Iy + sigma(2,3)*Iz);
    N.Hnzz = N.Hnzz + pre*(sigma(3,1)*Ix + sigma(3,2)*Iy + sigma(3,3)*Iz);
    % Hyperfine interaction S*A*I
    A = molecularTensor(Sys.A,Sys.AFrame,Sys.fullA,iNuc);
    N.Hhfx = N.Hhfx + A(1,1)*Ix + A(1,2)*Iy + A(1,3)*Iz;
    N.Hhfy = N.Hhfy + A(2,1)*Ix + A(2,2)*Iy + A(2,3)*Iz;
    N.Hhfz = N.Hhfz + A(3,1)*Ix + A(3,2)*Iy + A(3,3)*Iz;
    % Nuclear quadrupole interaction I*Q*I
    if Sys.I(iNuc)>=1
      Q = molecularTensor(Sys.Q,Sys.QFrame,Sys.fullQ,iNuc);
      N.Hstatic = N.Hstatic + ...
        Ix*(Q(1,1)*Ix + Q(1,2)*Iy + Q(1,3)*Iz) + ...
        Iy*(Q(2,1)*Ix + Q(2,2)*Iy + Q(2,3)*Iz) + ...
        Iz*(Q(3,1)*Ix + Q(3,2)*Iy + Q(3,3)*Iz);
    end
  end
  NucHams(k) = N;
end

% Nuclear-nuclear couplings I1*nn*I2, the same in both electron manifolds.
% All coupled nuclei are in shfNuclei (sf_subspacenuclei).
if nnCoupled
  nucPairs = nchoosek(1:Sys.nNuclei,2);
  for iPair = 1:size(nucPairs,1)
    J = molecularTensor(Sys.nn,Sys.nnFrame,Sys.fullnn,iPair);
    if ~any(J(:)), continue; end
    i1 = find(shfNuclei==nucPairs(iPair,1));
    i2 = find(shfNuclei==nucPairs(iPair,2));
    for c1 = 1:3
      I1 = full(sop(I,[i1,c1]));
      for c2 = 1:3
        NucHams(1).Hstatic = NucHams(1).Hstatic + J(c1,c2)*I1*full(sop(I,[i2,c2]));
      end
    end
  end
end
end

%-------------------------------------------------------------------------------
% molecularTensor  Interaction tensor in the molecular frame
%
%   T = molecularTensor(values,frames,isFull,k)
%
%   Input:
%     values  tensors of all spins or spin pairs (e.g. Sys.A): principal
%             values, one row per tensor, or full 3x3 matrices in the
%             molecular frame, stacked along the first dimension
%     frames  Euler angles (radians) of the tensor frames in the molecular
%             frame, one row per tensor (e.g. Sys.AFrame); used only with
%             principal values
%     isFull  true if values contains full matrices (e.g. Sys.fullA)
%     k       index of the tensor
%
%   Output:
%     T       tensor in the molecular frame, 3 x 3
function T = molecularTensor(values,frames,isFull,k)
if isFull
  T = values(3*(k-1)+(1:3),:);
else
  R_T2M = erot(frames(k,:)).';  % tensor frame -> molecular frame
  T = R_T2M*diag(values(k,:))*R_T2M.';
end
end


%===============================================================================
% pathwaySignal  Signal over the linearly incremented dimensions (kind 1)
%
%   [y,rates,nOff] = pathwaySignal(E,seq,Rel,expandFactor)
%
%   Sums the signal over all entries, resonance offsets and pathways. Without
%   binned dimensions (seq.binned), directSignal computes it at each point.
%   Otherwise, binnedSignal computes it over the binned dimensions, once for
%   each point of the other ones, where the incremented delays have fixed
%   lengths.
%
%   Input:
%     E             entries, see the header of sf_engine_subspace
%     seq           parsed sequence, from sf_parsesequence, with the field
%                   binned (true for each binned kind-1 dimension)
%     Rel           relaxation, with fields T1, T2 (µs, Inf: no relaxation)
%     expandFactor  the binning buffers are 2^expandFactor times longer
%                   than the signal, along each binned dimension
%
%   Output:
%     y      signal: scalar (no increments), row vector (1 dimension) or
%            array with one array dimension per kind-1 dimension; with
%            separate pathways, see directSignal
%     rates  distinct decay rates (1/µs) of the pathways, one row per group
%            of pathways and one column per kind-1 dimension
%     nOff   number of resonance offsets (largest over the points)
function [y,rates,nOff] = pathwaySignal(E,seq,Rel,expandFactor)

[~,pRates] = pathwayAmplitudes(seq,Rel);
rates = unique(pRates,'rows');

% Decay rate (1/µs) of the detected electron coherence, for the integral over
% the detection window (detectionOperator)
seq.detDecayRate = seq.detRelaxed/Rel.T2;

if ~any(seq.binned)
  [y,nOff] = directSignal(E,seq,Rel);
else
  stepDims = reshape(find(~seq.binned),1,[]);  % 1 x 0 if all are binned
  nPointsStep = seq.nPointsInc(stepDims);
  y = zeros([seq.nPointsInc 1 1]);
  at = repmat({':'},1,numel(seq.nPointsInc));  % position in y: all binned points
  nOff = 1;
  for iPt = 1:prod(nPointsStep)
    k = stepsAtPoint(nPointsStep,iPt);
    s = fixDelays(seq,stepDims,k);
    [yPt,nOffPt] = binnedSignal(E,s,Rel,expandFactor);
    at(stepDims) = num2cell(k+1);
    y(at{:}) = yPt;
    nOff = max(nOff,nOffPt);
  end
end
if isscalar(seq.nPointsInc) && ~isfield(seq,'outputPathways'), y = y(:).'; end

end

%-------------------------------------------------------------------------------
% binnedSignal  Signal over binned dimensions
%
%   [y,nOff] = binnedSignal(E,seq,Rel,expandFactor)
%
%   The peaks of each pathway are binned in the frequency domain (sf_peaks)
%   and Fourier transformed. The average over the inhomogeneous line is over
%   the offsets from offsetQuadrature.
%
%   Input:
%     E, Rel, expandFactor   see pathwaySignal
%     seq   parsed sequence, all kind-1 dimensions (1 or 2) are binned
%
%   Output:
%     y     signal, column vector (1 dimension) or matrix (2 dimensions)
%     nOff  number of resonance offsets
function [y,nOff] = binnedSignal(E,seq,Rel,expandFactor)

seq = prunePathways(seq,E.offWidth,E.offsetTolerance);

% Incremented intervals and their incrementation scheme
incIntervals = find(any(seq.incScheme~=0,2)).';
incScheme = seq.incScheme(incIntervals,:);

% One complex buffer per group of pathways with the same decay rates;
% sf_peaks adds to them in place
nPoints = [seq.nPointsInc 1];  % second dimension of length 1 for 1D
nPoints = nPoints(1:2);
[amplitude,pRates] = pathwayAmplitudes(seq,Rel);
[rates,~,group] = unique(pRates,'rows');
buffers = cell(1,size(rates,1));
for iG = 1:numel(buffers)
  buffers{iG} = complex(zeros([2^expandFactor*seq.nPointsInc 1]));
end

% With ideal pulses, refocused pathways do not depend on the offset: they
% are evaluated once, with weight 1.
sigma = E.offWidth/(2*sqrt(log(2)));  % 1/e half width of the line (MHz)
[offsets,offsetWeights] = offsetQuadrature(seq,E.offWidth,E.offsetTolerance);
nOff = numel(offsets);
[tMin,tMax] = netCoherenceRange(seq);
offsetFree = tMin==0 & tMax==0;

n = size(E.Ea,1);
chunks = entryChunks(E,max(1,floor(4e6/n^2)));
for iChunk = 1:numel(chunks)
  ec = chunks{iChunk};
  Ed0 = entrySlice(E,ec);
  for iOff = 1:nOff
    Ed = addOffsets(Ed0,Ed0.offCenter + offsets(iOff)*sigma(ec));
    if seq.tIntegrate>0, Ed.Det = detectionOperator(Ed,seq); end
    PulseSub = finitePulsePropagators(Ed,seq);
    memo = [];
    for p = 1:seq.nPathways
      if offsetFree(p)
        if iOff>1, continue; end
        wOff = 1;
      else
        wOff = offsetWeights(iOff);
      end
      [G,D,BL,BR,memo] = evaluatePathways(Ed,seq,p,PulseSub,memo);
      G = G.*(amplitude(p)*wOff*reshape(Ed.w,1,1,[]));
      buff = buffers{group(p)};  % shares its data with buffers{group(p)}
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

% Inverse Fourier transform, decays
y = 0;
for iG = 1:numel(buffers)
  buff = buffers{iG};
  td = ifft(buff,[],1);
  td = ifft(td(1:nPoints(1),:),[],2);
  td = td(:,1:nPoints(2))*numel(buff);
  for d = 1:numel(seq.dt)
    t = shiftdim((0:nPoints(d)-1).'*seq.dt(d),1-d);  % along dimension d
    td = td.*exp(-rates(iG,d)*t);
  end
  y = y + td;
end

end

%-------------------------------------------------------------------------------
% pathwayAmplitudes  Amplitudes and decay rates of the pathways
%
%   [amplitude,rates] = pathwayAmplitudes(seq,Rel)
%
%   Pathways decay with 1/T2 during intervals with electron coherence and with
%   1/T1 during intervals with electron populations. Only delays with
%   relaxation on (Opt.Relaxation) contribute: seq.tRelax, and
%   seq.incSchemeRelax for the incremented delays. The decay rate along a
%   dimension is the sum of the rates of the incremented intervals, each
%   weighted with how fast it gets longer.
%
%   Input:
%     seq        parsed sequence; uses co, pathwayprefactor, tRelax,
%                incSchemeRelax
%     Rel        relaxation, see pathwaySignal
%
%   Output:
%     amplitude  amplitude of each pathway at the first point, with the
%                relaxation until the start of the detection window,
%                nPathways x 1
%     rates      decay rates (1/µs) along the kind-1 dimensions, nPathways x
%                nDims
function [amplitude,rates] = pathwayAmplitudes(seq,Rel)
coherence = seq.co~=0;
rateInt = coherence/Rel.T2 + ~coherence/Rel.T1;  % in each interval
amplitude = seq.pathwayprefactor(:).*exp(-rateInt*seq.tRelax.');
rates = rateInt*seq.incSchemeRelax;
end

%-------------------------------------------------------------------------------
% chooseBinning  Binned or stepped computation of each kind-1 dimension
%
%   binnedDims = chooseBinning(OptBinning,seq,nStates,nEntries)
%
%   Along a binned dimension, the peaks of each pathway are binned in the
%   frequency domain (sf_peaks). With K incremented intervals, a pathway
%   has nStates^(2K) peaks per entry, independent of the number of points.
%   Along a stepped dimension, the signal is computed point by point, with
%   fixed delays at each point; this is exact and costs a pathway
%   evaluation per point.
%
%   With 'auto', no dimension is binned if all kind-1 dimensions together
%   have at most 64 points (exact, cheap), or if there is a transient: it
%   oscillates at the resonance offsets, for which binning is inaccurate
%   (errors up to 10%), and directSignal is exact and fast. Otherwise,
%   of the possible choices (binningProblem), the one with the smallest
%   estimated run time is used (binningCost).
%
%   Input:
%     OptBinning   Opt.Binning: 'auto', true or false for all kind-1
%                  dimensions, or one true/false per dimension of the
%                  experiment (Exp.nPoints), then the transient (if any)
%     seq          parsed sequence
%     nStates      number of nuclear states
%     nEntries     number of entries
%
%   Output:
%     binnedDims   true for each binned dimension of the experiment, 1 x
%                  numel(seq.kind)
function binnedDims = chooseBinning(OptBinning,seq,nStates,nEntries)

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
    if ~isempty(binningProblem(seq,binned)), continue; end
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
msg = binningProblem(seq,binnedDims(kind1));
if ~isempty(msg)
  error('Opt.Binning: %s.',msg);
end

end

%-------------------------------------------------------------------------------
% binningProblem  Why a choice of binned dimensions is not possible
%
%   msg = binningProblem(seq,binned)
%
%   Binning is limited to 2 dimensions and to K <= 4 incremented intervals
%   (nStates^(2K) peaks per pathway and entry).
%
%   Input:
%     seq          parsed sequence
%     binned       true for each binned kind-1 dimension
%
%   Output:
%     msg          the reason, '' if the choice is possible
function msg = binningProblem(seq,binned)
msg = '';
K = sum(any(seq.incScheme(:,binned)~=0,2));
if sum(binned)>2
  msg = 'at most 2 dimensions can be binned';
elseif K>4
  msg = sprintf(['binning is limited to 4 incremented intervals, but the binned ' ...
    'dimensions change %d intervals; compute a dimension point by point (false)'],K);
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
% directSignal  Signal computed directly at each point, without binning
%
%   [y,nOff] = directSignal(E,seq,Rel)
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
%   Without a transient, the detection window is a single point, t = 0.
%
%   Other incremented delays have a fixed length at each of their points.
%   The propagators of the pulses and the free evolution during detection
%   do not depend on them, and are computed once for all points.
%
%   Average over the inhomogeneous line: with ideal pulses, it is
%   exp(-(pi*sigma*Tnet)^2) for a pathway with the net electron coherence
%   time Tnet at t. With finite pulses, rho depends on the resonance offset,
%   and with echo integration (seq.tIntegrate), Tnet changes during the
%   window. The average is then over the offsets from offsetQuadrature.
%   With finite pulses and without echo integration, the signal of a pathway
%   is computed only at the times t when the line has not dephased it
%   (dephasingTime), and is zero otherwise. Few offsets are then sufficient,
%   also for long transients: with more time between the points of interest,
%   the offsets would otherwise have to be closer, to keep the average from
%   giving false echoes at times when the signal has vanished.
%
%   Echo integration uses a single point, with the operator from
%   detectionOperator instead of M.
%
%   During detection, all pathways evolve in the same way, except for the
%   dephasing with Tnet. So the rho of pathways with equal Tnet are added up
%   before detection (all pathways, without line or with echo integration).
%   To get the signals of the pathways separately (seq.outputPathways), only
%   the rho of pathways with the same coherence orders are added up. These
%   pathways differ in the alpha and beta populations.
%
%   Input:
%     E, seq, Rel   see pathwaySignal; a transient is the last kind-1
%                   dimension of seq
%
%   Output:
%     y     signal, with one array dimension per kind-1 dimension. With
%           seq.outputPathways, these pathways are an additional last
%           dimension.
%     nOff  number of resonance offsets
function [y,nOff] = directSignal(E,seq,Rel)

separatePathways = isfield(seq,'outputPathways');
if separatePathways, nOutputs = size(seq.outputPathways,1); else, nOutputs = 1; end

nPoints = seq.nPointsInc;
if isempty(seq.transientAxis)
  % single detection point: a transient with one point
  seq.incScheme(:,end+1) = (1:seq.N).'==seq.N;
  seq.incSchemeRelax(:,end+1) = 0;
  seq.dt(end+1) = 0;
  seq.nPointsInc(end+1) = 1;
end
nT = seq.nPointsInc(end);
t = (0:nT-1)*seq.dt(end);  % detection times (µs), from the start of the window
sigma = E.offWidth/(2*sqrt(log(2)));  % 1/e half width of the line (MHz)

% Average over the inhomogeneous line. The signal of a pathway is computed
% where abs(Tnet) is at most tDephased (1 x nE, Inf: everywhere).
exactLineAverage = ~seq.finitePulses && seq.tIntegrate==0;
tDephased = Inf(size(sigma));
if exactLineAverage
  offsets = 0; offsetWeights = 1;
else
  seq = prunePathways(seq,E.offWidth,E.offsetTolerance);
  skipDephased = seq.tIntegrate==0;
  if skipDephased, tDephased = dephasingTime(seq,sigma,E.offsetTolerance); end
  [offsets,offsetWeights] = offsetQuadrature(seq,E.offWidth,E.offsetTolerance,skipDephased);
end
nOff = numel(offsets);
lineDephases = any(sigma>0) && seq.tIntegrate==0;  % depends on Tnet
lineDecay = exactLineAverage && lineDephases;  % exact decay with Tnet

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
  s.amplitude = pathwayAmplitudes(s,Rel);
  if separatePathways
    [~,s.group] = ismember(seq.co,seq.outputPathways,'rows');
    s.Tnet = seq.outputPathways*s.t.';  % coherence orders times evolution times
  elseif lineDephases
    [s.Tnet,~,s.group] = uniquetol(t0 + tStep(:,stepDims)*k.',1e-12);
  else
    s.Tnet = 0;  % not used
    s.group = ones(seq.nPathways,1);
  end
  % leave out pathways that are dephased at all detection times for all
  % entries (pathways that vanish at this point might not have a group)
  detected = any(abs(s.Tnet(:)-t)<=max([tDephased 0]),2);  % one per group
  contributing = find(s.amplitude~=0);
  s.amplitude(contributing(~detected(s.group(contributing)))) = 0;
  points{iPt} = s;
end

y = zeros(nPts,nT,nOutputs);
n = size(E.Ea,1);
chunks = entryChunks(E,max(1,floor(2e6/(n*max(n,nT)))));
for iChunk = 1:numel(chunks)
  ec = chunks{iChunk};
  Ed0 = entrySlice(E,ec);
  Ed0 = addOffsets(Ed0,Ed0.offCenter);
  w = reshape(Ed0.w,1,1,[]);
  sigma_ = reshape(sigma(ec),1,1,[]);
  tDephased_ = reshape(tDephased(ec),1,1,[]);

  % free evolution of the two manifolds during detection (n x nT x K), at
  % the center of the line
  evolveA = exp(+2i*pi*Ed0.Ea3.*t);
  evolveB = exp(-2i*pi*Ed0.Eb3.*t);

  for iOff = 1:nOff
    offset = offsets(iOff)*sigma_;  % MHz, from the center of the line
    Ed = addOffsets(Ed0,offset(:).');
    PulseSub = finitePulsePropagators(Ed,seq);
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
        % the detected coherence has order -1, so Tnet decreases with t
        Tnet = s.Tnet(g) - t;
        idx = abs(Tnet)<=max(tDephased_);  % times with signal from any entry
        evolveA_ = evolveA; evolveB_ = evolveB; offsetPhase_ = offsetPhase;
        if ~all(idx)  % indexing copies the arrays, avoid it if all times are needed
          evolveA_ = evolveA(:,idx,:);
          evolveB_ = evolveB(:,idx,:);
          offsetPhase_ = offsetPhase(:,idx,:);
        end
        V = sum(evolveB_.*pagemtimes(rho{g}.*overlap,evolveA_),1);  % 1 x nnz(idx) x K
        V = w.*V.*offsetPhase_;
        if lineDecay
          V = V.*exp(-(pi*sigma_.*Tnet).^2);
        else
          V = V.*(abs(Tnet(idx))<=tDephased_);
        end
        if separatePathways, iOut = g; else, iOut = 1; end
        y(iPt,idx,iOut) = y(iPt,idx,iOut) + offsetWeights(iOff)*sum(V,3);
      end
    end
  end
end

% Relaxation of the detected electron coherence, the same for all pathways
y = y.*exp(-seq.detDecayRate*t);

y = reshape(y,[nPoints nOutputs 1 1]);

end

%-------------------------------------------------------------------------------
% fixDelays  Sequence at a point along some kind-1 dimensions
%
%   s = fixDelays(seq,dims,k)
%
%   Lengthens the intervals by k steps along the kind-1 dimensions dims and
%   removes these dimensions: in s, the delays at this point are ordinary
%   delays with fixed lengths. The fields kind1Dims and binned are not updated.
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
s.incScheme(:,dims) = [];
s.incSchemeRelax(:,dims) = [];
s.dt(dims) = [];
s.nPointsInc(dims) = [];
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
% entrySlice  Extract the data of some entries
%
%   Ed = entrySlice(E,ec)
%
%   Input:
%     E   entries, see the header of sf_engine_subspace
%     ec  entry indices
%
%   Output:
%     Ed  data of the entries, in page form (n x 1 x K, n x n x K), see the
%         header of sf_engine_subspace
function Ed = entrySlice(E,ec)
K = numel(ec);
n = size(E.Ea,1);
Ed.Ea = E.Ea(:,ec);
Ed.Eb = E.Eb(:,ec);
Ed.Ea3 = reshape(Ed.Ea,n,1,K);
Ed.Eb3 = reshape(Ed.Eb,n,1,K);
Ed.M = E.M(:,:,ec);
Ed.Mt = pagectranspose(Ed.M);
Ed.Det = Ed.M;
Ed.w = E.w(ec);
Ed.dE0 = E.dE0(ec);
Ed.offCenter = E.offCenter(ec);
Ed.offWidth = E.offWidth(ec);
Ed.moment = E.moment(ec);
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
% netCoherenceRange  Range of the net electron coherence time of each pathway
%
%   [tMin,tMax,tPulses] = netCoherenceRange(seq)
%
%   Input:
%     seq         parsed sequence; uses t, isRF, Pulse, nPointsInc,
%                 tIntegrate and the fields used by netCoherenceTimes
%
%   Output:
%     tMin, tMax  smallest and largest net coherence time (µs) over all points
%                 and the detection window, widened by the total length of
%                 the finite microwave pulses, nPathways x 1. Both are
%                 exactly 0 for a pathway that is refocused at all points,
%                 so that its signal does not depend on the resonance offset.
%     tPulses     total length (µs) of the finite microwave pulses
function [tMin,tMax,tPulses] = netCoherenceRange(seq)

% Range over the incremented delays and the detection window
[t0,tStep] = netCoherenceTimes(seq);
dT = tStep.*(seq.nPointsInc(:).'-1);
tMin = t0 + sum(min(dT,0),2) - seq.tIntegrate;  % decreases during detection (order -1)
tMax = t0 + sum(max(dT,0),2);

% Add total length of finite microwave pulses, since their propagators vary
% with the offset on the scale of 1/tp
tp = [seq.Pulse.tp];
tPulses = sum(tp(~seq.isRF & ~[seq.Pulse.ideal]));
tMin = tMin - tPulses;
tMax = tMax + tPulses;

% Remove rounding errors, so that refocused pathways have exactly 0
tRounding = 1e-12*max([1 seq.t]);  % µs
tMin(abs(tMin)<=tRounding) = 0;
tMax(abs(tMax)<=tRounding) = 0;
end

%-------------------------------------------------------------------------------
% dephasingTime  Net coherence time at which the line has dephased a signal
%
%   tDephased = dephasingTime(seq,sigma,tol)
%
%   The line makes the signal decay as exp(-(pi*sigma*t)^2) with the net
%   coherence time t, which drops to tol at t = sqrt(log(1/tol))/(pi*sigma).
%   Finite pulses spread t by up to their total length.
%
%   Input:
%     seq        parsed sequence; uses the fields used by netCoherenceRange
%     sigma      1/e half widths (MHz) of the line
%     tol        remaining signal, relative to the signal without dephasing
%                (Opt.OffsetTolerance)
%
%   Output:
%     tDephased  net coherence times (µs) of the free evolution above which
%                the signal is below tol, same size as sigma; Inf for
%                sigma = 0
function tDephased = dephasingTime(seq,sigma,tol)
[~,~,tPulses] = netCoherenceRange(seq);
tDephased = sqrt(log(1/tol))./(pi*sigma) + tPulses;
end

%-------------------------------------------------------------------------------
% prunePathways  Remove pathways that the inhomogeneous line fully dephases
%
%   seq = prunePathways(seq,offWidth,tol)
%
%   Removes the pathways whose signal is negligible at all points. They would
%   need many offsets (see offsetQuadrature) without adding to the signal.
%   If no pathway is left, one is kept, with zero amplitude.
%
%   Input:
%     seq       parsed sequence; uses the fields with one row per pathway and
%               those used by netCoherenceRange
%     offWidth  FWHM (MHz) of the offset distribution of each entry, 1 x nE
%     tol       largest remaining signal of a pruned pathway, relative to its
%               signal without dephasing (Opt.OffsetTolerance)
%
%   Output:
%     seq       parsed sequence without the pruned pathways
function seq = prunePathways(seq,offWidth,tol)

% The narrowest line dephases the slowest
sigmaMin = min(offWidth)/(2*sqrt(log(2)));  % 1/e half width (MHz)
if isempty(sigmaMin) || sigmaMin==0, return; end

% The line makes the signal decay as exp(-(pi*sigma*t)^2) with the net
% coherence time t. This drops to tol at tDephased.
tDephased = sqrt(log(1/tol))/(pi*sigmaMin);
[tMin,tMax] = netCoherenceRange(seq);
prune = tMin>tDephased | tMax<-tDephased;
if all(prune)
  prune(1) = false;
  seq.pathwayprefactor(1) = 0;
end

seq.ctp(prune,:) = [];
seq.co(prune,:) = [];
seq.echoTimes(prune) = [];
seq.idxPulseL(prune,:) = [];
seq.idxPulseR(prune,:) = [];
seq.idxFreeL(prune,:) = [];
seq.idxFreeR(prune,:) = [];
seq.pathwayprefactor(prune) = [];
seq.nPathways = numel(seq.pathwayprefactor);
end

%-------------------------------------------------------------------------------
% offsetQuadrature  Offsets and weights for the average over the EPR line
%
%   [offsets,weights] = offsetQuadrature(seq,offWidth,tol)
%   [offsets,weights] = offsetQuadrature(seq,offWidth,tol,skipDephased)
%
%   Uses the trapezoid rule over the Gaussian line, with as few offsets as
%   tol allows, and a single offset if the signal is offset-independent.
%
%   Input:
%     seq       parsed sequence, from prunePathways; uses pathwayprefactor
%               and the fields used by netCoherenceRange
%     offWidth  FWHM (MHz) of the offset distribution of each entry, 1 x nE
%     tol       error target (Opt.OffsetTolerance), relative to the signal
%     skipDephased  true if the caller sets the signal of a pathway to zero
%               at net coherence times beyond dephasingTime, so that the
%               average has to be accurate only up to there (default false)
%
%   Output:
%     offsets   offsets from the line center, in units of the 1/e half width
%               sigma of each entry, 1 x nOffsets
%     weights   weights, 1 x nOffsets, sum 1
function [offsets,weights] = offsetQuadrature(seq,offWidth,tol,skipDephased)
if nargin<4, skipDephased = false; end

% Get largest 1/e half width (MHz)
sigmaMax = max([offWidth 0])/(2*sqrt(log(2)));

% Get longest net coherence time away from refocusing, over all pathways with
% nonzero amplitude
[tMin,tMax,tPulses] = netCoherenceRange(seq);
contributing = seq.pathwayprefactor~=0;
Teff = max(abs([0; tMin(contributing); tMax(contributing)]));

% Limit it to the times at which the signal is needed. The pulses spread the
% net coherence time around these by up to their total length. The step
% below is then still most restrictive for the largest sigma.
if skipDephased
  Teff = min(Teff,dephasingTime(seq,sigmaMax,tol)+tPulses);
end

% Use only the line center if the signal is offset-independent
if sigmaMax==0 || Teff==0
  offsets = 0;
  weights = 1;
  return
end

% Determine maximum offset in units of sigma, such that the total weight of
% the two tails beyond it is tol
offsetMax = erfcinv(tol);

% Determine largest step in units of sigma that keeps the aliasing error of
% the trapezoid rule at about tol. A step h adds copies of the signal,
% shifted in net coherence time by 1/(h*sigma). The line makes the signal
% decay as exp(-(pi*sigma*t)^2), which drops to tol at t = c/(pi*sigma).
% The copies are negligible if they are shifted by at least
% Teff + c/(pi*sigma). This is most restrictive for the largest sigma.
c = sqrt(log(1/tol));
hMax = 1/(sigmaMax*Teff + c/pi);

% Set up offsets, symmetric about the line center, with step <= hMax
nHalf = ceil(offsetMax/hMax);  % number of steps on each side of the center
nOffsets = 2*nHalf + 1;
offsets = linspace(-offsetMax,offsetMax,nOffsets);

% Calculate weights for the trapezoid rule, normalized to sum 1
weights = exp(-offsets.^2);
weights([1 end]) = weights([1 end])/2;  % end points belong to one interval only
weights = weights/sum(weights);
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
  nu1 = seq.Pulse(i).Flip/(2*pi*tp)*Ed.moment;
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
moment = reshape(Ed.moment,1,1,[]);  % transition moments |<a|S+|b>|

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
  max(abs(E.Ea(:))) + max(abs(E.Eb(:)));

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
%   Between two incremented delays, the state evolves as L*rho*R, where L is
%   the propagator for the left (ket) side of the pathway and R the conjugate
%   transpose of the propagator for its right (bra) side (segmentPropagator).
%   Operands are diagonal (n x 1 x K) or full (n x n x K).
%
%   Input:
%     Ed        entry data, from entrySlice
%     seq       parsed sequence
%     p         pathway index
%     PulseSub  finite pulse sub-propagators, from finitePulsePropagators;
%               not used for ideal pulses
%     memo      cache of the products of earlier pathways, optional, see
%               segmentPropagator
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
  intervals = segStart(iSeg):segEnd(iSeg);
  [L,memo] = segmentPropagator(Ed,seq,PulseSub,intervals,seq.idxPulseL(p,intervals),memo);
  [R,memo] = segmentPropagator(Ed,seq,PulseSub,intervals,seq.idxPulseR(p,intervals),memo);
  if size(R,2)==1, R = conj(R); else, R = pagectranspose(R); end
  if iSeg==nSeg
    D = mul(mul(R,Ed.Det),L);
  elseif iSeg==1
    G = toFull(mul(L,R),Ed.n);
  else
    BL{iSeg-1} = toFull(L,Ed.n);
    BR{iSeg-1} = toFull(R,Ed.n);
  end
end
end

%-------------------------------------------------------------------------------
% segmentPropagator  Propagator over consecutive intervals
%
%   [U,memo] = segmentPropagator(Ed,seq,PulseSub,intervals,blocks,memo)
%
%   Pathways share many of these products, on the left and on the right side.
%   So the products over the first 1, 2, ... intervals are cached.
%
%   Input:
%     Ed, seq, PulseSub   see evaluatePathways
%     intervals  indices of the intervals, can be empty
%     blocks     propagator block in each interval, see stepBlock
%     memo       cache, structure with cell array fields keys (first interval
%                and blocks of a product) and vals (the product)
%
%   Output:
%     U          propagator, diagonal (n x 1 x K) or full (n x n x K); empty
%                (identity) without intervals
%     memo       updated cache
function [U,memo] = segmentPropagator(Ed,seq,PulseSub,intervals,blocks,memo)
U = [];
for j = 1:numel(intervals)
  key = char([intervals(1) blocks(1:j)]);
  cached = find(strcmp(memo.keys,key),1);
  if ~isempty(cached)
    U = memo.vals{cached};
  else
    U = mul(stepBlock(Ed,seq,PulseSub,intervals(j),blocks(j)),U);
    memo.keys{end+1} = key;
    memo.vals{end+1} = U;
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
%   M(j,i) by (exp(z*T)-1)/z (sf_expintegral). This is exact. The
%   full-space engine does the same (detectionOperator in sf_propagate).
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
Det = Ed.M.*sf_expintegral(z,T);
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

% mul  Compute A*B for stacks of matrices
%
%   X = mul(A,B)
%
%   Input:
%     A, B  stacks of matrices, empty (identity), diagonal (n x 1 x K) or
%           full (n x n x K)
%
%   Output:
%     X     product A*B, diagonal or full; empty if both A and B are empty
function X = mul(A,B)
if isempty(A)
  X = B;
elseif isempty(B)
  X = A;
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


%===============================================================================
% fieldReversalShortcut  Shortcut for the field-reversed partners
%
%   shortcut = fieldReversalShortcut(seq,Rel)
%
%   Determines how to obtain the field-reversed partners of a partial-sphere
%   grid. Reversing the field keeps the energies and turns M into conj(M),
%   so each propagator becomes its transpose (conj(H) = H.' for Hermitian
%   H). The reversed signal is therefore that of the same orientation for
%   the time-reversed sequence, V(-n,seq) = V(n,seq'). If seq' is equivalent
%   to seq (e.g. 2p, 3p, 4p ESEEM with ideal pulses, square HYSCORE), the
%   reversed signal follows from the signal itself. The check evaluates a
%   random small system with M and conj(M) at a few points, without binning.
%   It includes relaxation, which can break the symmetry if it is on only
%   during some of the delays (Opt.Relaxation).
%
%   Input:
%     seq       parsed sequence, from sf_parsesequence
%     Rel       relaxation, see pathwaySignal
%
%   Output:
%     shortcut  "conj": the reversed signal is the complex conjugate of the
%               signal; "conjtranspose": it is the conjugate transpose;
%               "compute": the partners have to be computed
function shortcut = fieldReversalShortcut(seq,Rel)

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
    S(it,rev) = pointSignal(Ed,seq,Rel,pts(it,:));
    if nDims==2
      Ssw(it,rev) = pointSignal(Ed,seq,Rel,pts(it,[2 1]));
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
%   v = pointSignal(Ed,seq,Rel,k)
%
%   Evaluates the signal without binning.
%
%   Input:
%     Ed   entry data of a single entry
%     seq  parsed sequence
%     Rel  relaxation, see pathwaySignal
%     k    number of increments along each incremented dimension, 0-based
%
%   Output:
%     v    signal at this point
function v = pointSignal(Ed,seq,Rel,k)
s = fixDelays(seq,1:numel(seq.kind1Dims),k);
amplitude = pathwayAmplitudes(s,Rel);
v = 0;
for p = 1:seq.nPathways
  [~,D] = evaluatePathways(Ed,s,p,[]);
  v = v + amplitude(p)*trace(D);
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
    'during the RF pulse. Select them with Exp.Pathways (''echo'', or e.g. ''+00-'' for Mims ENDOR), ' ...
    'or use Opt.Method = ''fullspace''.']);
end

% With ideal pulses, the average over the inhomogeneous line is exact and
% needs no offsets, so there is no need to prune
if seq.finitePulses
  seq = prunePathways(seq,E.offWidth,E.offsetTolerance);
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
y = zeros(1,numel(rfFreqs));
yBaseline = 0;
nDirections = 1;
converged = true;
n = size(E.Ea,1);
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
n = size(E.Ea,1);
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
Ed0 = entrySlice(E,ec);
for iOff = 1:nOff
  Ed = addOffsets(Ed0,Ed0.offCenter + offsets(iOff)*sigma);
  PulseSub = finitePulsePropagators(Ed,seqG);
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

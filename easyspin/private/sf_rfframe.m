% sf_rfframe  Nuclear RF frame and rotating-wave error for RF pulses
%
%   [rfFrame,rwaError,Xp,aboveThreshold] = sf_rfframe(H,V,X0,Spins,nElectrons,drive)
%   ... = sf_rfframe(H,V,X0,Spins,nElectrons,drive,largestOnly)
%
%   RF pulses are propagated in a frame that rotates about the generator
%   G = V*diag(f)*V', which is diagonal in the eigenbasis V of H, so that H
%   commutes with G exactly and is not truncated (see rfFramePropagators in
%   sf_propagate). Each eigenstate k (column k of V, assigned to product
%   state k by sf_eigenbasis) gets the label f(k) = sum over nuclei i of
%   s_i*m_i(k), where m_i(k) is the m of nucleus i in that product state,
%   and s_i = +1 or -1 is the sense of precession of nucleus i in the
%   electron mS manifold of k: the sign of tr(P_mS*Iz_i*H), the first-order
%   z frequency of nucleus i in the manifold (+1 if zero). The sense can
%   differ between the manifolds, e.g. if the hyperfine coupling is larger
%   than twice the nuclear Zeeman frequency. With these labels, the energy
%   of the states rises with f along the NMR transitions, so all of them
%   rotate with the frame. Without electron spins (nElectrons = 0, e.g. the
%   nuclear Hamiltonian of one electron manifold), all states form one
%   manifold.
%
%   Hamiltonian in the frame: for the RF field 2*Re(c*exp(2i*pi*F*t))*X0,
%   with the complex amplitude c (mT) and the frame frequency F (MHz), the
%   Hamiltonian in the eigenbasis (X = V'*X0*V), within the rotating-wave
%   approximation (see below), is
%
%     H_rot = diag(E - F*f) + conj(c)*Xp + c*Xp'
%
%   where Xp holds the elements X(k,l) with f(k)-f(l) = +1 (zero
%   elsewhere). A propagator in the frame, U_rot, is the lab-frame
%   propagator P(t1)*U_rot*P(t0)' from t0 to t1, P(t) = V*exp(-2i*pi*F*f*t)*V'.
%   A phase phi of the RF field (c -> c*exp(1i*phi)) rotates U_rot about G:
%   U_rot -> d.*U_rot.*d' with d = exp(-1i*phi*f).
%
%   Rotating-wave approximation: of the RF field, H_rot keeps only the part
%   that rotates with the frame, i.e. the term c*X(k,l) where f(k)-f(l) = -1,
%   and its Hermitian conjugate. Relative to H, a dropped term c*X(k,l)
%   oscillates at E(k)-E(l)+F. Its leading effect is a Bloch-Siegert shift,
%   which, relative to the nutation frequency, is the ratio of its amplitude
%   |c*X(k,l)| to the frequency distance |E(k)-E(l)+F|. The error of a
%   pulse is the largest ratio over all dropped terms, with F anywhere in
%   the frequency band of the pulse. The approximation is used where this
%   error is at most rwaThreshold = 0.01. This bounds the Bloch-Siegert
%   shift relative to the nutation frequency. Nuclear coherences at the
%   start of an RF pulse are changed by the counter-rotating field to first
%   order in the error, which is a few 1e-4 of the echo at an error of
%   0.01, and can be several percent of a weak ENDOR effect. The lab frame
%   (Opt.SimFreq = 0) has no such error.
%
%   RF field directions: X0 holds the RF operators of one or two field
%   directions. With two, n1 and n2, the RF field can point along any
%   direction u1*n1 + u2*n2 (u real, u1^2+u2^2 = 1), with the operator
%   u1*X0{1} + u2*X0{2}. The error is the largest over all these
%   directions, so that the choice of stepped pulses is the same for all of
%   them (a smooth signal for the average over the RF field direction).
%   For the elements a and b of a dropped term in X{1} and X{2}, the
%   largest amplitude |u1*a + u2*b| is the square root of the largest
%   eigenvalue of real([a b]'*[a b]). Xp is linear in X0, so Xp of a
%   direction is u1*Xp{1} + u2*Xp{2}.
%
%   Input:
%     H           Hamiltonian (MHz) in the simulation frame, commuting with
%                 the total electron Sz
%     V           eigenvectors of H, from sf_eigenbasis
%     X0          RF excitation operators (MHz/mT), product basis, cell
%                 array with one or two operators: the field B2 (mT) along
%                 the direction of X0{k} gives B2*X0{k}
%     Spins       spin quantum numbers (Sys.Spins), electrons first
%     nElectrons  number of electron spins (0 for nuclei only)
%     drive       RF pulses, one row per pulse and point: largest field
%                 amplitude (mT), lowest and highest frequency of the band
%                 (MHz); zeros(0,3) if there are none
%     largestOnly true to return only the largest error over all rows of
%                 drive (default false). This needs only the frequency
%                 distance of each dropped term to the nearest band, found by
%                 a sorted search, and is faster for many rows.
%
%   Output:
%     rfFrame         structure with the fields
%       V               eigenvectors of H (columns), as input
%       E               eigenvalues (MHz), column
%       f               labels, column
%                     The caller adds Xp for the RF field direction (see
%                     rfFramePropagators in sf_propagate).
%     rwaError        relative error of the rotating-wave approximation for
%                     each row of drive, the largest over the RF field
%                     directions, column (Inf if a dropped term is resonant);
%                     with largestOnly, the largest over all rows (0 without
%                     rows)
%     Xp              for each operator in X0, the elements of X with
%                     f(k)-f(l) = +1, zero elsewhere, cell array
%     aboveThreshold  true where rwaError exceeds rwaThreshold (the pulse
%                     must be computed without the rotating-wave
%                     approximation), same size as rwaError

function [rfFrame,rwaError,Xp,aboveThreshold] = sf_rfframe(H,V,X0,Spins,nElectrons,drive,largestOnly)

if nargin<7, largestOnly = false; end

% Largest relative error of the rotating-wave approximation (see above).
% Measured deviation of the full-space engine from lab-frame stepping (largest
% difference relative to the largest signal, single orientation) for the
% estimated error eps: Mims ENDOR of 1H at 350 mT with RF pi pulses of
% 2.5, 5, 10, 20 us: eps = 3.7e-3, 1.9e-3, 9.3e-4, 4.6e-4, deviation
% 9.6e-3, 3.1e-3, 1.3e-3, 9.4e-4; 14N with |A| > 2*nuL, 10 us: eps =
% 2.0e-3, deviation 1.6e-3; time-domain ENDOR with 1 us RF pi/2 pulses:
% eps = 4.2e-3, deviation 5.9e-3. The deviation is 0.8 to 2.6 times eps.
% Relative to the ENDOR effect, the deviation is larger where nuclear
% coherences are present at the start of the RF pulse (1H Mims ENDOR in a
% powder: 0.2-10%, oscillating with the delay before the RF pulse), and
% does not shrink with a weaker RF field.
rwaThreshold = 0.01;

E = real(diag(V'*H*V));

% Electron manifold of each product state
mS = zeros(size(H,1),1);
for iSpin = 1:nElectrons
  mS = mS + full(diag(sop(Spins,[iSpin,3])));
end
[~,~,manifold] = unique(mS);

% Labels: m of each nucleus, signed by its sense of precession in the
% manifold, tr(P_mS*Iz*H) = sum of m.*diag(H) over the manifold
Hdiag = real(diag(H));
f = zeros(size(H,1),1);
for iSpin = nElectrons+1:numel(Spins)
  m = full(diag(sop(Spins,[iSpin,3])));
  for iManifold = 1:max(manifold)
    inManifold = manifold==iManifold;
    s = sign(sum(m(inManifold).*Hdiag(inManifold)));
    if s==0, s = 1; end
    f(inManifold) = f(inManifold) + s*m(inManifold);
  end
end

rfFrame.V = V;
rfFrame.E = E;
rfFrame.f = f;
kept = abs(f-f.'-1)<1e-9;
X = cell(size(X0));
Xp = cell(size(X0));
for k = 1:numel(X0)
  X{k} = V'*X0{k}*V;
  Xp{k} = X{k}.*kept;
end

% Largest amplitude of each element over the RF field directions
if numel(X)==1
  Xabs = abs(X{1});
else
  p = abs(X{1}).^2;
  q = abs(X{2}).^2;
  r = real(conj(X{1}).*X{2});
  Xabs = sqrt((p+q)/2 + sqrt(((p-q)/2).^2 + r.^2));
end

% Dropped terms c*X(k,l): amplitude per mT and the RF frequency E(l)-E(k)
% at which the term is static
dropped = abs(f-f.'+1)>1e-9;
isTerm = dropped & Xabs>1e-12*max(Xabs(:));
resonance = E.' - E;
amplitude = Xabs(isTerm);
resonance = resonance(isTerm);

% Rotating-wave error of each pulse: ratio of the amplitude of each dropped
% term to its frequency distance from the band of the pulse
if largestOnly
  rwaError = largestError(amplitude,resonance,drive);
else
  rwaError = zeros(size(drive,1),1);
  for r = 1:size(drive,1)
    distance = max(max(drive(r,2)-resonance,resonance-drive(r,3)),0);
    rwaError(r) = max([0; drive(r,1)*amplitude./distance]);
  end
end
aboveThreshold = rwaError>rwaThreshold;

end


%===============================================================================
% largestError  Largest rotating-wave error over all RF pulses and points
%
%   err = largestError(amplitude,resonance,drive)
%
%   For the rows of drive with the same field amplitude B2, the largest
%   ratio of each term is B2*amplitude over its distance to the nearest
%   band. With the bands sorted by their lowest frequency, the bands
%   starting at or below a resonance x are the first c of them, and the
%   nearest of them is at max(x - (highest frequency among them), 0); the
%   nearest band above x starts at the (c+1)-th lowest frequency.
%
%   Input:
%     amplitude  amplitude of each dropped term per mT, column
%     resonance  RF frequency (MHz) at which each term is static, column
%     drive      see sf_rfframe
%
%   Output:
%     err        largest error (0 without terms or rows, Inf if a term is
%                resonant)
function err = largestError(amplitude,resonance,drive)
err = 0;
if isempty(amplitude), return; end
for B2 = unique(drive(:,1)).'
  band = drive(drive(:,1)==B2,2:3);
  [low,~,iLow] = unique(band(:,1));  % sorted
  high = cummax(accumarray(iLow,band(:,2),[],@max));
  c = discretize(resonance,[-Inf; low; Inf]) - 1;  % bands starting at or below
  distance = Inf(size(resonance));
  below = c>0;
  distance(below) = max(resonance(below) - high(c(below)),0);
  above = c<numel(low);
  distance(above) = min(distance(above),low(c(above)+1) - resonance(above));
  err = max(err,B2*max(amplitude./distance));
end
end

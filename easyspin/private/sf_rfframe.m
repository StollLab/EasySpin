% sf_rfframe  Nuclear RF frame and rotating-wave error for RF pulses
%
%   [rfFrame,rwaError,Xp,aboveThreshold] = sf_rfframe(H,V,X0,Spins,nElectrons,drive)
%   ... = sf_rfframe(H,V,X0,Spins,nElectrons,drive,largestOnly)
%
%   Sets up the frame in which RF pulses are propagated with the
%   rotating-wave approximation (see rfFramePropagators in sf_propagate),
%   and estimates the error of that approximation for each RF pulse.
%
%   Input:
%     H           Hamiltonian (MHz), commuting with the total electron Sz
%     V           eigenvectors of H, from sf_eigenbasis
%     X0          RF operators (MHz/mT) for one or two field directions,
%                 cell array
%     Spins       spin quantum numbers, electrons first
%     nElectrons  number of electron spins
%     drive       one row per RF pulse and point: largest amplitude (mT),
%                 lowest and highest frequency of the band (MHz), length
%                 tp (µs)
%     largestOnly true to return only the largest error over all rows
%                 (default false)
%
%   Output:
%     rfFrame         fields V, E (eigenvalues, MHz) and f (labels)
%     rwaError        rotating-wave error of each row of drive
%     Xp              kept part of each RF operator, cell array
%     aboveThreshold  true where rwaError exceeds 0.01 (pulse is stepped)
%
%   The frame rotates about G = V*diag(f)*V', which is diagonal in the
%   eigenbasis of H, so H is not truncated. The label of eigenstate k is
%   f(k) = sum over nuclei i of s_i*m_i(k), where m_i(k) is the m of
%   nucleus i in the product state assigned to k by sf_eigenbasis, and
%   s_i = +1 or -1 is its sense of precession in the mS manifold of k.
%   Then the energy rises with f along every NMR transition, so the RF
%   field drives all of them in the same sense. For the RF field
%   2*Re(c*exp(2i*pi*F*t))*X0, with complex amplitude c (mT) and frequency
%   F (MHz), and X = V'*X0*V,
%
%     H_rot = diag(E - F*f) + conj(c)*Xp + c*Xp'
%
%   where Xp holds the elements X(k,l) with f(k)-f(l) = +1: the part of the
%   RF field that is static in the frame. All other terms oscillate and are
%   dropped. An RF phase phi turns a propagator U_rot into d.*U_rot.*d',
%   with d = exp(-1i*phi*f).
%
%   A dropped term c*X(k,l) oscillates at Delta = E(k)-E(l)+F relative to H,
%   its distance from resonance. Its error is
%
%     |c*X(k,l)|/max(|Delta|,1/(pi*tp))
%
%   Far from resonance, this is the Bloch-Siegert shift relative to the
%   nutation frequency. Within the spectral width 1/(pi*tp) of the pulse,
%   it is half the first-order transfer amplitude 2*pi*|c*X(k,l)|*tp, so
%   the pulse length limits the error. The error of a pulse is the largest
%   over the dropped terms, the frequency band and, with two operators in
%   X0, the field directions in their plane.

function [rfFrame,rwaError,Xp,aboveThreshold] = sf_rfframe(H,V,X0,Spins,nElectrons,drive,largestOnly)

if nargin<7, largestOnly = false; end

% Largest rotating-wave error (see above). Against lab-frame stepping (1H,
% 14N, Mims and time-domain ENDOR), the deviation relative to the largest
% signal is 0.4 to 2.6 times the error. Relative to the ENDOR effect, it
% can reach several % if nuclear coherences are present when the RF starts.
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

% Largest amplitude of each element over the RF field directions: for the
% elements a and b of X{1} and X{2}, the largest |u1*a + u2*b| over
% u1^2+u2^2 = 1 is the square root of the largest eigenvalue of
% real([a b]'*[a b]) = [p r; r q]
if numel(X)==1
  Xabs = abs(X{1});
else
  p = abs(X{1}).^2;
  q = abs(X{2}).^2;
  r = real(conj(X{1}).*X{2});
  Xabs = sqrt((p+q)/2 + sqrt(((p-q)/2).^2 + r.^2));
end

% Dropped terms c*X(k,l) (f(k)-f(l) ~= -1; their conjugates conj(c)*X(l,k)
% are covered with them), without numerically zero elements: amplitude per
% mT and the RF frequency E(l)-E(k) at which the term is static
dropped = abs(f-f.'+1)>1e-9;
isTerm = dropped & Xabs>1e-12*max(Xabs(:));
resonance = E.' - E;
amplitude = Xabs(isTerm);
resonance = resonance(isTerm);

% Rotating-wave error of each pulse: ratio of the amplitude of each dropped
% term to its frequency distance from the band of the pulse, with the
% spectral width of the pulse, 1/(pi*tp), as the smallest distance
if largestOnly
  rwaError = largestError(amplitude,resonance,drive);
else
  rwaError = zeros(size(drive,1),1);
  for iRow = 1:size(drive,1)
    B2 = drive(iRow,1);
    tp = drive(iRow,4);
    band = drive(iRow,2:3);
    distance = max(band(1)-resonance,resonance-band(2));  % negative within the band
    distance = max(distance,1/(pi*tp));
    rwaError(iRow) = max([0; B2*amplitude./distance]);
  end
end
aboveThreshold = rwaError>rwaThreshold;

end


%===============================================================================
% largestError  Largest rotating-wave error over all RF pulses and points
%
%   err = largestError(amplitude,resonance,drive)
%
%   Input:
%     amplitude  amplitude of each dropped term per mT, column
%     resonance  RF frequency (MHz) at which each term is static, column
%     drive      see sf_rfframe
%
%   Output:
%     err        largest error (0 without terms or rows)
%
%   For the rows of drive with the same field amplitude B2 and pulse length
%   tp, the largest ratio of each term is B2*amplitude over its distance to
%   the nearest band, at least 1/(pi*tp). With the bands sorted by their
%   lowest frequency, the bands starting at or below a resonance x are the
%   first c of them, and the nearest of them is at x - (highest frequency
%   among them), negative if x is within a band; the nearest band above x
%   starts at the (c+1)-th lowest frequency.
function err = largestError(amplitude,resonance,drive)
err = 0;
if isempty(amplitude), return; end
for pulse = unique(drive(:,[1 4]),'rows').'  % [B2; tp]
  B2 = pulse(1);
  tp = pulse(2);
  band = drive(drive(:,1)==B2 & drive(:,4)==tp,2:3);
  [low,~,iLow] = unique(band(:,1));  % sorted
  high = cummax(accumarray(iLow,band(:,2),[],@max));
  c = discretize(resonance,[-Inf; low; Inf]) - 1;  % bands starting at or below
  distance = Inf(size(resonance));
  below = c>0;
  distance(below) = resonance(below) - high(c(below));  % negative within a band
  above = c<numel(low);
  distance(above) = min(distance(above),low(c(above)+1) - resonance(above));
  distance = max(distance,1/(pi*tp));
  err = max(err,B2*max(amplitude./distance));
end
end

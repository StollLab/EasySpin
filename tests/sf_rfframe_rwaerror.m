function ok = test() %#ok<FNDEF>

% Nuclear RF frame (sf_rfframe) for S = 1/2 with 1H and 14N, secular
% Hamiltonian at a tilted orientation:
% - The largest rotating-wave error over all RF pulses and points, from a
%   sorted search over the bands (largestOnly), equals the largest of the
%   errors of the rows, for rows with several field amplitudes, pulse
%   lengths, single frequencies and bands.
% - The frequency distance of a dropped term enters with the spectral width
%   of the pulse, 1/(pi*tp), as its smallest value: terms farther away keep
%   the error amplitude/distance (as for tp = Inf), and a band over a
%   dropped term gives the finite error B2*amplitude*pi*tp, which exceeds
%   the threshold only for strong and long pulses (14N double-quantum
%   transition), and stays far below it for a tiny element (a 14N term
%   with |X| = 3e-6 MHz/mT next to a 1H line).
% - Without electron spins (nElectrons = 0), each mS block of the
%   Hamiltonian is one manifold: its labels, eigenvalues and errors equal
%   those of the block in the whole spin system (the RF operator has no
%   elements between the manifolds, so the error of the whole system is
%   the larger of those of the blocks).

Sys.S = 1/2;
Sys.Nucs = '1H,14N';
Sys.A = [2 3 8; 15 16 21];  % MHz
Sys.AFrame = [0 0.4 0; 0.3 0.9 0];
Sys.Q = [0 0 0; -0.4 -0.3 0.7];  % MHz
Sys = runprivate('validatespinsys',Sys);
B = 350;  % mT
H = runprivate('sf_secularham',ham(Sys,[0.3 0.2 1]*B/norm([0.3 0.2 1])),Sys.Spins,1);
V = runprivate('sf_eigenbasis',H);
[mux,muy,~] = ham_nz(Sys);
X0 = {-full(mux),-full(muy)};

% RF pulses: [B2 (mT), lowest and highest frequency (MHz), tp (µs)]
drive = [0.2 14 14 10; 0.2 14.5 14.5 10; 0.2 4 5 10; 0.5 6 6 10; 0.5 32 35 10; ...
  0.2 1 1 10; 1 45 45 10; 2 1 1 10; 2 1 1 2; 0.2 4 5 5];
[rfFrame,errRows,~,aboveRows] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive);
[~,errLargest,~,aboveLargest] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive,true);
ok(1) = isscalar(errLargest) && all(isfinite(errRows)) && errLargest>0;
ok(2) = areequal(errLargest,max(errRows),1e-12,'rel');
for pulse = unique(drive(:,[1 4]),'rows').'  % the sorted search within each amplitude and length
  rows = drive(:,1)==pulse(1) & drive(:,4)==pulse(2);
  [~,errGroup] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive(rows,:),true);
  ok(2) = ok(2) && areequal(errGroup,max(errRows(rows)),1e-12,'rel');
end
ok(3) = aboveLargest && isequal(aboveRows,errRows>0.01) && any(aboveRows) && ~all(aboveRows);

% Dropped terms c*X(k,l), with f(k)-f(l) ~= -1, are static at the RF
% frequency E(l)-E(k). Their largest amplitude over the RF field
% directions, as in sf_rfframe.
X1 = V'*X0{1}*V;
X2 = V'*X0{2}*V;
p = abs(X1).^2;
q = abs(X2).^2;
r = real(conj(X1).*X2);
Xabs = sqrt((p+q)/2 + sqrt(((p-q)/2).^2 + r.^2));
nuTerm = rfFrame.E.' - rfFrame.E;
df = rfFrame.f - rfFrame.f.';
dropped = abs(df+1)>1e-9 & nuTerm>0;

% The rows above have no dropped term within 1/(pi*tp) of their bands:
% their errors are those without the floor (tp = Inf)
driveInf = drive;
driveInf(:,4) = Inf;
[~,errInf] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveInf);
ok(4) = areequal(errRows,errInf,1e-12,'rel');

% A band over the dropped term with the largest element (a 14N
% double-quantum transition, df = -2): the error B2*|X|*pi*tp exceeds the
% threshold only for a strong and long pulse
[XTerm,iTerm] = max(Xabs(:).*dropped(:));
nuRes = nuTerm(iTerm);
driveRes = [2 nuRes-0.1 nuRes+0.1 20; 0.1 nuRes-0.1 nuRes+0.1 10];
[~,errRes,~,aboveRes] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveRes);
[~,errResLargest] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,[drive; driveRes],true);
ok(5) = abs(df(iTerm)+2)<1e-9 && XTerm>1e-3*max(Xabs(:)) && ...
  areequal(errRes,driveRes(:,1).*XTerm*pi.*driveRes(:,4),1e-10,'rel') && ...
  isequal(aboveRes,[true; false]) && areequal(errResLargest,max([errRows; errRes]),1e-12,'rel');

% A band of +-1 MHz around a 1H line, over a tiny dropped term (df = 0) of
% 14N: finite and far below the threshold (Inf without the floor)
nu1H = 9.33;  % MHz
tiny = dropped & abs(df)<1e-9 & abs(nuTerm-nu1H)<1;
driveTiny = [1 nu1H-1 nu1H+1 10];
[~,errTiny,~,aboveTiny] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveTiny);
driveTiny(4) = Inf;
[~,errTinyInf] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveTiny);
ok(6) = nnz(tiny)==1 && max(Xabs(tiny))<1e-5 && isfinite(errTiny) && ~aboveTiny && ...
  errTiny<0.01 && isinf(errTinyInf);

% no RF pulses
[~,errNone] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,zeros(0,4),true);
ok(7) = errNone==0;

% mS blocks without electron spins
nN = size(H,1)/2;
errBlocks = zeros(size(drive,1),2);
okBlocks = true;
for iBlock = 1:2
  idx = (iBlock-1)*nN + (1:nN);
  Hb = H(idx,idx);
  Vb = runprivate('sf_eigenbasis',Hb);
  X0b = {X0{1}(idx,idx),X0{2}(idx,idx)};
  [frameB,errBlocks(:,iBlock)] = runprivate('sf_rfframe',Hb,Vb,X0b,Sys.Spins(2:end),0,drive);
  okBlocks = okBlocks && isequal(frameB.f,rfFrame.f(idx)) && ...
    areequal(frameB.E,rfFrame.E(idx),1e-9,'abs');
end
ok(8) = okBlocks && numel(unique(rfFrame.f))>2;
ok(9) = areequal(max(errBlocks,[],2),errRows,1e-10,'rel');

end

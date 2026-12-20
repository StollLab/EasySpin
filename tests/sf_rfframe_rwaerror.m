function ok = test() %#ok<FNDEF>

% Nuclear RF frame (sf_rfframe) for S = 1/2 with 1H and 14N, secular
% Hamiltonian at a tilted orientation:
% - The largest rotating-wave error over all RF pulses and points, from a
%   sorted search over the bands (largestOnly), equals the largest of the
%   errors of the rows, for rows with several field amplitudes, single
%   frequencies and bands, and is Inf if a band contains a resonance.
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

% RF pulses: [B2 (mT), lowest and highest frequency (MHz)]
drive = [0.2 14 14; 0.2 14.5 14.5; 0.2 4 5; 0.5 6 6; 0.5 32 35; 0.2 1 1; 1 45 45; 2 1 1];
[~,errRows,~,aboveRows] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive);
[~,errLargest,~,aboveLargest] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive,true);
ok(1) = isscalar(errLargest) && all(isfinite(errRows)) && errLargest>0;
ok(2) = areequal(errLargest,max(errRows),1e-12,'rel');
for B2 = unique(drive(:,1)).'  % the sorted search within each amplitude
  rows = drive(:,1)==B2;
  [~,errGroup] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive(rows,:),true);
  ok(2) = ok(2) && areequal(errGroup,max(errRows(rows)),1e-12,'rel');
end
ok(3) = aboveLargest && isequal(aboveRows,errRows>0.01) && any(aboveRows) && ~all(aboveRows);

% a band over a dropped term: c*X(k,l) with f(k)-f(l) ~= -1 is static at
% the RF frequency E(l)-E(k); the one with the largest element at a
% positive frequency (e.g. a 14N double-quantum transition)
[rfFrame,~] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,zeros(0,3));
Xabs = abs(V'*X0{1}*V) + abs(V'*X0{2}*V);
nuTerm = rfFrame.E.' - rfFrame.E;
dropped = abs(rfFrame.f - rfFrame.f.' + 1)>1e-9 & nuTerm>0;
[XTerm,iTerm] = max(Xabs(:).*dropped(:));
driveRes = [drive; 0.1 nuTerm(iTerm)-0.1 nuTerm(iTerm)+0.1];
[~,errRes] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveRes);
[~,errResLargest] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,driveRes,true);
ok(4) = XTerm>1e-3*max(Xabs(:)) && isinf(errRes(end)) && isinf(errResLargest);

% no RF pulses
[~,errNone] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,zeros(0,3),true);
ok(5) = errNone==0;

% mS blocks without electron spins
[frameAll,errAll] = runprivate('sf_rfframe',H,V,X0,Sys.Spins,1,drive);
nN = size(H,1)/2;
errBlocks = zeros(size(drive,1),2);
okBlocks = true;
for iBlock = 1:2
  idx = (iBlock-1)*nN + (1:nN);
  Hb = H(idx,idx);
  Vb = runprivate('sf_eigenbasis',Hb);
  X0b = {X0{1}(idx,idx),X0{2}(idx,idx)};
  [frameB,errBlocks(:,iBlock)] = runprivate('sf_rfframe',Hb,Vb,X0b,Sys.Spins(2:end),0,drive);
  okBlocks = okBlocks && isequal(frameB.f,frameAll.f(idx)) && ...
    areequal(frameB.E,frameAll.E(idx),1e-9,'abs');
end
ok(6) = okBlocks && numel(unique(frameAll.f))>2;
ok(7) = areequal(max(errBlocks,[],2),errAll,1e-10,'rel');

end

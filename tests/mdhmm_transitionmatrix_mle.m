function ok = test() %#ok<FNDEF>

% Reversible maximum-likelihood transition matrix from count matrices

tol = 1e-10;

% Two states: every two-state chain is reversible, so the estimate is the
% row-normalized count matrix
C = [30 5; 12 40];
T = runprivate('mdhmm_transitionmatrix',C);
ok(1) = areequal(T,C./sum(C,2),tol,'rel');

% Symmetric counts: the estimate is the row-normalized count matrix
C = [10 3 0; 3 20 6; 0 6 4];
T = runprivate('mdhmm_transitionmatrix',C);
ok(2) = areequal(T,C./sum(C,2),tol,'rel');

% Non-symmetric, non-integer counts with a pair of states without transitions,
% plus a state without any counts
rng(1)
C = 10*rand(5);
C(1,4) = 0;
C(4,1) = 0;
C(:,5) = 0;
C(5,:) = 0;
[T,eqDistr] = runprivate('mdhmm_transitionmatrix',C);
F = eqDistr.*T;  % equilibrium flux matrix
ok(3) = areequal(F,F.',tol,'abs');  % detailed balance
ok(4) = areequal(sum(T(1:4,:),2),ones(4,1),tol,'abs');
ok(5) = areequal(eqDistr.'*T,eqDistr.',tol,'abs');  % stationarity
ok(6) = T(1,4)==0 && T(4,1)==0 && all(T(5,:)==0) && eqDistr(5)==0;

% Maximum likelihood: stationarity condition of the log-likelihood,
% (C_ij+C_ji)/F_ij = c_i/pi_i + c_j/pi_j for F_ij>0
c = sum(C,2);
q = c(1:4)./eqDistr(1:4);
Csym = C(1:4,1:4) + C(1:4,1:4).';
lhs = Csym./F(1:4,1:4);
rhs = q + q.';
idx = Csym>0;
ok(7) = areequal(lhs(idx),rhs(idx),tol,'rel');

end

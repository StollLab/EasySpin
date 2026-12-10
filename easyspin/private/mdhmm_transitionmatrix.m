% mdhmm_transitionmatrix  Reversible maximum-likelihood transition matrix
%
%   [TransProb,eqDistr] = mdhmm_transitionmatrix(C)
%
%   Estimates the transition probability matrix of a reversible Markov chain
%   from a matrix of transition counts.
%
%   Input:
%     C          count matrix (nStates,nStates); C(i,j) is the number of
%                transitions from state i to state j (can be non-integer)
%
%   Output:
%     TransProb  transition probability matrix (nStates,nStates)
%     eqDistr    equilibrium distribution (nStates,1)

% The estimate maximizes the log-likelihood sum_ij C_ij*log(T_ij) subject to
% detailed balance. With T_ij = X_ij/x_i, where X is symmetric and
% x_i = sum_j X_ij, the stationarity condition for X_ij>0 is
%
%   X_ij = (C_ij+C_ji)/(c_i/x_i + c_j/x_j),   with c_i = sum_j C_ij
%
% This is solved by fixed-point iteration, starting from X = C+C'. The
% equilibrium distribution is proportional to x. Algorithm 1 in Prinz et al.
% solves the same condition by updating one element of X at a time; updating
% all elements at once, as done here, takes more iterations but is faster in
% MATLAB.
%   Prinz et al, J. Chem. Phys. 134, 174105 (2011), Algorithm 1
%   https://doi.org/10.1063/1.3565032

function [TransProb,eqDistr] = mdhmm_transitionmatrix(C)

relTol = 1e-12;  % convergence threshold for the relative change of x
maxIter = 1e5;

C = full(C);
Csym = C + C.';
c = sum(C,2);

x = sum(Csym,2);
converged = false;
for iter = 1:maxIter
  q = c./x;
  q(x==0) = 0;  % states without any counts
  X = Csym./(q + q.');
  X(Csym==0) = 0;
  xNew = sum(X,2);
  converged = all(abs(xNew-x) <= relTol*xNew);
  x = xNew;
  if converged, break; end
end
if ~converged
  warning('Transition matrix estimation did not converge within %d iterations.',maxIter);
end

TransProb = X./x;
TransProb(x==0,:) = 0;
eqDistr = x/sum(x);

end

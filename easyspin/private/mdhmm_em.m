% mdhmm_em  Fit a hidden Markov model with Gaussian states to dihedral angle
%           trajectories, using the Baum-Welch (expectation maximization)
%           algorithm
%
%   [logLik,eqDistr,TransProb,mu,Sigma] = ...
%     mdhmm_em(data,initDistr,TransProb,mu,Sigma,verbosity)
%
%   Input:
%     data        dihedral angle trajectories (nDims,nSteps,nTraj), in radians,
%                 in the interval [-pi,pi]
%     initDistr   initial guess for the state distribution at the first time
%                 step (nStates,1)
%     TransProb   initial guess for the transition probability matrix
%                 (nStates,nStates); TransProb(i,j) is the probability of
%                 going from state i to state j in one time step
%     mu          initial guess for the state centers (nDims,nStates)
%     Sigma       initial guess for the state covariance matrices
%                 (nDims,nDims,nStates)
%     verbosity   if 1, print the log-likelihood after each iteration
%
%   Output:
%     logLik      log-likelihood of the data, one element per iteration,
%                 calculated with the parameters before the iteration's
%                 update (logLik(end) is not for the returned parameters)
%     eqDistr     equilibrium state distribution (nStates,1)
%     TransProb   transition probability matrix (nStates,nStates)
%     mu          state centers (nDims,nStates)
%     Sigma       state covariance matrices (nDims,nDims,nStates)
%
%   The state distributions are Gaussians in the angle differences, wrapped
%   to [-pi,pi]. The transition probability matrix is constrained to
%   detailed balance, see mdhmm_transitionmatrix.
%
%   Rabiner, Proc. IEEE 77, 257 (1989), https://doi.org/10.1109/5.18626

function [logLik,eqDistr,TransProb,mu,Sigma] = ...
  mdhmm_em(data,initDistr,TransProb,mu,Sigma,verbosity)

maxIter = 200;
relTol = 1e-4;  % convergence threshold for the relative change of logLik
minVar = 0.01;  % added to the variances so that no state collapses, rad^2
minTransProb = 1e-12;  % lower limit of the transition probabilities

[nDims,nSteps,nTraj] = size(data);
nStates = numel(initDistr);

wrap = @(x) x - 2*pi*round(x/(2*pi));  % angle differences to [-pi,pi]

% Make the initial covariances positive definite, also for states with very
% few data points
Sigma = Sigma + minVar*eye(nDims);

B = zeros(nStates,nSteps);
R = zeros(nDims,nDims,nStates);
logNorm = zeros(nStates,1);
logLik = zeros(1,maxIter);
for iter = 1:maxIter

  % E step, one trajectory at a time, so that the arrays over all steps are
  % needed for only one trajectory. Collected over all trajectories are the
  % expected number of transitions Xi, of initial states p1, and of
  % observations W in each state, and the first and second moments M1 and M2
  % of the angle differences to the state centers, weighted with the state
  % probabilities.
  %-----------------------------------------------------------------------------
  for k = 1:nStates
    R(:,:,k) = chol(Sigma(:,:,k));  % Sigma = R'*R
    logNorm(k) = -sum(log(diag(R(:,:,k)))) - nDims/2*log(2*pi);
  end
  % With the lower limit of the transition probabilities, no observation is
  % impossible, and the forward-backward scaling factors stay finite.
  TransProb = (1-nStates*minTransProb)*TransProb + minTransProb;
  Xi = zeros(nStates);
  p1 = zeros(nStates,1);
  W = zeros(nStates,1);
  M1 = zeros(nDims,nStates);
  M2 = zeros(nDims,nDims,nStates);
  for iTraj = 1:nTraj
    X = data(:,:,iTraj);
    % Gaussian log-densities of all observations for all states
    for k = 1:nStates
      z = R(:,:,k).'\wrap(X-mu(:,k));
      B(k,:) = -sum(z.^2,1)/2 + logNorm(k);
    end
    % Densities, scaled per observation to avoid underflow. The scaling cancels
    % in gamma and Xi and is added back to the log-likelihood.
    logBmax = max(B,[],1);
    B = exp(B-logBmax);
    [gamma,XiTraj,logLikTraj] = forwardbackward(initDistr,TransProb,B);
    logLik(iter) = logLik(iter) + logLikTraj + sum(logBmax);
    Xi = Xi + XiTraj;
    p1 = p1 + gamma(:,1);
    W = W + sum(gamma,2);
    for k = 1:nStates
      dX = wrap(X-mu(:,k));
      M1(:,k) = M1(:,k) + dX*gamma(k,:).';
      M2(:,:,k) = M2(:,:,k) + (dX.*gamma(k,:))*dX.';
    end
  end

  % M step (Rabiner Eqs. (40a), (53), (54), and (109) for several
  % trajectories). TransProb is the reversible estimate from the expected
  % transition counts, instead of Eq. (40b). The mean and the covariance are
  % calculated from the moments about the old center.
  %-----------------------------------------------------------------------------
  [TransProb,eqDistr] = mdhmm_transitionmatrix(Xi);
  initDistr = p1/sum(p1);
  W(W==0) = 1;  % states without population keep their center
  for k = 1:nStates
    m = M1(:,k)/W(k);
    mu(:,k) = wrap(mu(:,k)+m);
    Sigma(:,:,k) = M2(:,:,k)/W(k) - m*m.' + minVar*eye(nDims);
  end

  if verbosity, fprintf('    iteration %d, loglik = %f\n',iter,logLik(iter)); end

  % Check convergence, allowing for a slight decrease of the log-likelihood
  if iter>1
    dL = logLik(iter) - logLik(iter-1);
    meanL = (abs(logLik(iter))+abs(logLik(iter-1)))/2;
    if dL>-1e-3 && abs(dL)<relTol*meanL, break; end
  end

end
logLik = logLik(1:iter);

end


%===============================================================================
function [gamma,Xi,logLik] = forwardbackward(initDistr,TransProb,B)
% Scaled forward-backward algorithm for one trajectory, Rabiner Eqs. (19)-(20),
% (24)-(25), (27) and (37), with scaling as in Eqs. (91)-(92) and (103)
%
% Input:
%   B(k,t)      density of the observation at step t in state k
% Output:
%   gamma(k,t)  probability of state k at step t, given all observations
%   Xi(i,j)     expected number of transitions from state i to state j
%   logLik      log-likelihood

[nStates,nSteps] = size(B);
TransProbT = TransProb.';

% Forward pass: alpha(:,t) is the probability of the states at step t given
% the observations up to t, and c(t) is the probability of observation t
% given the observations before t (the inverse of Rabiner's scaling factor)
alpha = zeros(nStates,nSteps);
c = zeros(1,nSteps);
a = initDistr(:).*B(:,1);
for t = 1:nSteps
  if t>1, a = (TransProbT*a).*B(:,t); end
  c(t) = sum(a);
  a = a/c(t);
  alpha(:,t) = a;
end
logLik = sum(log(c));

% Backward pass: beta is scaled by c, and alpha is overwritten with
% gamma = alpha.*beta. Xi is the sum of xi over all steps, with TransProb
% factored out.
Xi = zeros(nStates);
beta = ones(nStates,1);
for t = nSteps-1:-1:1
  b = B(:,t+1).*beta/c(t+1);
  Xi = Xi + alpha(:,t)*b.';
  beta = TransProb*b;
  alpha(:,t) = alpha(:,t).*beta;
end
Xi = TransProb.*Xi;
gamma = alpha;

end

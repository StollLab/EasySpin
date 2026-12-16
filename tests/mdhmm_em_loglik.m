function ok = test() %#ok<FNDEF>

% Log-likelihood of the first two EM iterations, compared to sums over all
% state paths

rng(2)
nDims = 2;
nStates = 3;
nSteps = 5;
nTraj = 2;
data = (2*rand(nDims,nSteps,nTraj)-1)*pi;
initDistr = [0.2; 0.3; 0.5];
TransProb = [0.8 0.1 0.1; 0.2 0.6 0.2; 0.1 0.3 0.6];
mu = [0.5 -1; 2 3; -2 -2].';
Sigma = cat(3,[0.5 0.1; 0.1 0.3],[1 -0.2; -0.2 0.8],[2 0; 0 1]);

logLik = runprivate('mdhmm_em',data,initDistr,TransProb,mu,Sigma,0);

% First iteration: initial parameters, with the covariances regularized
Sigma = Sigma + 0.01*eye(nDims);
[logLik1,gamma,Xi] = bruteforce(data,initDistr,TransProb,mu,Sigma);

% Second iteration: parameters after the first M step
TransProb = runprivate('mdhmm_transitionmatrix',Xi);
initDistr = sum(gamma(:,1,:),3);
initDistr = initDistr/sum(initDistr);
X = reshape(data,nDims,[]);
gamma = reshape(gamma,nStates,[]);
for k = 1:nStates
  w = gamma(k,:)/sum(gamma(k,:));
  dX = wrap(X-mu(:,k));
  m = dX*w.';
  mu(:,k) = wrap(mu(:,k)+m);
  Sigma(:,:,k) = (dX.*w)*dX.' - m*m.' + 0.01*eye(nDims);
end
logLik2 = bruteforce(data,initDistr,TransProb,mu,Sigma);

ok = areequal(logLik(1:2),[logLik1 logLik2],1e-12,'rel');

end

function [logLik,gamma,Xi] = bruteforce(data,initDistr,TransProb,mu,Sigma)
% Sum over all state paths
[~,nSteps,nTraj] = size(data);
nStates = numel(initDistr);
paths = cell(1,nSteps);
[paths{:}] = ndgrid(1:nStates);
paths = reshape(cat(nSteps+1,paths{:}),[],nSteps);
logLik = 0;
gamma = zeros(nStates,nSteps,nTraj);
Xi = zeros(nStates);
for iTraj = 1:nTraj
  dens = zeros(nStates,nSteps);
  for k = 1:nStates
    dX = wrap(data(:,:,iTraj)-mu(:,k));
    dens(k,:) = exp(-sum(dX.*(Sigma(:,:,k)\dX),1)/2)/sqrt(det(2*pi*Sigma(:,:,k)));
  end
  P = zeros(size(paths,1),1);
  for p = 1:size(paths,1)
    q = paths(p,:);
    P(p) = initDistr(q(1))*dens(q(1),1);
    for t = 2:nSteps
      P(p) = P(p)*TransProb(q(t-1),q(t))*dens(q(t),t);
    end
  end
  logLik = logLik + log(sum(P));
  P = P/sum(P);
  for p = 1:size(paths,1)
    q = paths(p,:);
    for t = 1:nSteps
      gamma(q(t),t,iTraj) = gamma(q(t),t,iTraj) + P(p);
      if t<nSteps, Xi(q(t),q(t+1)) = Xi(q(t),q(t+1)) + P(p); end
    end
  end
end
end

function d = wrap(d)
d = mod(d+pi,2*pi) - pi;
end

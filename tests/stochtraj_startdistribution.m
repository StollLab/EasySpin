function ok = test() %#ok<FNDEF>

% For potentials given as L, M, K, lambda, the starting orientations must follow
% the equilibrium distribution exp(-U)*sin(beta)

rng(1)

Sys.tcorr = 10e-9;  % s
Par.dt = 1e-12;  % s
Par.nSteps = 2;
Par.nTraj = 5000;
tol = 0.04;

% Grid for numerical integration
alpha = linspace(0,2*pi,37);
gamma = linspace(0,2*pi,37);
beta = linspace(0,pi,61);
[a,b,g] = ndgrid(alpha(1:36),beta,gamma(1:36));

% Axial potential, and potential with complex coefficient
Potential = {[2 0 0 2], [2 0 2 0.5-0.8i]};
for k = 1:2
  Sys.Potential = Potential{k};
  [~,~,q] = stochtraj_diffusion(Sys,Par);
  [a0,b0,g0] = quat2euler(reshape(q(:,1,:),4,[]),'active');
  
  LMK = Sys.Potential(1:3);
  lambda = Sys.Potential(4);
  D = wignerd(LMK,a,b,g);
  if any(LMK(2:3))
    U = -2*real(lambda*D);
  else
    U = -lambda*real(D);
  end
  p = exp(-U).*sin(b);
  p = p/sum(p(:));
  
  % Averages of D^2_{0,0} and D^L_{M,K}
  D200 = wignerd([2 0 0],a,b,g);
  ok(k,1) = abs(mean(wignerd([2 0 0],a0,b0,g0)) - sum(p.*D200,'all'))<tol;
  ok(k,2) = abs(mean(wignerd(LMK,a0,b0,g0)) - sum(p.*D,'all'))<tol;
end

end

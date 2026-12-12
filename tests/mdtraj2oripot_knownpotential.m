function ok = test(opt) %#ok<FNDEF>

% Orientational potential for frames from known orientational distributions

rng(1)
nFrames = 5e5;
nBins = 32;
phi = 2*pi*rand(1,nFrames);
psi = 2*pi*rand(1,nFrames);

% Potential -kappa*cos(theta), with cos(theta) sampled from the corresponding
% distribution. For kappa=0, the frames are uniformly distributed.
kappa = [0 1.5];
for k = 1:2
  if kappa(k)==0
    z = 2*rand(1,nFrames)-1;
  else
    z = log(exp(-kappa(k)) + 2*sinh(kappa(k))*rand(1,nFrames))/kappa(k);
  end
  q = euler2quat([phi; acos(z); psi],'active');
  
  pot = runprivate('mdtraj2oripot',quat2rotmat(q),nBins);
  
  thetaEdges = linspace(0,pi,nBins/2+1);
  theta = (thetaEdges(1:end-1)+thetaEdges(2:end))/2;
  potRef = repmat(-kappa(k)*cos(theta),nBins,1,nBins);
  deviation = (pot-mean(pot(:))) - (potRef-mean(potRef(:)));
  
  % average over phi and psi to reduce noise
  ok(k) = max(abs(mean(deviation,[1 3])))<0.05;
  
  if opt.Display
    subplot(1,2,k)
    plot(theta,mean(pot-mean(pot(:)),[1 3]),'o',theta,potRef(1,:,1)-mean(potRef(:)))
    xlabel('theta (rad)')
    ylabel('potential (kT)')
    legend('from frames','exact')
  end
end

end

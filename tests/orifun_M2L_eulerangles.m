function ok = test() %#ok<FNDEF>

% The ordering function must be called with the Euler angles from eulang for the
% transformation from sample to molecular frame

% Function that depends on all angles, and on the range of alpha and gamma, [0,2*pi)
f = @(alpha,beta,gamma) 1.5 + cos(gamma).*sin(beta) + 0.3*cos(alpha-2*beta) + (alpha>1).*(gamma<2);

% Directions of the lab z axis in the molecular frame, including the poles
zL = [ang2vec([0.2 1 2.5 4 5.5],[0.4 1.2 1.7 2.2 2.9]) [0;0;1] [0;0;-1] [1;0;0]];
[phi,theta] = vec2ang(zL);

% Aligned, tilted, and inverted sample
sampleFrames = [0 0 0; 0.3 1.1 2; 0.3 pi 0];

nChi = 11;
for s = size(sampleFrames,1):-1:1
  R_L2S = erot(sampleFrames(s,:));
  w = runprivate('orifun_M2L',f,R_L2S,zL);

  wRef = zeros(size(w));
  for k = 1:numel(phi)
    for chi = (0:nChi-1)/nChi*2*pi
      R_M2L = erot(phi(k),theta(k),chi);
      [alpha,beta,gamma] = eulang(R_M2L.'*R_L2S.');
      wRef(k) = wRef(k) + f(alpha,beta,gamma)*2*pi/nChi;
    end
  end
  ok(s) = areequal(w,wRef,1e-10,'rel');
end

% Functions that return a scalar
w = runprivate('orifun_M2L',@(varargin)1,eye(3),zL);
ok(end+1) = areequal(w,2*pi*ones(1,numel(phi)),1e-10,'rel');

end

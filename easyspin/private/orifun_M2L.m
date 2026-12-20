% orifun_M2L  Evaluates ordering function
%
%  w = orifun_M2L(f,R_L2S,zL)
%
% Inputs:
%   f      orientational distribution function, takes the Euler angles
%          (alpha,beta,gamma) from sample frame to molecular frame as
%          row vectors, and returns non-negative values
%   R_L2S  transformation matrix from lab to sample frame
%   zL     directions of the lab z axis in the molecular frame,
%          one unit vector per column (3xN or 3xNxM array)
%
% Output:
%   w      orientational distribution, integrated over chi (rotation around
%          the lab z axis); row vector, one element per direction

function w = orifun_M2L(f,R_L2S,zL)

% Lab frame axes in the molecular frame, for chi = 0: column vectors, one page per direction
[phi,theta] = vec2ang(zL);
nDirections = numel(phi);
toPages = @(v)reshape(v,3,1,[]);
xL = toPages(ang2vec(phi,theta+pi/2));
yL = toPages(ang2vec(phi+pi/2,pi/2));
zL = toPages(zL);

% Integrate over chi. Since the integrand is periodic, a coarse grid is sufficient, except
% for very narrow distributions.
nChi = 11;
w = zeros(1,nDirections);
for chi = (0:nChi-1)/nChi*2*pi

  % Transformation from sample frame to molecular frame
  R_L2M = [cos(chi)*xL+sin(chi)*yL, -sin(chi)*xL+cos(chi)*yL, zL];
  R_S2M = pagemtimes(R_L2M,R_L2S.');
  R = @(row,col)reshape(R_S2M(row,col,:),1,[]);

  % Euler angles of R_S2M, with the same conventions as eulang: alpha and gamma are in the
  % range [0,2*pi), and gamma = 0 if beta is 0 or pi.
  sinbeta = hypot(R(3,1),R(3,2));
  alpha = atan2(R(3,2),R(3,1));
  beta = atan2(sinbeta,R(3,3));
  gamma = atan2(R(2,3),-R(1,3));
  aligned = sinbeta<=1e-14;
  alpha0 = atan2(-R(2,1),R(2,2));  % alpha for gamma = 0
  alpha(aligned) = alpha0(aligned);
  gamma(aligned) = 0;
  alpha(alpha<-1e-8) = alpha(alpha<-1e-8) + 2*pi;
  gamma(gamma<-1e-8) = gamma(gamma<-1e-8) + 2*pi;

  P = zeros(1,nDirections);
  P(:) = f(alpha,beta,gamma);  % also works for functions that return a scalar or a column
  if any(P<0)
    error('User-supplied orientation distribution gives negative values.');
  end
  w = w + P*2*pi/nChi;

end

end

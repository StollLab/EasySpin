function ok = test() %#ok<FNDEF>

% Compare the fast method, which treats the nuclear spin dynamics as a rotation,
% to explicit propagation with the spin matrices of the electron-nuclear system

rng(1)

Sys.g = [2.009 2.006 2.002];
omega = 2*pi*9.5e9;  % rad s^-1
nSteps = 40;
nTraj = 3;
dt = 1e-9;  % s

% Uncorrelated random orientations at each time step
Par.Model = 'diffusion';
Par.nSteps = nSteps;
Par.nTraj = nTraj;
Par.dtSpin = dt;
Par.BlockLength = 1;
Par.RTraj = randomrotations(nSteps,nTraj);
Par.RLab = randomrotations(nSteps,nTraj);

% In the first trajectory, put the field exactly along the x axis of the A frame
% for a few steps, so that there is no hyperfine field for A = [0 0 Az]
Par.RTraj(:,:,10:12,1) = repmat(eye(3),1,1,3);
Par.RLab(:,:,10:12,1) = repmat([0 1 0; 0 0 1; 1 0 0],1,1,3);

Opt.Method = 'fast';
Opt.Verbosity = 0;

I = [1/2 1 3/2 7/2 1/2 1 1 1];
A = [20 30 140; 20 30 140; 20 30 140; -50 -50 300; 0 0 140; 0 0 140; 20 30 140; 20 30 140];  % MHz
AFrame = [zeros(6,3); 0.3 1.1 0.5; 0.3 1.1 0.5];
gFrame = [zeros(7,3); 0.7 0.4 1.2];

for k = numel(I):-1:1
  Sys.I = I(k);
  Sys.A = A(k,:);
  Sys.AFrame = AFrame(k,:);
  Sys.gFrame = gFrame(k,:);
  signal = runprivate('cardamom_propagatedm',Sys,Par,Opt,[],omega,[]);
  signalRef = explicitpropagation(Sys,Par,omega);
  ok(k) = areequal(signal,signalRef,1e-10,'rel');
end

end

function signal = explicitpropagation(Sys,Par,omega)
Spins = [1/2 Sys.I];
Sx = sop(Spins,'xe');
Sy = sop(Spins,'ye');
Sz = sop(Spins,'ze');
Ix = sop(Spins,'ex');
Iy = sop(Spins,'ey');
Iz = sop(Spins,'ez');
Sminus = Sx - 1i*Sy;
signal = zeros(Par.nSteps,1);
R_A2M = erot(Sys.AFrame).';  % A frame -> molecular frame
R_g2M = erot(Sys.gFrame).';  % g frame -> molecular frame
for iTraj = 1:Par.nTraj
  rho = Sx;
  for iStep = 1:Par.nSteps
    signal(iStep) = signal(iStep) + trace(Sminus*rho)/Par.nTraj;
    R = Par.RLab(:,:,iStep,iTraj)*Par.RTraj(:,:,iStep,iTraj);
    g = (R*R_g2M)*diag(Sys.g)*(R*R_g2M).';
    A = (R*R_A2M)*diag(Sys.A)*(R*R_A2M).'*2*pi*1e6;  % MHz -> rad s^-1
    H = omega*(g(3,3)-mean(Sys.g))/gfree*Sz + ...
      Sz*(A(3,1)*Ix + A(3,2)*Iy + A(3,3)*Iz);
    U = expm(-1i*Par.dtSpin*H);
    rho = U*rho*U';
  end
end
end

function R = randomrotations(nSteps,nTraj)
R = zeros(3,3,nSteps,nTraj);
for k = 1:nSteps*nTraj
  R(:,:,k) = erot(2*pi*rand,acos(2*rand-1),2*pi*rand);
end
end

% cardamom_propagatedm Propagate the density matrix of a spin system.
%
%   TDSignal = cardamom_propagatedm(Sys,Par,Opt,MD,omega,CenterField);
%
% Inputs:
%   Sys: stucture with system's dynamical parameters
%     g              3-array, principal values of the g-tensor
%     gFrame         3-array, Euler angles for molecular frame -> g frame
%     A              3-array, principal values of the A-tensor
%     AFrame         3-array, Euler angles for molecular frame -> A frame
%     I              nuclear spin quantum number
%   Par: structure with simulation parameters
%     dtSpin         spin dynamics propagation time step (in seconds)
%     nSteps         number of steps
%     BlockLength    block length for block averaging, no averaging if set to 1
%     Model          'MD-HMM','MD-direct','MD-HBD','diffusion','jump'
%     RTraj          local rotation matrix trajectories (fast method)
%     qTraj          local quaternion trajectories (ISTOs method)
%                    (for MD-HMM, RTraj and qTraj are the MD frames)
%     RLab, qLab     global trajectories, incl. starting orientations
%     stateTraj      state trajectories (MD-HMM only)
%   Opt: optional settings
%     Method         'fast': nuclear spin rotation about the hyperfine field
%                    'ISTOs': propagators from Hamiltonians built with
%                    irreducible spherical tensor operators
%   MD: (MD-HMM only)
%     viterbiTraj    state of each MD frame
%     nStates        number of states
%   omega            double
%                    microwave frequency for CW field sweep, in Hz
%   CenterField      double
%                    magnetic field, in mT
%
%  Output:
%    TDSignal       numeric, size = (nSteps,1)
%                   time-domain signal tr(S_{+}\rho(t)), averaged over
%                   trajectories

% Implementations based on 
% [1] Sezer, et al., J. Chem. Phys. 128, 165106 (2008)
%      https://doi.org/10.1063/1.2908075 
% [2] Oganesyan, Phys. Chem. Chem. Phys. 13, 4724 (2011)
%      https://doi.org/10.1039/c0cp01068e

function TDSignal = cardamom_propagatedm(Sys, Par, Opt, MD, omega, CenterField)

persistent cacheTensors cacheD2Traj cacheTensorTraj gTensorState ATensorState D2State

if ~isfield(Opt,'Verbosity')
  Opt.Verbosity = 0;
end
logmsg(Opt.Verbosity);

% Preprocessing
%-------------------------------------------------------------------------------

PropagationMethod = Opt.Method;
switch PropagationMethod
  case 'fast'
    if ~isfield(Par,'RTraj')
      error('Par.RTraj must be provided.');
    end
  case 'ISTOs'
    if ~isfield(Par,'qTraj')
      error('Par.qTraj must be provided.');
    end
  otherwise
    error('Unknown propagation method ''%s''.',PropagationMethod);
end

isHMMfromMD = strcmp(Par.Model,'MD-HMM');
isMDdirect = strcmp(Par.Model,'MD-direct');

dtSpin = Par.dtSpin;  % spin dynamics propagation time step
nSteps = Par.nSteps; % number of spin dynamics propagation steps
nTraj = Par.nTraj;

doBlockAveraging = Par.BlockLength>1;  % tensor time block averaging
doSlidingWindowProcessing = isMDdirect && Par.lag>0; % sliding window processing
alternatingTrajDirection = false;

% Simulation
%-------------------------------------------------------------------------------

switch PropagationMethod
  case 'fast'  % see Ref [1]
    
    if ~isfield(Sys,'g')
      error('A g-tensor is required for the fast method.');
    end
    g = Sys.g;
    if ~isequal(size(g),[1,3])
      error('g-tensor must be a 3-vector.')
    end
    R_M2g = erot(Sys.gFrame);  % molecular frame -> g frame
    g = R_M2g.'*diag(g)*R_M2g;  % g frame -> molecular frame
    
    includeHF = ~isempty(Sys.I);  % no nucleus, or only a spin-zero nucleus: I = []
    if includeHF
      A = Sys.A;
      if ~isequal(size(A),[1,3])
        error('A-tensor must be a 3-vector.')
      end
      R_M2A = erot(Sys.AFrame);  % molecular frame -> A frame
      A = R_M2A.'*diag(A)*R_M2A;  % A frame -> molecular frame
    end
        
    % Calculate tensor trajectories
    %---------------------------------------------------------------------------
    % For MD-direct, the local tensor trajectories are the same for all
    % orientations, so they are calculated for the first one and then reused
    ATensor = [];
    if isMDdirect && ~isempty(cacheTensorTraj)
      logmsg(2,'  using cached tensor trajectories');
      gTensor = cacheTensorTraj.g;
      ATensor = cacheTensorTraj.A;
    else
      RTrajInv = permute(Par.RTraj,[2,1,3,4]);
      if ~isHMMfromMD
        logmsg(2,'  calculating tensor trajectories from orientational trajectories');
        % Calculate time-dependent tensors from orientational trajectories
        gTensor = cardamom_tensortraj(g,Par.RTraj,RTrajInv);
        if includeHF
          ATensor = cardamom_tensortraj(A,Par.RTraj,RTrajInv)*1e6*2*pi; % MHz (s^-1) -> Hz (rad s^-1)
        end
      
      else
        % Calculate time-dependent tensors from state trajectories
      
        % Calculate the average interaction tensors for each state using
        % MD-derived frame trajectories and Viterbi state trajectories
        if isempty(gTensorState)
          logmsg(2,'  calculating tensor trajectories from orientational trajectories');
          % Perform MD-derived rotations on g- and A-tensors
          gTensorMD = cardamom_tensortraj(g,Par.RTraj,RTrajInv);
          if includeHF
            ATensorMD = cardamom_tensortraj(A,Par.RTraj,RTrajInv)*1e6*2*pi; % MHz (s^-1) -> Hz (rad s^-1)
          end
        
          logmsg(1,'  calculating state averages of tensors');
          gTensorState = stateaverage(gTensorMD,MD.viterbiTraj,MD.nStates);
          if includeHF
            ATensorState = stateaverage(ATensorMD,MD.viterbiTraj,MD.nStates);
          end
        end
      
        % Calculate new time-dependent tensors from state trajectories
        % generated using optimized HMM parameters
        logmsg(2,'  calculating tensor trajectories from state trajectories');
        gTensor = reshape(gTensorState(:,:,Par.stateTraj),3,3,[],nTraj);
        if includeHF
          ATensor = reshape(ATensorState(:,:,Par.stateTraj),3,3,[],nTraj);
        end
      
      end
    
      % Coarse-grain tensor trajectories by block averaging
      %-------------------------------------------------------------------------
      if doBlockAveraging
        logmsg(2,'  coarse-graining with tensor averaging, block length %d frames',Par.BlockLength);
        nBlocks = floor(size(gTensor,3)/Par.BlockLength);
        idx = 1:nBlocks*Par.BlockLength;
        gTensorBlock = mean(reshape(gTensor(:,:,idx,:),3,3,Par.BlockLength,nBlocks,[]),3);
        gTensorBlock = reshape(gTensorBlock,3,3,nBlocks,[]);
        if includeHF
          ATensorBlock = mean(reshape(ATensor(:,:,idx,:),3,3,Par.BlockLength,nBlocks,[]),3);
          ATensorBlock = reshape(ATensorBlock,3,3,nBlocks,[]);
        end
      else
        logmsg(2,'  no coarse-graining tensor averaging');
        gTensorBlock = gTensor;
        if includeHF
          ATensorBlock = ATensor;
        end
      end
    
      % Sliding window processing: generate multiple trajectories from single one
      %-------------------------------------------------------------------------
      if doSlidingWindowProcessing
        logmsg(2,'  sliding window processing, increment %d',Par.lag);
        gTensor = zeros(3,3,nSteps,nTraj);
        if includeHF
          ATensor = zeros(3,3,nSteps,nTraj);
        end
        idx = 1:nSteps;
        for iTraj = 1:nTraj
          gTensor(:,:,:,iTraj) = gTensorBlock(:,:,idx,1);
          if includeHF
            ATensor(:,:,:,iTraj) = ATensorBlock(:,:,idx,1);
          end
          idx = idx + Par.lag;
          if alternatingTrajDirection
            idx = flip(idx);
          end
        end
      else
        logmsg(2,'  no sliding window processing');
        gTensor = gTensorBlock;
        if includeHF
          ATensor = ATensorBlock;
        end
      end

      if isMDdirect
        cacheTensorTraj.g = gTensor;
        cacheTensorTraj.A = ATensor;
      end
    end
    
    % Combine local and global dynamics
    %---------------------------------------------------------------------------
    % The secular Hamiltonian H = dOmega*Sz + Sz*(a*I) contains only the
    % components g_zz, A_xz, A_yz, A_zz of the tensors in the lab frame. To get
    % them, only the lab z axis (field direction) is needed in the local frame.
    logmsg(2,'  combine local with global dynamics');
    zLab = permute(Par.RLab(3,:,:,:),[2,1,3,4]);  % (3,1,nSteps,nTraj)
    g_zz = sum(zLab.*pagemtimes(gTensor,zLab),1);

    % Electron spin: precession phase due to g_zz, accumulated over time
    %---------------------------------------------------------------------------
    logmsg(2,'  propagate density matrix');
    gIso = trace(g)/3;
    dOmega = reshape((g_zz-gIso)/gfree*omega,nSteps,nTraj);
    phase = dtSpin*[zeros(1,nTraj); cumsum(dOmega(1:nSteps-1,:),1)];

    % Nuclear spin: rotation about the hyperfine field
    %---------------------------------------------------------------------------
    if includeHF
      a = pagemtimes(Par.RLab,pagemtimes(ATensor,zLab));  % Eq. 24 in [1]
      a = permute(a,[1,4,3,2]);  % -> (3,nTraj,nSteps), contiguous for each step
      traceNuc = nuclearrotation(a,dtSpin,Sys.I);
    else
      traceNuc = 1;
    end

    % Signal, starting from S_x after pi/2 pulse, averaged over trajectories
    %---------------------------------------------------------------------------
    TDSignal = mean(0.5*traceNuc.*exp(-1i*phase),2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  case 'ISTOs'  % see Ref [2]
    
    % Calculate and cache rotational basis operators
    %---------------------------------------------------------------------------
    if isempty(cacheTensors)
      % ISTOs in the lab frame and IST components in the principal frame 
      % are time-independent, so we only need to calculate them once
      
      for iSpin = 1:numel(Sys.Spins)
        SpinOps{iSpin,1} = sop(Sys.Spins,[iSpin,1]);
        SpinOps{iSpin,2} = sop(Sys.Spins,[iSpin,2]);
        SpinOps{iSpin,3} = sop(Sys.Spins,[iSpin,3]);
      end
      
      if ~isfield(Sys,'DiffFrame'), Sys.DiffFrame = [0 0 0]; end  % TODO include frames in cardamom
      
      [T,F,~,~,~] = magint(Sys,SpinOps,CenterField,false,false,false);
      F0 = F.F0*2*pi;  % Hz -> rad s^-1
      F2 = F.F2*2*pi;
      T0 = T.T0;
      T2 = T.T2;
      
      % zeroth rank
      cacheTensors.Q0 = 0;
      for k = 1:numel(F0)
        cacheTensors.Q0 = cacheTensors.Q0 + conj(F0(k))*T0{k};
      end
      
      % isotropic Zeeman interaction, for interaction frame transformation
      cacheTensors.H0 = conj(F0(1))*T0{1};
      
      % second rank (25 "RBOs"), stored as columns ordered like the elements
      % D2(m,mp), so that all Hamiltonians are obtained with one matrix product
      cacheTensors.Q2 = zeros(numel(T2{1}),25);
      for mp = 1:5
        for m = 1:5
          Q2 = zeros(size(T2{1}));
          for iInt = 1:size(F2,1)
            Q2 = Q2 + conj(F2(iInt,mp))*T2{iInt,m};
          end
          cacheTensors.Q2(:,m+5*(mp-1)) = Q2(:);
        end
      end
      
    end
    
    % D2 trajectories, incl. time block averaging and sliding window processing
    %---------------------------------------------------------------------------
    if ~isempty(cacheD2Traj) % use cached D2 trajectories if present
      D2Traj = cacheD2Traj;
    else % if not cached, process q trajectory to get D2 trajectories
      
      if ~isHMMfromMD
        D2Traj = wigD(Par.qTraj);
      else
        % Average over the MD frames of each state, then follow the state
        % trajectories generated using optimized HMM parameters
        if isempty(D2State)
          D2State = stateaverage(wigD(Par.qTraj),MD.viterbiTraj,MD.nStates);
        end
        D2Traj = reshape(D2State(:,:,Par.stateTraj),5,5,[],nTraj);
      end

      % Average the Wigner D-matrices over time blocks
      if doBlockAveraging
        nBlocks = floor(size(D2Traj,3)/Par.BlockLength);
        idx = 1:nBlocks*Par.BlockLength;
        D2BlockAvg = mean(reshape(D2Traj(:,:,idx,:),5,5,Par.BlockLength,nBlocks,[]),3);
        D2BlockAvg = reshape(D2BlockAvg,5,5,nBlocks,[]);
      else
        D2BlockAvg = D2Traj;
      end
        
      % Sliding window processing
      if doSlidingWindowProcessing
        D2Traj = zeros(5,5,nSteps,nTraj);
        idx = 1:nSteps;
        for iTraj = 1:nTraj
          D2Traj(:,:,:,iTraj) = D2BlockAvg(:,:,idx,1);
          idx = idx + Par.lag;
          if alternatingTrajDirection
            idx = flip(idx);
          end
        end
      else
        D2Traj = D2BlockAvg;
      end
      
      % Cache processed trajectory if it is the same for all orientations
      % (all other models generate new trajectories for each orientation)
      if isMDdirect
        cacheD2Traj = D2Traj;
      end
    end
    
    % Combine local and global dynamics
    %---------------------------------------------------------------------------
    if ~isempty(Par.qLab)
      D2Lab = wigD(Par.qLab);
      D2Traj = pagemtimes(D2Lab, D2Traj);
    end
        
    % Calculate Hamiltonians
    %---------------------------------------------------------------------------
    % Only distinct orientations need Hamiltonians and propagators (e.g. for
    % jumps among a few states, most of them are repeated)
    H0 = cacheTensors.H0;
    D2 = reshape(D2Traj(:,:,1:nSteps,:),25,[]);
    [~,iUnique,iAll] = unique([real(D2); imag(D2)].','rows');
    H = cacheTensors.Q0(:) + cacheTensors.Q2*D2(:,iUnique);
    H = reshape(H,Sys.nStates,Sys.nStates,[]);

    % Calculate propagators
    %---------------------------------------------------------------------------
    % Propagators are exponentiated via eigendecomposition. The Hamiltonians are
    % symmetrized to remove roundoff, so that eig uses the Hermitian solver,
    % which returns real eigenvalues and unitary eigenvectors.
    useSzonly = true;
    if useSzonly
      % filter to eliminate Sx and Sy terms from Hamiltonians
      nStates = 2*Sys.Spins + 1;
      I(1:nStates(1)) = {ones(prod(nStates)/nStates(1))};
      SzFilter = blkdiag(I{:});
    else
      SzFilter = 1;
    end
    H0 = SzFilter.*H0;
    H0 = (H0 + H0')/2;
    H = SzFilter.*H;
    H = (H + pagectranspose(H))/2;
    
    % interaction frame transformation operator
    [V,E] = eig(H0,'vector');
    U0 = V*diag(exp(-1i*dtSpin*E))*V';
    
    % H = V*diag(E)*V', therefore exp(1i*dt*H) = V*diag(exp(1i*dt*E))*V'
    V = zeros(size(H));
    E = zeros(1,Sys.nStates,size(H,3));
    for k = 1:size(H,3)
      [V(:,:,k),E(1,:,k)] = eig(H(:,:,k),'vector');
    end
    clear H  % free memory before generating the propagators
    U = pagemtimes(V.*exp(1i*dtSpin*E),'none',V,'ctranspose');
    U = pagemtimes(U0,U);
    
    % Propagate density matrix, starting from S_x after pi/2 pulse, and
    % calculate tr(S_{+}\rho(t)), averaged over trajectories
    %---------------------------------------------------------------------------
    rho0 = sop(Sys.Spins,'x1');
    Splus = sop(Sys.Spins,'+1');
    idxU = reshape(iAll,nSteps,nTraj);  % propagator for each step and trajectory
    TDSignal = propagate_istos(rho0,U,idxU,Splus);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  otherwise
    error('Quantum propagation method Opt.Method=''%s'' not recognized.',PropagationMethod);
end


end
%===============================================================================
%===============================================================================
%===============================================================================


%-------------------------------------------------------------------------------
% Average tensors or Wigner D-matrices over all MD frames that belong to the same
% state, first over time, then over MD trajectories
%
%   T            size (n,n,nFrames,nMDTraj)
%   viterbiTraj  state of each MD frame, size (nMDTraj,nFrames)
%   TState       size (n,n,nStates)
function TState = stateaverage(T,viterbiTraj,nStates)

nMDTraj = size(viterbiTraj,1);
TState = zeros(size(T,1),size(T,2),nStates,nMDTraj);
for iState = 1:nStates
  for iTraj = 1:nMDTraj
    idxState = viterbiTraj(iTraj,:) == iState;
    TState(:,:,iState,iTraj) = mean(T(:,:,idxState,iTraj),3);
  end
end
TState = mean(TState,4,'omitnan');  % NaN: state not visited in a trajectory

end

%-------------------------------------------------------------------------------
% Propagate the nuclear part of the m_S=-1/2 subspace density matrix under a
% time-dependent hyperfine field, and return its trace.
%
%   a         hyperfine field in the lab frame, rad s^-1, size (3,nTraj,nSteps)
%   dt        time step, s
%   I         nuclear spin
%   traceNuc  trace for each time step and trajectory, size (nSteps,nTraj)
%
% In each time step, rho -> U*rho*U with U = exp(-i*theta*(n*I)), see Eqs. 35
% and 37 in [1]. U rotates the nuclear spin by theta = dt*|a|/2 about the
% direction n of the hyperfine field. Since rho starts as the identity, it is a
% rotation operator at all times, rho = exp(-i*w*(u*I)). Its angle w and axis u
% are stored as the unit quaternion S = cos(w/2), V = sin(w/2)*u.
% This holds for any I, but only without nuclear quadrupole interaction.
function traceNuc = nuclearrotation(a,dt,I)

[~,nTraj,nSteps] = size(a);

aNorm = sqrt(sum(a.^2,1));
n = a./max(aNorm,realmin);  % realmin: n = 0 (instead of NaN) for zero field
cosTheta = cos(dt/2*aNorm);
sinTheta = sin(dt/2*aNorm);

S = ones(1,nTraj);
V = zeros(3,nTraj);
w = zeros(nSteps,nTraj);
for iStep = 1:nSteps-1
  n_ = n(:,:,iStep);
  cos_ = cosTheta(:,:,iStep);
  sin_ = sinTheta(:,:,iStep);
  % U*rho*U mixes S and the component of V along n, and leaves the components
  % of V perpendicular to n unchanged
  Vpar = sum(n_.*V,1);
  V = V + n_.*(S.*sin_ + Vpar.*cos_ - Vpar);
  S = S.*cos_ - Vpar.*sin_;
  w(iStep+1,:) = 2*atan2(sqrt(sum(V.^2,1)),S);
end

% Trace of a rotation operator: sum over its eigenvalues exp(-i*m*w), m = -I..I
traceNuc = zeros(nSteps,nTraj);
for m = -I:I
  traceNuc = traceNuc + cos(m*w);
end

end

%-------------------------------------------------------------------------------
% Propagate the full density matrix of all trajectories, and return the
% expectation value tr(Det*rho), averaged over trajectories
%
%   rho0    initial density matrix, same for all trajectories
%   U       distinct propagators, size (nStates,nStates,nPropagators)
%   idxU    propagator to use at each time step, size (nSteps,nTraj)
%   Det     detection operator
function signal = propagate_istos(rho0,U,idxU,Det)

[nSteps,nTraj] = size(idxU);
signal = zeros(nSteps,1);
rho = repmat(rho0,1,1,nTraj);
for iStep = 1:nSteps
  signal(iStep) = sum(Det.'.*mean(rho,3),'all');
  U_ = U(:,:,idxU(iStep,:));
  rho = pagemtimes(U_,pagemtimes(rho,'none',U_,'ctranspose'));
end

end

%-------------------------------------------------------------------------------
% calculate Wigner D-matrices of specified rank from quaternions for 
% rotation of ISTOs
function D2 = wigD(q)

% nTraj = size(q,2);

A = q(1,:,:) - 1i*q(4,:,:);
B = -q(3,:,:) - 1i*q(2,:,:);
Ast = q(1,:,:) + 1i*q(4,:,:);
Bst = -q(3,:,:) + 1i*q(2,:,:);

Z = A.*Ast - B.*Bst;

ASq = A.*A;
BSq = B.*B;
AstSq = Ast.*Ast;
BstSq = Bst.*Bst;

% rank 1

% D1 = [            A.^2,       sqrt(2)*A.*B,           B.^2;
%        -sqrt(2)*A.*Bst,                  Z, sqrt(2)*Ast.*B;
%                 Bst.^2, -sqrt(2).*Ast.*Bst,         Ast.^2 ];
% D1 = zeros(3,3,size(q,2),size(q,3));
% D1(1,1,:,:) = A.^2;
% D1(1,2,:,:) = sqrt(2)*A.*B;
% D1(1,3,:,:) = B.^2;
% D1(2,1,:,:) = -sqrt(2)*A.*Bst;
% D1(2,2,:,:) = Z;
% D1(2,3,:,:) = sqrt(2)*Ast.*B;
% D1(3,1,:,:) = Bst.^2;
% D1(3,2,:,:) = -sqrt(2).*Ast.*Bst;
% D1(3,3,:,:) = Ast.^2;

% rank 2

% D2 = [                 A.^4,          2*A.^3.*B,     sqrt(6)*A.^2.*B.^2,         2*A.*B.^3,                 B.^4;
%                -2*A.^3.*Bst,      A.^2.*(2*Z-1),        sqrt(6)*A.*B.*Z,     B.^2.*(2*Z+1),          2*Ast.*B.^3;
%        sqrt(6)*A.^2.*Bst.^2, -sqrt(6)*A.*Bst.*Z,         1/2*(3*Z.^2-1), sqrt(6)*Ast.*B.*Z, sqrt(6)*Ast.^2.*B.^2;
%                -2*A.*Bst.^3,    Bst.^2.*(2*Z+1),   -sqrt(6)*Ast.*Bst.*Z,   Ast.^2.*(2*Z-1),          2*Ast.^3.*B;
%                      Bst.^4,     -2*Ast.*Bst.^3, sqrt(6)*Ast.^2.*Bst.^2,    -2*Ast.^3.*Bst,               Ast.^4 ];
D2 = zeros(5,5,size(q,2),size(q,3));
% D2(1,1,:,:) = A.^4;
D2(1,1,:,:) = ASq.*ASq;
D2(1,2,:,:) = 2*A.^3.*B;
% D2(1,3,:,:) = sqrt(6)*A.^2.*B.^2;
D2(1,3,:,:) = sqrt(6)*ASq.*BSq;
D2(1,4,:,:) = 2*A.*B.^3;
% D2(1,5,:,:) = B.^4;
D2(1,5,:,:) = BSq.*BSq;
D2(2,1,:,:) = -2*A.^3.*Bst;
% D2(2,2,:,:) = A.^2.*(2*Z-1);
D2(2,2,:,:) = ASq.*(2*Z-1);
D2(2,3,:,:) = sqrt(6)*A.*B.*Z;
% D2(2,4,:,:) = B.^2.*(2*Z+1);
D2(2,4,:,:) = BSq.*(2*Z+1);
D2(2,5,:,:) = 2*Ast.*B.^3;
% D2(3,1,:,:) = sqrt(6)*A.^2.*Bst.^2;
D2(3,1,:,:) = sqrt(6)*ASq.*BstSq;
D2(3,2,:,:) = -sqrt(6)*A.*Bst.*Z;
D2(3,3,:,:) = 1/2*(3*Z.^2-1);
D2(3,4,:,:) = sqrt(6)*Ast.*B.*Z;
% D2(3,5,:,:) = sqrt(6)*Ast.^2.*B.^2;
D2(3,5,:,:) = sqrt(6)*AstSq.*BSq;
D2(4,1,:,:) = -2*A.*Bst.^3;
% D2(4,2,:,:) = Bst.^2.*(2*Z+1);
D2(4,2,:,:) = BstSq.*(2*Z+1);
D2(4,3,:,:) = -sqrt(6)*Ast.*Bst.*Z;
% D2(4,4,:,:) = Ast.^2.*(2*Z-1);
D2(4,4,:,:) = AstSq.*(2*Z-1);
D2(4,5,:,:) = 2*Ast.^3.*B;
% D2(5,1,:,:) = Bst.^4;
D2(5,1,:,:) = BstSq.*BstSq;
D2(5,2,:,:) = -2*Ast.*Bst.^3;
% D2(5,3,:,:) = sqrt(6)*Ast.^2.*Bst.^2;
D2(5,3,:,:) = sqrt(6)*AstSq.*BstSq;
D2(5,4,:,:) = -2*Ast.^3.*Bst;
% D2(5,5,:,:) = Ast.^4;
D2(5,5,:,:) = AstSq.*AstSq;

end

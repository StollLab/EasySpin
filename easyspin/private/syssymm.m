% syssymm  Determine the symmetry of a spin system
%
%   [pointGroup,R_M2S] = syssymm(Sys)
%   [pointGroup,R_M2S] = syssymm(Sys,electronLabels,nucLabels)
%
%   Determines the point group of everything in Sys that is fixed in the molecular
%   frame: the spin Hamiltonian, the non-equilibrium state (initState), the
%   anisotropic line widths (lwAnisoG and strains), and the optical transition
%   dipole moment (tdm). To leave any of these out, clear it before the call.
%
%   An observable is spin-selective if equivalent spins contribute differently to it,
%   e.g. if only some of them are detected. It can have a lower symmetry than the spin
%   system. To get the symmetry of such an observable, provide spin labels.
%
%   Input:
%     Sys         spin system processed by validatespinsys
%     electronLabels, nucLabels
%                 labels for spin-selective observables, one number per electron
%                 spin and per nucleus. Equivalent spins must have different labels
%                 if they contribute differently to the observable. If empty or
%                 omitted, the observable is not electron- or nucleus-selective.
%
%   Output:
%     pointGroup  Schoenflies symbol of one of the 13 point groups that are
%                 supported by sphgrid and contain inversion
%     R_M2S       transformation matrix from the molecular frame to the symmetry
%                 frame; its rows are the axes of the symmetry frame. The main
%                 rotation axis is along z. If there are C2 axes perpendicular to
%                 it, one of them is along y.
%
%   Two field directions that are related by a rotation of the point group give
%   the same spectrum. Inversion of the field direction corresponds to time
%   reversal. It gives the same spectrum, except for intensities if the state in
%   Sys.initState is not invariant under time reversal. This is not checked here
%   (see timeevenstate).
%
%   'Dinfh' is also returned for axial systems without perpendicular C2 axes, since
%   sphgrid has no other axial grid. This occurs only for states that are not
%   invariant under time reversal, e.g. if the spins are polarized along the axis.

% A rotation Q is a symmetry rotation if it maps every property of the spin system
% onto itself, or onto the one of an equivalent spin with the same label. The symmetry
% is determined as follows:
%   1. Collect all second-rank tensors. Sum them over equivalent spins. These sums
%      don't change if a rotation maps equivalent spins onto each other.
%   2. Every symmetry axis is an eigenvector of all these sums. Candidates are the
%      axes of all tensor frames and of the molecular frame, and the eigenvectors of
%      a linear combination of the sums.
%   3. Go through the possible orders n of the main rotation axis in descending
%      order. The first candidate axis with a symmetry rotation by 360/n degrees is
%      the main axis. Then look for C2 axes perpendicular to it, and for C3 axes.
%
% All accepted rotations are tested explicitly. If a symmetry rotation is missed, then the
% point group is a subgroup of the actual one, so that a powder average is still correct,
% but needs more orientations. Known cases are:
%   - symmetry axes that are not among the candidates: C2 axes of higher-order terms that
%     are not along any tensor axis, the axis of an antisymmetric tensor without any
%     other anisotropy, and C2 and C4 axes of tetrahedral arrangements of nuclei (all if
%     not along the molecular axes)
%   - Th, if a tensor axis is along a C3 axis (S6 is returned)
%   - rotations that swap electrons in systems with more than two electrons, with orbital
%     angular momenta, or with higher-order terms
%   - rotations that swap any spins in systems with strains

function [pointGroup,R_M2S] = syssymm(Sys,electronLabels,nucLabels)

if nargin<2 || isempty(electronLabels), electronLabels = zeros(1,Sys.nElectrons); end
if nargin<3 || isempty(nucLabels), nucLabels = zeros(1,Sys.nNuclei); end
if numel(electronLabels)~=Sys.nElectrons || numel(nucLabels)~=Sys.nNuclei
  error('One label per electron spin and per nucleus is required.');
end

% Tolerance for comparing tensors, relative to their anisotropy. It allows tilts of about
% 0.001 deg, to accept rounded input angles such as 1.5708.
tol = 5e-5;

% A state with coherences between zero-field eigenstates depends on the phases of these
% eigenstates, which are arbitrary. Therefore, no rotational symmetry can be assumed.
if ~isempty(Sys.initState) && strcmp(Sys.initState{2},'zerofield') && ...
    ~isvector(Sys.initState{1}) && ~isdiag(Sys.initState{1})
  pointGroup = 'Ci';
  R_M2S = eye(3);
  return
end

% Collect everything that is fixed in the molecular frame
%-------------------------------------------------------------------------------
% Interaction tensors of each spin and each pair of spins
[Tspin,Tpair,tensorAxes] = interactiontensors(Sys);

% Tensors that belong to the spin system as a whole
Tglobal = diag(Sys.lwAnisoG.^2);
if ~isempty(Sys.tdm)
  Tglobal(:,:,end+1) = Sys.tdm*Sys.tdm.';
end

% Strains: changes of the interaction tensors, scaled for each tensor separately. The line
% widths are determined by the covariance matrix of all tensor elements.
tensorChanges = [];  % one column per strain mode
for k = 1:numel(Sys.StrainData.Tensors)
  dT = Sys.StrainData.Tensors(k).M;
  dT = dT/norm(dT(:));
  Tglobal(:,:,end+1) = sum(pagemtimes(dT,'none',dT,'transpose'),3); %#ok<AGROW>
  tensorChanges = [tensorChanges; reshape(dT,9,[])]; %#ok<AGROW>
end
strainCovariance = tensorChanges*tensorChanges.';
hasStrains = ~isempty(tensorChanges);

% Higher-order Hamiltonian terms and non-equilibrium state, given as operators. Their
% second-rank parts provide symmetry axes and a quick test.
[terms,termAxes] = higherorderterms(Sys);
tensorAxes = [tensorAxes termAxes];
operators = [terms stateoperator(Sys)];
for op = operators
  Tglobal(:,:,end+1) = secondranktensor(op); %#ok<AGROW>
end

% Find spins that can be swapped
%-------------------------------------------------------------------------------
% The type of a spin is the index of the first spin of the same kind. Only spins of the
% same type can be swapped by a rotation. Spins with different labels are of different
% type, since swapping them changes a spin-selective observable. Orbital angular momenta
% and higher-order terms belong to individual electrons, and strains to individual spins
% of any kind, so these spins are not swapped.
nElectrons = Sys.nElectrons;
nSpins = nElectrons + Sys.nNuclei;
spinType = 1:nSpins;
if nElectrons==2 && Sys.S(1)==Sys.S(2) && electronLabels(1)==electronLabels(2) && ...
    Sys.nL==0 && isempty(terms)
  spinType(2) = 1;
end
for k = 1:Sys.nNuclei
  sameKind = strcmp(Sys.Nucs,Sys.Nucs{k}) & Sys.n==Sys.n(k) & nucLabels==nucLabels(k);
  spinType(nElectrons+k) = nElectrons + find(sameKind,1);
end
canSwapSpins = any(spinType~=1:nSpins) && ~hasStrains;

% Sum tensors over equivalent spins
%-------------------------------------------------------------------------------
if canSwapSpins
  isType = double(spinType.'==unique(spinType));  % nSpins x nTypes
  Tsum = [reshape(Tglobal,9,[]), ...
    reshape(Tspin,9,[])*isType, reshape(Tpair,9,[])*kron(isType,isType)];
  tolSpin = swaptolerance(Tspin,tol);
  tolPair = swaptolerance(Tpair,tol);
else
  Tsum = [reshape(Tglobal,9,[]), reshape(Tspin,9,[]), reshape(Tpair,9,[])];
end

% Scale the anisotropic part of each tensor to unit size, so that large tensors can't
% hide small ones. The lower limit prevents that rounding errors of isotropic tensors are
% scaled up.
maxElement = max(abs(Tsum),[],1);
Tsum = removetrace(Tsum);
Tsum = Tsum./max(max(abs(Tsum),[],1),1e-9*maxElement+realmin);

% Candidates for symmetry axes
%-------------------------------------------------------------------------------
% Tensor axes come first, such that the symmetry frame is a tensor frame if possible
combination = reshape(Tsum*cos(1:size(Tsum,2)).',3,3);  % arbitrary, unequal weights
[combinationAxes,~] = eig(combination+combination.');
candidates = uniqueaxes([tensorAxes [0 0 1; 0 1 0; 1 0 0] combinationAxes]);

% The main axis must be an eigenvector of all tensors
Tsum = reshape(Tsum,3,3,[]);
Tv = pagemtimes(Tsum,candidates);
isEigenvector = all(abs(Tv-candidates.*sum(candidates.*Tv,1))<tol,[1 3]);
mainAxes = candidates(:,isEigenvector);

% Determine point group
%-------------------------------------------------------------------------------
pointGroup = 'Ci';
R_M2S = eye(3);

% Second-rank tensors of inequivalent spins allow only C2 and Cinf axes
onlyTensors = ~canSwapSpins && ~hasStrains && isempty(operators);
if onlyTensors
  orders = [Inf 2];
else
  orders = [Inf 6 4 3 2];
end

for n = orders
  angle = 360/n;  % degrees
  if isinf(n), angle = 50.7; end  % not a multiple of 360/n for any small n

  % Find main rotation axis
  z = [];
  for axis = mainAxes
    if isSymmetry(axis,angle)
      z = axis;
      break
    end
  end
  if isempty(z), continue; end

  % Complete the symmetry frame (columns: axes in the molecular frame)
  [frame,~] = eig(z*z.');
  frame(:,3) = z;
  frame(:,1) = frame(:,1)*det(frame);

  % Axial and spherical symmetry
  if isinf(n)
    if isSymmetry(frame*[1;1;1]/sqrt(3),120)
      pointGroup = 'O3';
    else
      pointGroup = 'Dinfh';
    end
    R_M2S = frame.';
    return
  end

  % Find C2 axis perpendicular to the main axis, and C3 axis along the diagonal. The C2
  % axis is put along y, since sphgrid assumes a mirror plane at phi = 0 (xz plane).
  hasC2 = false;
  hasC3 = false;
  canBeCubic = any(n==[2 4]) && ~onlyTensors;
  for y = perpendicularaxes(candidates,z)
    if ~isSymmetry(y,180), continue; end
    frameC2 = [crossmatrix(y)*z y z];
    hasC3 = canBeCubic && isSymmetry(frameC2*[1;1;1]/sqrt(3),120);
    if ~hasC2 || hasC3, frame = frameC2; end
    hasC2 = true;
    if hasC3 || ~canBeCubic, break; end
  end

  if hasC3
    groups = {'','Th','','Oh'};
  elseif hasC2
    groups = {'','D2h','D3d','D4h','','D6h'};
  else
    groups = {'','C2h','S6','C4h','','C6h'};
  end
  pointGroup = groups{n};
  R_M2S = frame.';
  return
end

  % Nested function: test whether a rotation (angle in degrees) is a symmetry rotation
  function tf = isSymmetry(axis,angle)
    c = cosd(angle);
    Q = c*eye(3) + (1-c)*(axis*axis.') + sind(angle)*crossmatrix(axis);

    % Sums of tensors: this is a complete test if there is nothing but tensors
    tf = all(abs(rotatetensors(Q,Tsum)-Tsum)<tol,'all');
    if ~tf || onlyTensors, return; end

    if hasStrains
      K = kron(eye(size(strainCovariance,1)/9),kron(Q,Q));
      change = K*strainCovariance*K.' - strainCovariance;
      tf = norm(change,'fro') < tol*norm(strainCovariance,'fro');
      if ~tf, return; end
    end

    if ~canSwapSpins
      tf = operatorsinvariant(operators,axis,angle,1:nSpins);
      return
    end

    % Find the spins onto which the spins are rotated
    rotatedSpin = rotatetensors(Q,Tspin);
    rotatedPair = rotatetensors(Q,Tpair);
    electronOrders = 1:nElectrons;
    if nElectrons==2 && spinType(2)==1, electronOrders = [1 2; 2 1]; end
    for k = 1:size(electronOrders,1)
      p = matchspins(electronOrders(k,:),rotatedSpin,rotatedPair);
      tf = ~isempty(p) && operatorsinvariant(operators,axis,angle,p);
      if tf, return; end
    end
  end

  % Nested function: find p such that all tensors of spin i, after the rotation, are
  % equal to the ones of the equivalent spin p(i). Returns [] if there is no such p.
  function p = matchspins(electrons,rotatedSpin,rotatedPair)
    p = [electrons zeros(1,nSpins-nElectrons)];
    for i = nElectrons+1:nSpins
      % Compare the tensors of the nucleus and its couplings to the electrons
      partners = [i 1:nElectrons];
      rotated = rotatedPair(:,:,i,partners);
      maxDiff = tolPair(1,1,i,partners);
      for j = [i nElectrons+1:nSpins]  % preferably, the nucleus stays the same
        isMatch = spinType(i)==spinType(j) && ~any(p==j) && ...
          all(abs(rotatedSpin(:,:,i)-Tspin(:,:,j))<=tolSpin(i),'all') && ...
          all(abs(rotated-Tpair(:,:,j,[j electrons]))<=maxDiff,'all');
        if isMatch, p(i) = j; break; end
      end
      if p(i)==0, p = []; return; end
    end
    % Compare everything, including the couplings between electrons and between nuclei
    allEqual = all(abs(rotatedSpin-Tspin(:,:,p))<=tolSpin,'all') && ...
      all(abs(rotatedPair-Tpair(:,:,p,p))<=tolPair,'all');
    if ~allEqual, p = []; end
  end

end
%===============================================================================


%===============================================================================
% Interaction tensors in the molecular frame, for nSpins electron and nuclear spins
%   Tspin      Zeeman tensors, 3 x 3 x nSpins
%   Tpair      tensors for pairs of spins, 3 x 3 x nSpins x nSpins: D and Q for i = j,
%              and ee, A, nn for i ~= j
%   frameAxes  axes of all tensor frames that are not along the molecular axes (columns)
function [Tspin,Tpair,frameAxes] = interactiontensors(Sys)

nElectrons = Sys.nElectrons;
nNuclei = Sys.nNuclei;
nSpins = nElectrons + nNuclei;
Tspin = zeros(3,3,nSpins);
Tpair = zeros(3,3,nSpins,nSpins);
frameAxes = zeros(3,0);

iPair = 0;
for i = 1:nElectrons
  Tspin(:,:,i) = tensor('g',Sys.fullg,i,1);
  if Sys.S(i)>1/2
    Tpair(:,:,i,i) = tensor('D',Sys.fullD,i,1);
  end
  for j = i+1:nElectrons
    iPair = iPair + 1;
    setcoupling(i,j,tensor('ee',Sys.fullee,iPair,1));
  end
end

for n = 1:nNuclei
  i = nElectrons + n;
  Tspin(:,:,i) = Sys.gn(n)*Sys.gnscale(n)*tensor('sigma',Sys.fullsigma,n,1);
  if Sys.I(n)>1/2
    Tpair(:,:,i,i) = tensor('Q',Sys.fullQ,n,1);
  end
  for e = 1:nElectrons
    setcoupling(e,i,tensor('A',Sys.fullA,n,e));
  end
end

if nNuclei>1 && any(Sys.nn,'all')
  iPair = 0;
  for i = nElectrons+1:nSpins
    for j = i+1:nSpins
      iPair = iPair + 1;
      setcoupling(i,j,tensor('nn',Sys.fullnn,iPair,1));
    end
  end
end

  function setcoupling(i,j,T)
    Tpair(:,:,i,j) = T;
    Tpair(:,:,j,i) = T.';
  end

  % Get one tensor from Sys.(field), given by principal values and Euler angles (rows
  % of 3 elements) or as full 3x3 matrix, and add its axes to the list (z axis first)
  function T = tensor(field,isFull,row,col)
    cols = 3*col + (-2:0);
    if isFull
      T = Sys.(field)(3*row+(-2:0),cols);
      % Matrices built from J, dip and dvec can be combined with eeFrame
      if strcmp(field,'ee') && any(Sys.eeFrame(row,:))
        R_M2T = erot(Sys.eeFrame(row,:));
        T = R_M2T.'*T*R_M2T;
      end
      [V,~] = eig(T+T.');
      frameAxes = [frameAxes V(:,[3 2 1])];
      return
    end
    pv = Sys.(field)(row,cols);
    if pv(1)==pv(2) && pv(1)==pv(3)
      T = pv(1)*eye(3);
      return
    end
    angles = Sys.([field 'Frame'])(row,cols);
    if ~any(angles)
      T = diag(pv);  % axes are along the molecular axes, which are always candidates
      return
    end
    R_M2T = erot(angles);
    T = R_M2T.'*diag(pv)*R_M2T;
    frameAxes = [frameAxes R_M2T([3 2 1],:).'];
  end

end


%===============================================================================
% Higher-order terms of the Hamiltonian (Sys.B*, Sys.CF*, Sys.Ham*)
%
% The 2*k+1 parameters of a term for one electron are the components of a tensor of
% rank k. To rotate it, represent it by the tensor operator of the same rank for an
% angular momentum k/2, the smallest one that allows this rank. This doesn't depend on
% the spin or the magnetic field, and treats each term separately.
%   ops        structure array, with one element per term and electron
%   frameAxes  axes of all tensor frames that are not along the molecular axes (columns)
function [ops,frameAxes] = higherorderterms(Sys)

ops = [];
frameAxes = zeros(3,0);

% Extended Stevens operators for the electron spins, see ham_zf
for k = 1:numel(Sys.B)
  for e = 1:size(Sys.B{k},1)
    if ~any(Sys.B{k}(e,:)), continue; end
    op = tensorterm(Sys.B{k}(e,:),@stevens);
    angles = Sys.BFrame{k}(e,:);
    if any(angles)
      U = rotationoperator(op.J,[0;0;1],angles(1)) * ...
          rotationoperator(op.J,[0;1;0],angles(2)) * ...
          rotationoperator(op.J,[0;0;1],angles(3));
      op.X = U*op.X*U';  % tensor frame -> molecular frame
      R_M2T = erot(angles);
      frameAxes = [frameAxes R_M2T([3 2 1],:).']; %#ok<AGROW>
    end
    ops = [ops op]; %#ok<AGROW>
  end
end

names = fieldnames(Sys);

% Crystal-field terms for the orbital angular momenta, see ham_cf
for name = names(strncmp(names,'CF',2)).'
  CF = Sys.(name{1});
  for e = 1:Sys.nL
    if any(CF(e,:))
      ops = [ops tensorterm(CF(e,:),@stevens)]; %#ok<AGROW>
    end
  end
end

% Higher-order Zeeman terms Ham<lB><lS><l>, see ham_ezho. B and S are coupled to a
% tensor of rank l. Terms with odd lB+lS or odd l are not part of the Hamiltonian.
for name = names(strncmp(names,'Ham',3)).'
  lB = str2double(name{1}(4));
  lS = str2double(name{1}(5));
  l = str2double(name{1}(6:end));
  if mod(lB+lS,2) || mod(l,2) || l==0, continue; end
  Ham = Sys.(name{1});
  for e = 1:Sys.nElectrons
    if any(Ham(e,:))
      ops = [ops tensorterm(Ham(e,:),@tesseral)]; %#ok<AGROW>
    end
  end
end

end


%-------------------------------------------------------------------------------
% Tensor operator of rank k for parameters of order q = k,...,-k. component(k,q) gives the
% component operators.
function op = tensorterm(coeffs,component)
k = (numel(coeffs)-1)/2;
op.spins = k/2;
op.J = totalangularmomentum(op.spins);
op.X = 0;
for i = find(coeffs)
  op.X = op.X + coeffs(i)*component(k,k+1-i);
end
end


%-------------------------------------------------------------------------------
% Extended Stevens operator for spin k/2
function T = stevens(k,q)
T = stev(k/2,[k q]);
end


%-------------------------------------------------------------------------------
% Normalized tesseral operator for spin k/2
function T = tesseral(k,q)
T = isto(k/2,[k abs(q)]);
if q>0
  T = (-1)^q*(T+T')/sqrt(2);
elseif q<0
  T = (-1)^q*(T-T')/(1i*sqrt(2));
end
end


%===============================================================================
% Non-equilibrium density matrix, without the isotropic part. Returns [] for thermal
% equilibrium and for populations of eigenstates of the Hamiltonian, since these have the
% symmetry of the Hamiltonian.
function op = stateoperator(Sys)

op = [];
if isempty(Sys.initState) || ~strcmp(Sys.initState{2},'uncoupled'), return; end

rho = full(Sys.initState{1});
if isvector(rho), rho = diag(rho); end
nStates = length(rho);
X = rho - trace(rho)/nStates*eye(nStates);
if norm(X,'fro')<=1e-12*norm(rho,'fro'), return; end

% The state can be given for the electron spins only
op.spins = Sys.S;
if nStates~=prod(2*Sys.S+1), op.spins = Sys.Spins; end
op.J = totalangularmomentum(op.spins);
op.X = X;

end


%===============================================================================
% Second-rank part of an operator X, given by the tensor Tr(X*(Ji*Jj+Jj*Ji))
function T = secondranktensor(op)
T = zeros(3);
for i = 1:3
  for j = 1:3
    T(i,j) = real(sum(op.X.'.*(op.J{i}*op.J{j}),'all'));
  end
end
% Add an isotropic part, since its size sets the limit for rounding errors
T = T + T.' + norm(op.X,'fro')*eye(3);
end


%===============================================================================
% Test whether operators are invariant under the rotation around axis by angle (in
% degrees), if this rotation maps each spin i onto the equivalent spin p(i). The tolerance
% is strict: If it is too small, only speed is lost, but if it is too large, spectra are
% wrong.
function tf = operatorsinvariant(operators,axis,angle,p)

tf = true;
for op = operators
  U = rotationoperator(op.J,axis,deg2rad(angle));
  rotatedX = U*op.X*U';

  % Swap spins by reordering the indices of the operator. The last spin corresponds to
  % the first dimension. Orbital angular momenta follow the spins and are not swapped.
  n = numel(op.spins);
  order = [p numel(p)+1:n];
  dims = n+1-fliplr(order(1:n));
  d = fliplr(2*op.spins(:).'+1);
  X = reshape(permute(reshape(op.X,[d d]),[dims n+dims]),size(op.X));

  tf = norm(rotatedX-X,'fro') <= 1e-8*norm(X,'fro');
  if ~tf, return; end
end

end


%===============================================================================
% Operator for the rotation around an axis by an angle (in radians)
function U = rotationoperator(J,axis,angle)
U = expm(-1i*angle*(axis(1)*J{1}+axis(2)*J{2}+axis(3)*J{3}));
end


%===============================================================================
% Operators of the total angular momentum, {Jx,Jy,Jz}
function J = totalangularmomentum(spins)
J = {0,0,0};
for c = 1:3
  for i = 1:numel(spins)
    J{c} = J{c} + full(sop(spins,[i c]));
  end
end
end


%===============================================================================
% Rotate tensors: Q*T*Q.'
function T = rotatetensors(Q,T)
T = pagemtimes(pagemtimes(Q,T),'none',Q,'transpose');
end


%===============================================================================
% Remove isotropic part from tensors, given as columns with 9 elements
function T = removetrace(T)
unity = [1;0;0;0;1;0;0;0;1];
T = T - unity*(unity.'*T)/3;
end


%===============================================================================
% Largest difference between two tensors that are considered equal, for each tensor
function maxDiff = swaptolerance(T,tol)
T9 = reshape(T,9,[]);
maxDiff = tol*max(abs(removetrace(T9)),[],1) + 1e-9*max(abs(T9),[],1);
maxDiff = reshape(maxDiff,1,1,size(T,3),size(T,4));
end


%===============================================================================
% Matrix K such that K*w is the cross product of v and w
function K = crossmatrix(v)
K = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
end


%===============================================================================
% Remove duplicate axes (columns), including antiparallel ones; keep the first
function v = uniqueaxes(v)
isParallel = abs(v.'*v)>1-1e-10;
v = v(:,~any(triu(isParallel,1),1));
end


%===============================================================================
% Projections of axes v onto the plane perpendicular to z, and the axes in this plane
% that are perpendicular to these projections
function y = perpendicularaxes(v,z)
y = v - z*(z.'*v);
len = vecnorm(y);
inPlane = len>1e-4;
y = y(:,inPlane)./len(inPlane);
y = uniqueaxes([y crossmatrix(z)*y]);
end

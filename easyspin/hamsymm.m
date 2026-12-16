% hamsymm  Determine spin Hamiltonian symmetry
%
%   PGroup = hamsymm(Sys)
%   [PGroup,R_M2S] = hamsymm(Sys)
%
%   Determines the point group of the Hamiltonian of a spin system and the
%   associated symmetry frame. Line widths and strains are not considered.
%
%   Input:
%     Sys     Spin system structure
%
%   Output:
%     PGroup  Schoenflies point group symbol, one of
%              'Ci','C2h','D2h','C4h','D4h','S6','D3d',
%              'C6h','D6h','Th','Oh','Dinfh','O3';
%              or 'C1' if Sys.tdm is given.
%     R_M2S   Transformation matrix from the molecular frame to the symmetry
%             frame. Its rows are the symmetry frame axes, given in the
%             molecular frame. Use R_M2S.'*grid.vecs to transform the vectors
%             from grid = sphgrid(PGroup,GridSize) to the molecular frame.

% This function implements two algorithms: (1) a geometric analysis, which
% determines the symmetry of each second-rank tensor and combines them, and (2) a
% more general (but more expensive) analysis based on comparing spin Hamiltonian
% eigenvalues for different magnetic field directions. The geometric analysis is
% used if all tensors are given by principal values and Euler angles, and the
% eigenvalue analysis is used in all other cases. Neither is perfect.
%
% The geometric analysis uses the principal values only to determine whether a
% tensor is isotropic, axial, or rhombic. It doesn't compare principal values of
% different tensors. Therefore, it is not able to identify higher symmetries when
% multiple tensors with identical principal values but different orientations are
% present. For example, it doesn't work for the CF3 radical, with three identical
% A tensors rotated around the zM axis. This has molecular symmetry C3v and spin
% Hamiltonian symmetry C3v x i = D3d. Geometric analysis returns Ci.
%
%   A = [80 87 262]*2.8;  % MHz
%   Sys.A = [A; A; A];
%   beta = 17.8;  % deg
%   Sys.AFrame = deg2rad([0 beta 0; -120 beta 0; 120 beta 0]);
%
% The eigenvalue analysis only tests the molecular frame and the tensor frames
% (including axis permutations). It fails if the symmetry frame is different from
% all of these. For example, for two identical axial A tensors with
% AFrame = deg2rad([20 30 17; 180+20 30 17]), it returns C2h instead of D2h.
% Similarly, if only the main symmetry axis is along an axis of one of these
% frames, but the C2 axes perpendicular to it are not, it returns C4h, S6, C6h
% instead of D4h, D3d, D6h. Frames of Stevens operator terms (Sys.B2Frame etc.) and
% the orientations of tensors given as full matrices are not used as test frames.
%
% Thankfully, "failure" results in a lower symmetry than the actual one
% being identified, so a powder average over the corresponding grid is still
% correct, but needs more orientations.
%
% A possible route for improvement is to generate more candidate symmetry
% frames when multiple equivalent tensors are present. Also, a more general
% geometric analysis could follow the same logic as the eigenvalue
% approach, by examining the tensors as triaxial ellipsoids.

function [PGroup,R_M2S] = hamsymm(Sys)

if nargin==0, help(mfilename); return; end

[Sys,err] = validatespinsys(Sys);
error(err);

% For calculations using photoselection, accurate results are in general only
% obtained if considering the full sphere (for specific combinations of tdm and
% laser polarization, lower symmetry should give an accurate result too, but
% this is safer in general).
if ~isempty(Sys.tdm)
  PGroup = 'C1';
  R_M2S = eye(3);
  return
end

% Check for anything beyond tensors given by principal values and Euler angles
higherOrderZeeman = anynonzero(Sys,'Ham');
crystalFieldTerms = anynonzero(Sys,'CF');
StevensTerms = ~isempty(Sys.B);
fullTensors = any([Sys.fullg Sys.fullA Sys.fullD Sys.fullee Sys.fullQ Sys.fullsigma Sys.fullnn]);

% Determine symmetry
if higherOrderZeeman || crystalFieldTerms || StevensTerms || fullTensors
  [PGroup,R_S2M] = hamsymm_eigs(Sys,higherOrderZeeman);
else
  [PGroup,R_S2M] = hamsymm_geom(Sys);
end
R_M2S = R_S2M.';

end
%===============================================================================


%===============================================================================
% Determine point group symmetry by comparing eigenvalues
function [pointGroup,R_S2M] = hamsymm_eigs(Sys,higherOrderZeeman)

% Collect candidate symmetry frames
%-------------------------------------------------------------------------------
% As defined for the spin system, AFrame and the like specify the Euler angles
% for the passive rotation R_M2A = erot(Sys.AFrame) which transforms a quantity
% (vector, tensor) from the molecular frame to the A frame. To go from the A
% frame to the molecular frame, use R_A2M = R_M2A.'. If v_A is a vector in
% the A frame representation, v_M = R_A2M*v_A is the same vector in the
% molecular frame representation. For tensors: T_M = R_A2M*T_A*R_A2M.'.

% Get Euler angles of the molecular frame and of all tensor frames
frameAngles = [0 0 0];
for field = ["gFrame","eeFrame","DFrame","QFrame","nnFrame","sigmaFrame","AFrame"]
  if isfield(Sys,field)
    % Get one frame per row (AFrame has 3 columns per electron spin)
    frameAngles = [frameAngles; reshape(Sys.(field).',3,[]).'];  %#ok<AGROW>
  end
end

% Any of the three axes of a tensor frame can be the main symmetry axis (z), so
% each tensor frame gives three candidate frames, related by cyclic permutations.
nTensorFrames = size(frameAngles,1);
frames = zeros(3,3,3,nTensorFrames);
for f = 1:nTensorFrames
  R_T2M = erot(frameAngles(f,:)).';  % columns: tensor frame axes in molecular frame
  frames(:,:,1,f) = R_T2M;
  frames(:,:,2,f) = R_T2M(:,[3 1 2]);
  frames(:,:,3,f) = R_T2M(:,[2 3 1]);
end

% Remove duplicate frames
[~,idx] = unique(reshape(frames,9,[]).','rows','stable');
frames = frames(:,:,idx);


% Set up symmetry tests
%-------------------------------------------------------------------------------
% A symmetry operation is present if the eigenvalues don't change when the
% operation is applied to the magnetic field. This is tested for a single field
% direction (in the candidate symmetry frame). It must not be close to any
% possible symmetry axis or mirror plane, since otherwise the changes can be too
% small to be detected.
%
% Only rotations need to be tested: Field inversion never changes the eigenvalues,
% so a mirror plane is equivalent to a C2 axis perpendicular to it.

theta = 62.4*pi/180;  % rad
phi = 11.3*pi/180;  % rad
Field = 350;  % field magnitude, mT
B_S = Field*ang2vec(phi,theta);  % test field vector, in (candidate) symmetry frame

Rz = @(angle) [cosd(angle) -sind(angle) 0; sind(angle) cosd(angle) 0; 0 0 1];
C2z = Rz(180);  % C2 axis along z
C3z = Rz(120);  % C3 axis along z
C4z = Rz(90);  % C4 axis along z
Cinfz = Rz(50.7);  % Cinf axis along z (angle is not a multiple of 360 deg/n for small n)
C2x = diag([1 -1 -1]);  % C2 axis along x
C2y = diag([-1 1 -1]);  % C2 axis along y
C3d = [0 0 1; 1 0 0; 0 1 0];  % C3 axis along [1;1;1]

% Orientation-independent spin Hamiltonian components
if ~higherOrderZeeman
  [H0,mux,muy,muz] = ham(Sys);
end


% Determine point group
%-------------------------------------------------------------------------------
% Determine the point group for each candidate frame, and keep the one that is
% last in this list.

pointGroups = {'Ci','C2h','D2h','C4h','D4h','S6','D3d','C6h','D6h','Th','Oh','Dinfh','O3'};
highestRank = 0;

for iFrame = 1:size(frames,3)

  frame = frames(:,:,iFrame);  % transformation matrix from candidate to molecular frame
  eigs0 = computeEigs(frame*B_S);  % reference eigenvalues

  % Determine rotational symmetry around z axis
  hasC2z = hasSymmetry(C2z);
  hasC3z = hasSymmetry(C3z);
  hasC4z = hasC2z && hasSymmetry(C4z);
  hasCinfz = hasC3z && hasC4z && hasSymmetry(Cinfz);

  % Determine point group by testing for additional axes
  if hasCinfz
    if hasSymmetry(C3d)
      group = 'O3';
    else
      group = 'Dinfh';
    end

  elseif hasC3z && hasC2z  % C6 axis along z
    if hasSymmetry(C2x)
      group = 'D6h';
    else
      group = 'C6h';
    end

  elseif hasC3z
    % The D3d grid from sphgrid (phi = 0 to 60 deg) requires a mirror plane at
    % phi=0, i.e. a C2 axis along y. If it is along x, rotate the frame by 90 deg.
    if hasSymmetry(C2y)
      group = 'D3d';
    elseif hasSymmetry(C2x)
      group = 'D3d';
      frame = frame*Rz(90);
    else
      group = 'S6';
    end

  elseif hasC4z
    if ~hasSymmetry(C2x)
      group = 'C4h';
    elseif hasSymmetry(C3d)
      group = 'Oh';
    else
      group = 'D4h';
    end

  elseif hasC2z
    if ~hasSymmetry(C2x)
      group = 'C2h';
    elseif hasSymmetry(C3d)
      group = 'Th';
    else
      group = 'D2h';
    end

  else
    group = 'Ci';
  end

  % Update if point group ranks higher than current best
  rank = find(strcmp(group,pointGroups));
  if rank>highestRank
    highestRank = rank;
    pointGroup = group;
    R_S2M = frame;
  end

end

  % Nested function: test whether the eigenvalues are invariant under rotation of
  % the field by R (given in the current candidate symmetry frame)
  function tf = hasSymmetry(R)
    threshold = 1e-12;
    eigs1 = computeEigs(frame*R*B_S);
    tf = norm(eigs1-eigs0) < threshold*(norm(eigs1)+norm(eigs0));
  end

  % Nested function: compute eigenvalues for a given field vector (molecular frame)
  function eigvals = computeEigs(B)
    if higherOrderZeeman
      H = ham(Sys,B);
    else
      H = H0 - B(1)*mux - B(2)*muy - B(3)*muz;
    end
    eigvals = sort(eig(H));
  end

end
%===============================================================================


%===============================================================================
% Determine point group symmetry using geometric reasoning
function [pointGroup,R_S2M] = hamsymm_geom(Sys)

% Collect all tensor types that apply to the spin system. Other fields can be present
% (e.g. Sys.nn = [] with one nucleus), but validatespinsys does not process them.
fields = ["g","D"];
if Sys.nElectrons>1
  fields = [fields "ee"];
end
if Sys.nNuclei>0
  fields = [fields "sigma" "A" "Q"];
end
if Sys.nNuclei>1
  fields = [fields "nn"];
end

% Disregard D for S=1/2 and Q for I=1/2
Sys.D(Sys.S<=1/2,:) = 0;
if Sys.nNuclei>0
  Sys.Q(Sys.I<=1/2,:) = 0;
end

% Start with full symmetry, and successively combine with each tensor
symmetry = 0;  % O3
R_S2M = eye(3);
for field = fields
  % Get one tensor per row (A and AFrame have 3 columns per electron spin)
  principalValues = reshape(Sys.(field).',3,[]).';
  frameAngles = reshape(Sys.(field+"Frame").',3,[]).';
  for t = 1:size(principalValues,1)
    [tensorSym,tensorFrame] = tensorsymmetry(principalValues(t,:),frameAngles(t,:));
    [symmetry,R_S2M] = combinesymms(symmetry,R_S2M,tensorSym,tensorFrame);
  end
end

pointGroups = {'O3','Dinfh','D2h','C2h','Ci'};
pointGroup = pointGroups{symmetry+1};

end


%===============================================================================
% tensorsymmetry   Determine second-rank tensor symmetry
%
% [symGroup,symFrame] = tensorsymmetry(principalValues,EulerAngles)
%
% Input:
%   principalValues 3-element array of principal values
%   EulerAngles     3-element array of Euler angles, in radians
% Output:
%   symGroup        0 for isotropic/O3, 1 for axial/Dinfh, 2 for rhombic/D2h
%   symFrame        transformation matrix from symmetry frame to molecular frame;
%                   for axial tensors, the unique axis is along z

function [symGroup,symFrame] = tensorsymmetry(principalValues,EulerAngles)

O3 = 0; Dinfh = 1; D2h = 2;

symFrame = erot(EulerAngles).';  % columns: tensor frame axes in molecular frame

xyEqual = principalValues(1)==principalValues(2);
xzEqual = principalValues(1)==principalValues(3);
yzEqual = principalValues(2)==principalValues(3);

if xyEqual && xzEqual
  symGroup = O3;
elseif xyEqual
  symGroup = Dinfh;
elseif xzEqual
  symGroup = Dinfh;
  symFrame = symFrame(:,[3 1 2]);  % unique axis is y
elseif yzEqual
  symGroup = Dinfh;
  symFrame = symFrame(:,[2 3 1]);  % unique axis is x
else
  symGroup = D2h;
end

end


%===============================================================================
% combinesymms  Combine symmetries of two tensors
%
%      [combinedSym,combinedFrame] = combinesymms(Sym1,frame1,Sym2,frame2)
%
%      Computes the combined symmetry group of Sym1 and Sym2.
%      Sym1 and Sym2 are symmetry group IDs: 0 O3, 1 Dinfh, 2 D2h,
%      3 C2h, 4 Ci. The columns of frame1 and frame2 are the symmetry axes in
%      a common reference frame, and the same holds for combinedFrame.
%      At least one of Sym1 and Sym2 must be O3, Dinfh or D2h.

function [combinedSym,combinedFrame] = combinesymms(Sym1,frame1,Sym2,frame2)

O3 = 0; Dinfh = 1; D2h = 2; C2h = 3; Ci = 4;

% Angle tolerance for parallel and perpendicular tests
% This only needs to absorb numerical errors and rounded input angles (e.g.
% 1.5708 for pi/2). If larger misalignments were neglected, the resulting grid
% would cover only part of the orientations, and spectra would be inaccurate.
tol = 0.001;  % deg

% Sort such that group 1 has the lower symmetry
if Sym1<Sym2
  [Sym2,Sym1] = deal(Sym1,Sym2);
  [frame2,frame1] = deal(frame1,frame2);
end

% The total symmetry is that of group 1 if it is already the lowest possible
% one (Ci), or if group 2 is O3.
if Sym1==Ci || Sym2==O3
  combinedSym = Sym1;
  combinedFrame = frame1;
  return
end

% Angles between the axes of group 1 (columns) and group 2 (rows), 0 to 90 deg
angles = real(acosd(abs(frame2.'*frame1)));
parallel = angles<tol;
perpendicular = angles>90-tol;

if Sym1==Dinfh  % Dinfh + Dinfh

  if parallel(3,3)
    combinedSym = Dinfh;
    combinedFrame = frame1;
  else
    if perpendicular(3,3)
      combinedSym = D2h;
    else
      combinedSym = C2h;
    end
    % The new z axis is perpendicular to both Dinfh axes
    z1 = frame1(:,3);
    newz = cross(z1,frame2(:,3));
    newz = newz/norm(newz);
    combinedFrame = [cross(z1,newz) z1 newz];
  end

else  % D2h or C2h + Dinfh or D2h

  % Determine which C2 axes of group 1 are also C2 axes of group 2. The C2 axes
  % are along x, y and z for D2h, along z for C2h, and along z and all directions
  % perpendicular to z for Dinfh.
  if Sym2==Dinfh
    sharedC2 = parallel(3,:) | perpendicular(3,:);
  else
    sharedC2 = any(parallel,1);
  end
  if Sym1==C2h
    sharedC2(1:2) = false;
  end

  if all(sharedC2)
    combinedSym = D2h;
    combinedFrame = frame1;
  elseif any(sharedC2)
    combinedSym = C2h;
    newz = find(sharedC2,1);
    combinedFrame = frame1(:,circshift(1:3,-newz));  % shared C2 axis along z
  else
    combinedSym = Ci;
    combinedFrame = frame1;  % can be arbitrary
  end

end

end


%===============================================================================
% Check whether any field starting with the given prefix has non-zero elements
function tf = anynonzero(Sys,prefix)
fields = fieldnames(Sys);
fields = fields(startsWith(fields,prefix));
tf = any(cellfun(@(f)any(Sys.(f)(:)),fields));
end

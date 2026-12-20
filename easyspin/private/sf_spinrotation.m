% sf_spinrotation  Spin rotation operator for the mol->lab frame transformation
%
%   U = sf_spinrotation(Spins,angles_M2L)
%
%   Rotation of all spins by the Euler angles of the transformation from the
%   molecular frame to the lab frame, in the product basis of the spins
%   (Kronecker product of the Wigner D matrices of the spins).
%
%   Input:
%     Spins       spin quantum numbers of all spins (Sys.Spins)
%     angles_M2L  Euler angles [phi theta chi] (radians) of the
%                 transformation from the molecular frame to the lab frame
%
%   Output:
%     U           rotation operator such that H_L = U'*H_M*U and
%                 rho_L = U'*rho_M*U, consistent with rotating the tensor
%                 frames of the spin system (rotatesystem in sf_engine_fullspace)

function U = sf_spinrotation(Spins,angles_M2L)
U = 1;
for S = Spins
  U = kron(U,wignerd(S,angles_M2L(1),angles_M2L(2),angles_M2L(3)));
end
end

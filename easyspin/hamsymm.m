% hamsymm  Determine spin Hamiltonian symmetry
%
%   PGroup = hamsymm(Sys)
%   [PGroup,R_M2S] = hamsymm(Sys)
%
%   Determines the point group of the Hamiltonian of a spin system and the
%   associated symmetry frame. Line widths, strains, the non-equilibrium state
%   (Sys.initState), and the transition dipole moment (Sys.tdm) are not considered.
%
%   Input:
%     Sys     Spin system structure
%
%   Output:
%     PGroup  Schoenflies point group symbol, one of
%              'Ci','C2h','D2h','C4h','D4h','S6','D3d',
%              'C6h','D6h','Th','Oh','Dinfh','O3'
%     R_M2S   Transformation matrix from the molecular frame to the symmetry
%             frame. Its rows are the symmetry frame axes, given in the
%             molecular frame. Use R_M2S.'*grid.vecs to transform the vectors
%             from grid = sphgrid(PGroup,GridSize) to the molecular frame.

% See private/syssymm for the method and its limitations.

function [PGroup,R_M2S] = hamsymm(Sys)

if nargin==0, help(mfilename); return; end

[Sys,err] = validatespinsys(Sys);
error(err);

% Leave out everything that is not part of the Hamiltonian
Sys.lwAnisoG = [0 0 0];
Sys.StrainData.Tensors = [];
Sys.initState = [];
Sys.tdm = [];

[PGroup,R_M2S] = syssymm(Sys);

end

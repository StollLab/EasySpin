% hamsymm  Determine spin Hamiltonian symmetry
%
%   PGroup = hamsymm(Sys)
%   [PGroup,R_M2S] = hamsymm(Sys)
%
%   Determines the point group of the Hamiltonian of a spin system and the
%   associated symmetry frame. Line widths, strains, and the non-equilibrium
%   state (Sys.initState) are not considered.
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

% See private/syssymm for the method and its limitations.

function [PGroup,R_M2S] = hamsymm(Sys)

if nargin==0, help(mfilename); return; end

[Sys,err] = validatespinsys(Sys);
error(err);

% With photoselection, the transition dipole moment can lower the symmetry of the
% spectrum. Return C1 (full sphere), which is always valid. p_gridsetup relies on this.
if ~isempty(Sys.tdm)
  PGroup = 'C1';
  R_M2S = eye(3);
  return
end

% Leave out everything that is not part of the Hamiltonian
Sys.lwAnisoG = [0 0 0];
Sys.StrainData.Tensors = [];
Sys.initState = [];

[PGroup,R_M2S] = syssymm(Sys);

end

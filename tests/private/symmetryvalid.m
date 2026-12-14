% symmetryvalid  Check whether outputs of hamsymm are valid for a spin system
%
%   ok = symmetryvalid(Sys,pointGroup,R_M2S)
%
% Calculates energies at symmetry-equivalent magnetic field directions, as given
% by the point group and the symmetry frame, and returns true if they are equal.
% This guarantees that the region covered by sphgrid(pointGroup,...) represents all
% orientations. It does not detect if the actual symmetry is higher.

function ok = symmetryvalid(Sys,pointGroup,R_M2S)

tol = 1e-9;
theta = 1;  % rad
phi = 0.2;  % rad

ok = areequal(R_M2S*R_M2S.',eye(3),1e-10,'abs') && det(R_M2S)>0;

% Get equivalent directions in the symmetry frame
n = ang2vec(phi,theta);
switch pointGroup
  case {'C1','Ci'}
    nEquivalent = n;
  case 'O3'
    nEquivalent = ang2vec([1.3 2.9 4.1],[0.3 1.5 2.2]);
  case 'Dinfh'
    nEquivalent = ang2vec([1.3 2.9 4.1],theta);
  otherwise
    [maxPhi,closedPhi] = runprivate('gridparam',pointGroup);
    if closedPhi  % mirror planes at phi=0 and phi=maxPhi
      nEquivalent = ang2vec([-phi 2*maxPhi-phi],theta);
    else  % rotation axis along z
      nEquivalent = ang2vec(phi+maxPhi,theta);
    end
    if any(strcmp(pointGroup,{'Th','Oh'}))  % C3 axis along [1;1;1]
      nEquivalent(:,end+1) = n([3 1 2]);
    end
end

E = energies(n);
for i = 1:size(nEquivalent,2)
  ok = ok && areequal(energies(nEquivalent(:,i)),E,tol,'rel');
end

  function E = energies(n)
    B = 350*R_M2S.'*n;  % mT, molecular frame
    E = sort(real(eig(ham(Sys,B))));
  end

end

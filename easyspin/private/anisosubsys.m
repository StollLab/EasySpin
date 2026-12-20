% anisosubsys    extract sub system responsible for anisotropy
%
%   SubSys = anisosubsys(Sys,lw);
%   SubSys = anisosubsys(Sys);

function subSys = anisosubsys(Sys,lw)

[subSys,err] = validatespinsys(Sys);
error(err);

if nargin==1
  lw = subSys.lwAnisoG;
end

nNuclei = subSys.nNuclei;
if (nNuclei==0), return; end

% Largest absolute principal value of the hyperfine tensor(s) of each nucleus
if subSys.fullA
  for iNuc = nNuclei:-1:1
    for iEl = subSys.nElectrons:-1:1
      Amax(iNuc,iEl) = norm(subSys.A(3*(iNuc-1)+(1:3),3*(iEl-1)+(1:3)));
    end
  end
else
  Amax = abs(subSys.A);
end
splitting = 2*subSys.I.*max(Amax,[],2).';
rmv = (splitting<min(lw));

% Increase lwAnisoG for each nucleus deleted
% to account for the additional broadening
% caused by this nucleus.
splitting(~rmv) = 0;
subSys.lwAnisoG = sqrt(lw.^2 + sum(splitting.^2));

subSys = nucspinrmv(subSys,find(rmv));

subSys.processed = 0;
[subSys,err] = validatespinsys(subSys);
error(err);

end

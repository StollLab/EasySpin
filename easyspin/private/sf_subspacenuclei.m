% sf_subspacenuclei  Nuclei in the nuclear subspaces of the subspace engine
%
%   shfNuclei = sf_subspacenuclei(Sys,Opt,ExciteWidth)
%
%   Selects the nuclei that the subspace engine includes in the nuclear
%   subspaces. The others go into the electronic core system, where they
%   only shift the EPR transitions. Nuclei with nuclear-nuclear couplings
%   (Sys.nn) must be in the nuclear subspaces, since the core system cannot
%   hold these couplings.
%
%   Input:
%     Sys    validated spin system; uses nNuclei, A, fullA, nn, fullnn
%     Opt    options; uses
%       Nuclei   indices of the nuclei to include, optional, default all
%                except the strongly coupled ones (see below)
%     ExciteWidth  excitation window (MHz) of Opt.IdealPulses, empty if
%                  there is none
%
%   Output:
%     shfNuclei  indices of the nuclei in the nuclear subspaces

function shfNuclei = sf_subspacenuclei(Sys,Opt,ExciteWidth)

% Nuclei with nuclear-nuclear couplings
nnCoupled = false(1,Sys.nNuclei);
if Sys.nNuclei>=2 && any(Sys.nn(:))
  allPairs = nchoosek(1:Sys.nNuclei,2);
  for iPair = 1:size(allPairs,1)
    if Sys.fullnn
      J = Sys.nn(3*(iPair-1)+(1:3),:);
    else
      J = Sys.nn(iPair,:);
    end
    if any(J(:))
      nnCoupled(allPairs(iPair,:)) = true;
    end
  end
end

if isfield(Opt,'Nuclei') && ~isempty(Opt.Nuclei)
  if any(Opt.Nuclei>Sys.nNuclei) || any(Opt.Nuclei<1)
    error('Index in Opt.Nuclei out of range.');
  end
  shfNuclei = Opt.Nuclei;
  missing = find(nnCoupled & ~ismember(1:Sys.nNuclei,shfNuclei));
  if ~isempty(missing)
    error('Opt.Nuclei must include all nuclei with nuclear-nuclear couplings (Sys.nn). Missing: %s.',...
      num2str(missing));
  end
else
  shfNuclei = 1:Sys.nNuclei;
  % With ideal pulses and an excitation window (Opt.IdealPulses), nuclei
  % with hyperfine couplings larger than the window are moved to the core
  % system: they only shift the EPR transitions. With finite pulses, all
  % nuclei are included and the pulses select the transitions.
  if ~isempty(shfNuclei) && ~isempty(ExciteWidth)
    strong = false(1,Sys.nNuclei);
    for iNuc = 1:Sys.nNuclei
      if Sys.fullA
        A_ = Sys.A((iNuc-1)*3+(1:3),:);
      else
        A_ = Sys.A(iNuc,:);
      end
      strong(iNuc) = max(abs(A_(:)))>ExciteWidth;
    end
    if any(strong & nnCoupled)
      error(['Nucleus %s has a hyperfine coupling larger than the excitation window of Opt.IdealPulses ' ...
        'and a nuclear-nuclear coupling (Sys.nn), so it cannot be moved to the core system. ' ...
        'Use finite pulses (Opt.IdealPulses = false).'],num2str(find(strong & nnCoupled)));
    end
    shfNuclei(strong) = [];
  end
end

end

function ok = test(opt) %#ok<FNDEF>

% Powder spectra from a grid region and the opposite region must be equal to the ones from
% a full-sphere grid, for all point groups, without and with partial ordering. This uses
% synthetic data: positions and widths are equal for opposite directions, intensities are
% only invariant under rotations. The ordering function has no symmetry.

groups = {'Ci','C2h','D2h','C4h','D4h','S6','D3d','C6h','D6h','Th','Oh','Dinfh'};
xAxis = linspace(95,125,100);
GridSize = [43 1; 15 3];  % without and with interpolation
tol = [0.005 0.03];
ordering = @(alpha,beta,gamma) exp(3*cos(beta)+sin(beta).*cos(gamma-0.3)+0.3*sin(beta).*sin(alpha));

ok = [];
for iGroup = 1:numel(groups)
  for iSize = 1:2
    [Exp,Opt] = gridsetup(groups{iGroup},GridSize(iSize,:));
    R = grouprotations(groups{iGroup},Opt.GridParams);
    [Pos,Int,Wid] = peakdata(ang2vec(Exp.phi,Exp.theta),R);
    [~,IntOpposite] = peakdata(-ang2vec(Exp.phi,Exp.theta),R);
    [Exp2,Opt2] = addantipodes(Exp,Opt);

    [ExpC1,OptC1] = gridsetup('C1',GridSize(iSize,:));
    [PosC1,IntC1,WidC1] = peakdata(ang2vec(ExpC1.phi,ExpC1.theta),R);

    for variant = 1:4
      ordered = variant>2;
      useWidths = mod(variant,2)==1;
      if useWidths, [W,WC1] = deal(Wid,WidC1); else, [W,WC1] = deal([]); end
      spcC1 = build(PosC1,IntC1,WC1,ExpC1,OptC1,ordered);
      spc = build([Pos Pos],[Int IntOpposite],[W W],Exp2,Opt2,ordered);
      spcOneSided = build(Pos,Int,W,Exp,Opt,ordered);
      % Compare integrated spectra, to average out ripples due to the finite grid
      deviation = @(y)max(abs(cumsum(y-spcC1)))/sum(spcC1);

      % One direction alone must be wrong, otherwise this test is meaningless
      ok(end+1) = deviation(spc)<tol(iSize) && deviation(spcOneSided)>3*tol(iSize); %#ok<AGROW>

      if opt.Display
        fprintf('%-5s [%d %d], widths %d, ordered %d: deviation %0.4f, without opposite directions %0.4f\n',...
          groups{iGroup},GridSize(iSize,:),useWidths,ordered,deviation(spc),deviation(spcOneSided));
      end
    end
  end
end

% Isotropic system: single orientation, and the opposite one
[Exp,Opt] = gridsetup('O3',[5 1]);
[Exp2,Opt2] = addantipodes(Exp,Opt);
spc = build([110 110],[1 3],[2 2],Exp2,Opt2,false);
ok(end+1) = areequal(spc,build(110,2,2,Exp,Opt,false),1e-10,'rel');

% No resonances
ok(end+1) = all(build(zeros(0,2),[],[],Exp2,Opt2,false)==0);
ok(end+1) = all(build([],[],[],Exp2,Opt2,false)==0);

  function spc = build(Pos,Int,Wid,Exp,Opt,ordered)
    if ordered
      Exp.Ordering = ordering;
      Opt.partiallyOrderedSample = true;
      Opt.R_L2S = {erot(0.4,0.9,0.2)};
    end
    spc = runprivate('p_buildspectrum',Pos,Int,Wid,[],xAxis,Exp,Opt);
  end

end


% Grid for a point group, without opposite directions
function [Exp,Opt] = gridsetup(group,GridSize)
Opt.disorderedSample = true;
Opt.partiallyOrderedSample = false;
Opt.GridSymmetry = group;
Opt.GridFrame = eye(3);
Opt.GridSize = GridSize;
Opt.Smoothing = 2;
Opt.separate = '';
Opt.allowNegIntensities = false;
[Exp,Opt] = runprivate('p_gridsetup',struct,struct,Opt);
end


function [Exp,Opt] = addantipodes(Exp,Opt)
Exp.OriWeights = [Exp.OriWeights Exp.OriWeights]/2;
Opt.antipodes = true;
end


% Line position, intensity and width for directions n. Each is a function with a maximum at
% a general direction a and at all directions that are equivalent by the rotations R.
function [Pos,Int,Wid] = peakdata(n,R)
a = ang2vec(0.23,1.1);
n = [a n];
[even,uneven] = deal(0);
for r = 1:size(R,3)
  z = a.'*R(:,:,r)*n;
  even = even + exp(8*(z.^2-1));
  uneven = uneven + exp(40*(z-1));
end
even = even(2:end)/even(1);
uneven = uneven(2:end)/uneven(1);
Pos = 100 + 20*even;
Wid = 1 + even;
Int = uneven;
end


% All rotations of a point group, in the frame used by sphgrid
function R = grouprotations(group,GridParams)
closedPhi = GridParams(3);
maxPhi = GridParams(5);
if strcmp(group,'Dinfh')
  R = zrotations(72);
else
  R = zrotations(round((1+~closedPhi)*pi/maxPhi));
  if closedPhi
    R = cat(3,R,pagemtimes(R,diag([-1 1 -1])));  % C2 axis along y
  end
  if any(strcmp(group,{'Th','Oh'}))
    C3 = [0 0 1; 1 0 0; 0 1 0];  % C3 axis along [1;1;1]
    R = cat(3,R,pagemtimes(R,C3),pagemtimes(R,C3*C3));
  end
end
end

function R = zrotations(n)
for k = n:-1:1
  angle = 2*pi*k/n;
  R(:,:,k) = [cos(angle) -sin(angle) 0; sin(angle) cos(angle) 0; 0 0 1];
end
end

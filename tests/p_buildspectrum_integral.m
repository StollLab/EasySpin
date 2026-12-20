function ok = test() %#ok<FNDEF>

% The integral over the spectrum is the line intensity times 8*pi^2 (integral
% over all orientations), for all sample types, grids and line broadenings

Intensity = 3;
xAxis = linspace(80,130,5001);
dx = xAxis(2) - xAxis(1);

Opt0.disorderedSample = true;
Opt0.partiallyOrderedSample = false;
Opt0.GridFrame = eye(3);
Opt0.Smoothing = 2;
Opt0.separate = 'transitions';
Opt0.allowNegIntensities = false;

integrate = @(spec)sum(spec,2).'*dx;
ref = 8*pi^2*Intensity*[1 2];  % two transitions
tol = 1e-6;

% Powders: isotropic, axial and nonaxial grid, without and with interpolation
ok = [];
GridSymmetry = {'O3','Dinfh','D2h','Ci'};
for iSym = 1:numel(GridSymmetry)
  for nInterp = [1 3]
    Opt = Opt0;
    Opt.GridSymmetry = GridSymmetry{iSym};
    Opt.GridSize = [10 nInterp];
    [Exp,Opt] = runprivate('p_gridsetup',struct,struct,Opt);

    Pos = 100 + 10*cos(Exp.theta).^2 + 5*(sin(Exp.theta).*cos(Exp.phi)).^2;
    Pos = [Pos; Pos+3]; %#ok<AGROW>
    Int = Intensity*[1;2]*ones(1,size(Pos,2));
    Wid = 0.5*ones(size(Pos));

    % With and without line broadening
    spec = runprivate('p_buildspectrum',Pos,Int,Wid,[],xAxis,Exp,Opt);
    ok(end+1) = areequal(integrate(spec),ref,tol,'rel'); %#ok<AGROW>
    spec = runprivate('p_buildspectrum',Pos,Int,[],[],xAxis,Exp,Opt);
    ok(end+1) = areequal(integrate(spec),ref,tol,'rel'); %#ok<AGROW>
  end
end

% Crystal with two orientations and three sites, two transitions. All lines have
% different intensities, to check that they are assigned to the correct spectrum.
nSites = 3;
nOri = 2;
Opt = Opt0;
Opt.nOctants = -2;
Opt.antipodes = false;
Exp = struct('OriWeights',4*pi*ones(1,nOri));
Pos = 100 + [1:6; 11:16];
Int = [1 2 4 8 16 32; 64 128 256 512 1024 2048];  % columns: all sites of first orientation first
Wid = 0.5*ones(size(Pos));
lineIntegral = 8*pi^2*reshape(sum(Int,1),nSites,nOri)/nSites/nOri;
separate = {'','orientations','sites'};
refCrystal = {sum(lineIntegral(:)), sum(lineIntegral,1), sum(lineIntegral,2).'};
for k = 1:3
  Opt.separate = separate{k};
  spec = runprivate('p_buildspectrum',Pos,Int,Wid,[],xAxis,Exp,Opt);
  ok(end+1) = areequal(integrate(spec),refCrystal{k},tol,'rel'); %#ok<AGROW>
  spec = runprivate('p_buildspectrum',Pos,Int,[],[],xAxis,Exp,Opt);
  ok(end+1) = areequal(integrate(spec),refCrystal{k},tol,'rel'); %#ok<AGROW>
end

ok = logical(ok);

end

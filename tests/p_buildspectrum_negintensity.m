function ok = test() %#ok<FNDEF>

% Negative intensities are rejected unless lines can be emissive. Very small
% negative intensities due to numerical errors are accepted.

Opt.disorderedSample = true;
Opt.partiallyOrderedSample = false;
Opt.GridSymmetry = 'D2h';
Opt.GridFrame = eye(3);
Opt.GridSize = [10 1];
Opt.separate = '';
[Exp,Opt] = runprivate('p_gridsetup',struct,struct,Opt);

xAxis = linspace(90,120,1001);
Pos = 100 + 10*cos(Exp.theta).^2;
build = @(Int,Opt)runprivate('p_buildspectrum',Pos,Int,[],[],xAxis,Exp,Opt);

Int0 = ones(size(Pos));
Int0(1) = 0;
IntTiny = Int0;
IntTiny(1) = -1e-9;
IntNeg = Int0;
IntNeg(1) = -0.1;

Opt.allowNegIntensities = false;
ok(1) = areequal(build(IntTiny,Opt),build(Int0,Opt),1e-8,'rel');
try
  build(IntNeg,Opt);
  ok(2) = false;
catch err
  ok(2) = contains(err.message,'Negative intensities');
end

Opt.allowNegIntensities = true;
ok(3) = areequal(build(-Int0,Opt),-build(Int0,Opt));

end

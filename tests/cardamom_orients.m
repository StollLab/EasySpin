function ok = test() %#ok<FNDEF>

% Par.Orients: a 2xN array sets the number of orientations, a 2-element vector
% is used Par.nOrients times, and inconsistent input is rejected

Sys.g = [2 2.1 2.2];
Sys.lw = 1;
Sys.tcorr = 1e-9;
Exp.mwFreq = 9.5;
Exp.Range = [300 350];
Par.Model = 'diffusion';
Par.dtSpin = 1e-9;
Par.dtSpatial = 1e-9;
Par.nSteps = 10;
Par.nTraj = 1;
Opt.Verbosity = 0;

phi = [0 1 2];
theta = [0.5 1 1.5];

% 2xN array without Par.nOrients: all N orientations are used
Par1 = Par;
Par1.Orients = [phi; theta];
rng(1)
[~,y1] = cardamom(Sys,Exp,Par1,Opt);
ok(1) = all(isfinite(y1)) && any(y1~=0);

% 2xN array with matching Par.nOrients gives the same result
Par1.nOrients = 3;
rng(1)
[~,y2] = cardamom(Sys,Exp,Par1,Opt);
ok(2) = areequal(y1,y2);

% 2-element vector, repeated Par.nOrients times
Par2 = Par;
Par2.Orients = [phi(1); theta(1)];
Par2.nOrients = 2;
[~,y3] = cardamom(Sys,Exp,Par2,Opt);
ok(3) = all(isfinite(y3)) && any(y3~=0);

% Inconsistent input is rejected
bad = {{[phi; theta], 5}, {[phi; theta; phi], []}, {[0 1 2], []}};
for k = 1:numel(bad)
  ParBad = Par;
  ParBad.Orients = bad{k}{1};
  if ~isempty(bad{k}{2}), ParBad.nOrients = bad{k}{2}; end
  try
    cardamom(Sys,Exp,ParBad,Opt);
    ok(3+k) = false;
  catch err
    ok(3+k) = contains(err.message,'Par.Orients');
  end
end

end

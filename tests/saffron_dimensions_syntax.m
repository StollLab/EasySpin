function ok = test()

% Equivalent forms of Exp.Dim1 give the same axis, signal and spectrum in
% both engines: spaces between parameters, and a step or a list of changes

Sys.Nucs = '1H';
Sys.A = [2 5];  % MHz
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.MolFrame = [0.3 0.7 0];
p90.Flip = pi/2;
p180.Flip = pi;
Exp.Sequence = {p90 0.1 p180 0.1};
n = 16;
Exp.nPoints = n;
dt = 0.02;  % µs

tol = 1e-10;
ok = logical([]);
for method = {'subspace','fullspace'}
  Opt.Method = method{1};
  Exp.Dim1 = {'d1,d2' dt};
  [x0,y0,info0] = saffron(Sys,Exp,Opt);
  for Dim1 = {{' d1, d2 ' dt}, {'d1,d2' dt*(0:n-1)}, {'d1' dt; 'd2' dt}}
    Exp.Dim1 = Dim1{1};
    [x,y,info] = saffron(Sys,Exp,Opt);
    ok(end+1) = areequal(x,x0,tol,'rel') && areequal(y,y0,tol,'rel') && ...
      isfield(info,'fd') && areequal(info.fd,info0.fd,tol,'rel'); %#ok<AGROW>
  end
end

% Axis of a changed element of a pulse field: values of this element
chirp.Type = 'quartersin/linear';
chirp.trise = 0.01;  % µs
chirp.tp = 0.05;  % µs
chirp.Flip = pi;
chirp.Frequency = [-50 50];  % MHz
E = rmfield(Exp,'Dim1');
E.Sequence = {p90 0.2 chirp 0.2};
E.nPoints = 3;
E.Dim1 = {'p2.Frequency' [0 10]};
[x1,y1] = saffron(struct,E);
E.Dim1 = {'p2.Frequency(2)' 10};
[x2,y2] = saffron(struct,E);
E.Dim1 = {'p2.Frequency(2)' [0;10;20]};
[x3,y3] = saffron(struct,E);
ok(end+1) = areequal(x1,[50 60 70],tol,'rel') && areequal(x2,x1,tol,'rel') && areequal(x3,x1,tol,'rel');
ok(end+1) = areequal(y2,y1,tol,'rel') && areequal(y3,y1,tol,'rel');

% Pulse length that starts at zero: needs the subspace engine, since the
% full-space engine cannot change between ideal and finite pulses
E = rmfield(Exp,'Dim1');
E.nPoints = 3;
E.Dim1 = {'p2.tp' 0.01};
try
  saffron(Sys,E,struct('Method','fullspace'));
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'zero at some points');
end

end

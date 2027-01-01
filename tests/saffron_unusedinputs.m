function ok = test()  %#ok<FNDEF>

% saffron gives an error for inputs that would have no effect: dimensions
% without number of points, parameters that the experiment does not use,
% and unknown pulse fields

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz
Opt.GridSize = 7;

p90.Flip = pi/2;
p180.Flip = pi;
Custom.Field = 350;  % mT
Custom.Sequence = {p90 0.1 p180 0.1};
Custom.nPoints = 3;
Custom.Dim1 = {'d1,d2' 0.02};

Predefined.Field = 350;  % mT
Predefined.tau = 0.1;  % µs
Predefined.nPoints = 3;

ok = logical([]);

% Valid inputs give no error, also with empty fields
E = Custom;
E.Dim2 = [];
E.tau = [];
E.Sequence{1}.Shape = [];
ok(end+1) = isempty(errorMessage(Sys,E,Opt));

% Dimensions without number of points
E = rmfield(Custom,'nPoints');
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Exp.Dim1 is given, but Exp.nPoints has 0');
E = Custom;
E.Dim2 = {'d2' 0.02};
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Exp.Dim2 is given, but Exp.nPoints has 1');
E = rmfield(Custom,{'nPoints','Dim1'});
E.Dim = {'d1' 0.02};
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Exp.Dim is not supported');

% Parameters of predefined experiments in a user-defined experiment
for f = {'tau','T','t1','t2','dt','tprf'}
  E = Custom;
  E.(f{1}) = 0.1;
  ok(end+1) = contains(errorMessage(Sys,E,Opt),['Exp.' f{1} ' is only used by predefined']); %#ok<AGROW>
end

% Parameters that a predefined experiment does not use
unused = {'2pESEEM',{'T','t1','t2','tprf'}; '3pESEEM',{'t1','t2','tprf'}; '4pESEEM',{'t1','t2','tprf'}; ...
  'HYSCORE',{'T','tprf'}; 'MimsENDOR',{'t1','t2','dt'}; 'DaviesENDOR',{'t1','t2','dt'}};
for k = 1:size(unused,1)
  E = Predefined;
  E.Sequence = unused{k,1};
  if contains(E.Sequence,'ENDOR')
    E.rfFreq = [10 20];  % MHz
    E.tp = 0.1;  % µs
    E.mwFreq = 9.8;  % GHz, off the center of the EPR line
  else
    E.dt = 0.02;  % µs
  end
  ok(end+1) = isempty(errorMessage(Sys,E,Opt)); %#ok<AGROW>
  for f = unused{k,2}
    E1 = E;
    E1.(f{1}) = 0.1;
    ok(end+1) = contains(errorMessage(Sys,E1,Opt),['Exp.' f{1} ' is not a parameter of ' E.Sequence]); %#ok<AGROW>
  end
end

% Unknown pulse fields
E = Custom;
E.Sequence{3}.flip = pi;
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Pulse 2: unknown field flip. Use Flip instead');
E = Custom;
E.Sequence{1}.Length = 0.01;
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Pulse 1: unknown field Length.');
E = Custom;
E.Sequence{1}.t = 0.01;
ok(end+1) = contains(errorMessage(Sys,E,Opt),'Give the pulse length in tp');

end

% Message of the error that saffron gives, empty if there is none
function msg = errorMessage(Sys,Exp,Opt)
msg = '';
try
  [~] = saffron(Sys,Exp,Opt);
catch err
  msg = err.message;
end
end

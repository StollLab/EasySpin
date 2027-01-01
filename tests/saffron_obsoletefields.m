function ok = test()  %#ok<FNDEF>

% Errors for input that is no longer supported: names of predefined
% experiments in Exp.Sequence and their parameters, and the old fields for
% the pulse sequence

Sys.S = 1/2;
Sys.g = 2;

p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.1 + (0:2)*0.02;  % µs
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.Sequence = {p90 tau p180 tau};

ok = logical([]);

fields = {'Flip','Phase','tp','t','Inc','tau','T','t1','t2','dt','tprf','nPoints','Range'};
for f = fields
  E = Exp;
  E.(f{1}) = [0 0];
  ok(end+1) = contains(errorMessage(Sys,E),['Exp.' f{1} ' is no longer supported']); %#ok<AGROW>
end

% Names of predefined experiments, as char array and string, also with
% their parameters and for S > 1/2
E = struct('Field',350,'dt',0.01,'tp',0.01);
SysT.S = 1;
SysT.D = 300;  % MHz
for name = {'2pESEEM',"HYSCORE"}
  E.Sequence = name{1};
  for S = {Sys,SysT}
    msg = errorMessage(S{1},E);
    ok(end+1) = contains(msg,'Predefined experiments') && contains(msg,name{1}); %#ok<AGROW>
  end
end

end

% Message of the error that saffron gives, empty if there is none
function msg = errorMessage(Sys,Exp)
msg = '';
try
  [~] = saffron(Sys,Exp);
catch err
  msg = err.message;
end
end

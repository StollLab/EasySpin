function ok = test()  %#ok<FNDEF>

% saffron gives an error for unknown pulse fields, which would have no
% effect, but not for empty fields

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz
Opt.GridSize = 7;

p90.Flip = pi/2;
p180.Flip = pi;
Custom.Field = 350;  % mT
Custom.Sequence = {p90 0.1 p180 0.1};

ok = logical([]);

% Valid inputs give no error, also with empty fields
E = Custom;
E.tau = [];
E.Sequence{1}.Shape = [];
ok(end+1) = isempty(errorMessage(Sys,E,Opt));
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

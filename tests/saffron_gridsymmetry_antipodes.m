function ok = test(opt) %#ok<FNDEF>

% For an initial state that is not time-even, the automatic grid must not contain the
% opposite field directions -n, since the engines include them themselves. The signal
% must agree with a grid of the symmetry of the Hamiltonian, D2h: the time-odd part of
% the state drops out of the powder signal.

Sys = struct('S',1/2,'g',[2 2.05 2.1],'Nucs','1H','A',[2 3 8]);
Sz = [1 0; 0 -1]/2;
Iz = Sz;
Sys.initState = {eye(4)/4 - kron(Sz,eye(2))/2 + kron(Sz,Iz),'uncoupled'};
p90.Flip = pi/2;
p180.Flip = pi;
tau = [0.1 0.12];  % µs
Exp.Field = 340;  % mT
Exp.mwFreq = 9.5;  % GHz
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';

Opt = struct('Method','fullspace','GridSize',7,'Verbosity',1);
[log,~,yAuto] = evalc('saffron(Sys,Exp,Opt)');
ok(1) = ~contains(log,'opposite directions');

Opt.Verbosity = 0;
Opt.GridSymmetry = 'D2h';
Opt.GridFrame = eye(3);
[~,yD2h] = saffron(Sys,Exp,Opt);
ok(2) = areequal(yAuto,yD2h,1e-10,'rel');

if opt.Display
  disp(log);
  disp([yAuto(:) yD2h(:)]);
end

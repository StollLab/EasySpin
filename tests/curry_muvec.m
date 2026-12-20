function ok = test() %#ok<FNDEF>

% Magnetic moment vector of an S=1/2 with rhombic g, for a crystal and for a powder

g = [2 2.5 3];
Sys = struct('S',1/2,'g',g);
Exp = struct('Field',[1000 5000],'Temperature',[2 10]);
Opt.Output = 'muvec mu';

% Crystal: compare to analytical expression for the thermal equilibrium
Exp.MolFrame = [0 0 0];
Exp.SampleFrame = [0.3 0.7 0.2];
[muvec,mu] = curry(Sys,Exp,Opt);

R_L2M = erot(Exp.SampleFrame);
n = R_L2M(:,3);  % field direction in molecular frame
geff = norm(g(:).*n);
direction = R_L2M.'*(g(:).^2.*n)/geff;  % in lab frame
x = geff*bmagn*(Exp.Field(:)/1e3)./(2*boltzm*Exp.Temperature);
muvecRef = kron(direction,bmagn/2*tanh(x));
ok(1) = areequal(muvec,muvecRef,1e-6,'rel');
ok(2) = areequal(muvec(5:6,:),mu,1e-12,'rel');

% Powder: no net magnetic moment perpendicular to the field
Exp = rmfield(Exp,{'MolFrame','SampleFrame'});
[muvec,mu] = curry(Sys,Exp,Opt);
ok(3) = all(muvec(1:4,:)==0,'all');
ok(4) = areequal(muvec(5:6,:),mu,1e-12,'rel');

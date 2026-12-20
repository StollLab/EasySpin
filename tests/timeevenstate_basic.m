function ok = test() %#ok<FNDEF>

% Products of an odd number of spin operators change sign under time reversal and must be
% removed from the state. All others must be retained.

ok = [];

% Single spin
Sx = sop(1,'x');
Sy = sop(1,'y');
Sz = sop(1,'z');
even = eye(3)/3 + 0.1*Sz^2 + 0.05*(Sx*Sy+Sy*Sx);
check(struct('S',1),even,0.1*Sx+0.05*Sy-0.02*Sz);

% Weak polarization
check(struct('S',1),eye(3)/3+1e-6*Sz^2,1e-6*Sy);
check(struct('S',1/2),eye(2)/2,1e-6*sop(1/2,'x'));

% Two electron spins and one nucleus, state given for all spins or for electrons only
Sys = struct('S',[1/2 1],'g',[2;2],'J',10,'Nucs','14N','A',[10 10]);
spins = [1/2 1 1];
even = eye(18) + 0.1*sop(spins,'xye') + 0.2*sop(spins,'zex');
check(Sys,even,0.1*sop(spins,'eey')+0.1*sop(spins,'xyz'));
even = eye(6) + 0.1*sop(Sys.S,'xy') - 0.1*sop(Sys.S,'yx');
check(Sys,even,0.1*sop(Sys.S,'ex'));

% Population vector
[Sys1,wasTimeEven] = timeeven(struct('S',1),{[0.6 0.3 0.1],'uncoupled'});
ok(end+1) = ~wasTimeEven && areequal(Sys1.initState{1},diag([0.35 0.3 0.35]),1e-12,'abs');

% No state, and populations of eigenstates
for state = {[],{[0.6 0.3 0.1],'eigen'},{[0.6 0.3 0.1],'zerofield'}}
  [Sys1,wasTimeEven,Sys0] = timeeven(struct('S',1,'D',[300 50]),state{1});
  ok(end+1) = wasTimeEven && isequal(Sys1,Sys0); %#ok<AGROW>
end

  function check(Sys,even,odd)
    [Sys1,wasTimeEven,Sys0] = timeeven(Sys,even);
    ok(end+1) = wasTimeEven && isequal(Sys1,Sys0);
    [Sys1,wasTimeEven] = timeeven(Sys,even+odd);
    ok(end+1) = ~wasTimeEven && areequal(full(Sys1.initState{1}),full(even),1e-12,'abs');
  end

end

function [Sys1,wasTimeEven,Sys0] = timeeven(Sys,state)
Sys.initState = state;
[Sys0,err] = runprivate('validatespinsys',Sys);
error(err);
[Sys1,wasTimeEven] = runprivate('timeevenstate',Sys0);
end

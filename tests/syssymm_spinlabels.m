function ok = test() %#ok<FNDEF>

% Spin-selective observables: equivalent spins with different labels must not be swapped

Sys = struct('g',[2 2.1 2.3],'Nucs','63Cu,1H,1H','A',[50 50 400; 2 3 12; 2 3 12]);
Sys.AFrame = [0 0 0; 0 pi/5 0; 0 -pi/5 0];
ok(1) = strcmp(group(Sys),'D2h');
ok(2) = strcmp(group(Sys,[],[0 1 1]),'D2h');
ok(3) = strcmp(group(Sys,1,[1 0 0]),'D2h');
ok(4) = strcmp(group(Sys,[],[0 1 0]),'C2h');

Sys = struct('S',[1/2 1/2],'g',[2 2.2 3; 2 2.2 3],'J',100);
Sys.gFrame = [0 pi/5 0; 0 -pi/5 0];
ok(5) = strcmp(group(Sys,[1 1]),'D2h');
ok(6) = strcmp(group(Sys,[1 0]),'C2h');

end

function pointGroup = group(Sys,varargin)
[Sys,err] = runprivate('validatespinsys',Sys);
error(err);
pointGroup = runprivate('syssymm',Sys,varargin{:});
end

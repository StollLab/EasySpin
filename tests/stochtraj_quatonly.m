function ok = test() %#ok<FNDEF>

% Opt.quatOnly: quaternion trajectories are returned as second output

Par.dt = 1e-9;  % s
Par.nSteps = 20;
Par.nTraj = 3;
Opt.quatOnly = true;

% Diffusion
Sys.tcorr = 10e-9;  % s
rng(1)
[t1,R,q1] = stochtraj_diffusion(Sys,Par);
rng(1)
[t2,q2] = stochtraj_diffusion(Sys,Par,Opt);
ok(1) = areequal(t1,t2) && areequal(q1,q2);
ok(2) = areequal(R,quat2rotmat(q2));

% Jumps
Sys = struct('TransRates',1e8*[-1 1; 1 -1],'Orientations',[0 0 0; 0.3 1.2 0.5]);
rng(1)
[t1,R,q1] = stochtraj_jump(Sys,Par);
rng(1)
[t2,q2] = stochtraj_jump(Sys,Par,Opt);
ok(3) = areequal(t1,t2) && areequal(q1,q2);
ok(4) = areequal(R,quat2rotmat(q2));

end

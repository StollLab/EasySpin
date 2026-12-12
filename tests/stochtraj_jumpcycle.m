function ok = test() %#ok<FNDEF>

% Deterministic jumps 1 -> 2 -> 3 -> 1: the state trajectories are known exactly

Sys.TransProb = [0 1 0; 0 0 1; 1 0 0];
Sys.Orientations = [0 0 0; 0.3 1.2 0.5; 2 0.7 1].';  % one column per state
Par.dt = 1e-9;  % s
Par.nSteps = 8;
qStates = euler2quat(Sys.Orientations);

% Single and multiple trajectories, with different starting states
StatesStart = {2, [3 1 2 1]};
for k = 1:2
  start = StatesStart{k};
  Par.StatesStart = start;
  Par.nTraj = numel(start);
  [~,~,qTraj,stateTraj] = stochtraj_jump(Sys,Par);
  stateRef = mod((0:Par.nSteps-1).' + start-1,3) + 1;
  ok(k,1) = areequal(stateTraj,stateRef);
  ok(k,2) = areequal(qTraj,reshape(qStates(:,stateRef),4,Par.nSteps,[]));
end

end

function ok = test() %#ok<FNDEF>

% Removing nuclei from a spin system with full tensor matrices

rng(1);
Sys.Nucs = '1H,14N,2H';
Sys.A = rand(9,6);  % two electron spins
Sys.Q = rand(9,3);
Sys.sigma = rand(9,3);

rmvidx = {[],1,2,3,[1 2],[1 3],[2 3],[3 1],[2 1]};
for k = numel(rmvidx):-1:1
  keep = setdiff(1:3,rmvidx{k});
  rows = 3*(keep-1) + (1:3).';
  Sys1 = nucspinrmv(Sys,rmvidx{k});
  ok(k) = isequal(Sys1.A,Sys.A(rows,:)) && isequal(Sys1.Q,Sys.Q(rows,:)) && ...
    isequal(Sys1.sigma,Sys.sigma(rows,:));
end

Sys1 = nucspinrmv(Sys,[1 2 3]);
ok(end+1) = ~any(isfield(Sys1,{'Nucs','A','Q','sigma'}));

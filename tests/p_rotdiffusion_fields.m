function ok = test() %#ok<FNDEF>

% All four fields give the same three principal diffusion rates, for
% isotropic, axial and rhombic input

tcorr = {3e-9, [3 1]*1e-9, [3 2 1]*1e-9, [3;2;1]*1e-9};  % s
tcorrFull = {[3 3 3]*1e-9, [3 3 1]*1e-9, [3 2 1]*1e-9, [3 2 1]*1e-9};

tol = 1e-12;
for k = numel(tcorr):-1:1
  Diff = 1/6./tcorr{k};  % s^-1
  ref = 1/6./tcorrFull{k};

  p = @(Sys) runprivate('p_rotdiffusion',Sys,true);
  ok(k,1) = areequal(p(struct('tcorr',tcorr{k})),ref,tol,'rel');
  ok(k,2) = areequal(p(struct('logtcorr',log10(tcorr{k}))),ref,tol,'rel');
  ok(k,3) = areequal(p(struct('Diff',Diff)),ref,tol,'rel');
  ok(k,4) = areequal(p(struct('logDiff',log10(Diff))),ref,tol,'rel');
end

ok = ok(:).';

% Empty fields count as not given
Diff = runprivate('p_rotdiffusion',struct('tcorr',[],'Diff',1e8),true);
ok(end+1) = areequal(Diff,[1 1 1]*1e8,tol,'rel');

% Without required rates, they can be absent or infinite
ok(end+1) = isempty(runprivate('p_rotdiffusion',struct('g',2),false));
ok(end+1) = all(isinf(runprivate('p_rotdiffusion',struct('tcorr',0),false)));

end

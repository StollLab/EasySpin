function ok = test() %#ok<FNDEF>

% Grid symmetry for spin systems with non-equilibrium state: must be the point group
% of the Hamiltonian if the state has the same symmetry, and a lower one otherwise.

% Hamiltonian symmetry, expected grid symmetry for state with the same symmetry,
% expected grid symmetry for rhombic state, spin, Stevens operator terms [k q Bkq]
systems = {
  'Ci',    'Ci',  'Ci',  7/2, [2 0 50; 2 1 20; 4 -3 3; 4 2 3]
  'C2h',   'C2h', 'C2h', 7/2, [2 0 50; 2 2 20; 4 -2 3]
  'D2h',   'D2h', 'D2h', 7/2, [2 0 50; 2 2 20; 4 4 3]
  'C4h',   'C4h', 'C2h', 7/2, [2 0 50; 4 4 20; 6 -4 3]
  'D4h',   'D4h', 'D2h', 7/2, [2 0 50; 4 4 20]
  'S6',    'S6',  'Ci',  7/2, [2 0 50; 4 3 20; 6 -3 3]
  'D3d',   'D3d', 'Ci',  7/2, [2 0 50; 4 3 20]   % C2 axis along y
  'D3d',   'D3d', 'Ci',  7/2, [2 0 50; 4 -3 20]  % C2 axis along x
  'C6h',   'C6h', 'C2h', 4,   [2 0 50; 6 6 5; 8 -6 0.1]
  'D6h',   'D6h', 'D2h', 7/2, [2 0 50; 6 6 5]
  'Th',    'Th',  'D2h', 7/2, [4 0 50; 4 4 250; 6 2 5; 6 6 -5]
  'Oh',    'Oh',  'D2h', 7/2, [4 0 50; 4 4 250]
  'Dinfh', 'D2h', 'D2h', 7/2, [2 0 50; 4 0 3]
  'O3',    'O3',  'D2h', 7/2, zeros(0,3)
  };

for s = size(systems,1):-1:1
  [HamSymmetry,sameState,rhombicState,S,terms] = systems{s,:};
  Sys = struct('S',S,'g',2);
  for t = 1:size(terms,1)
    k = terms(t,1);
    Bk = sprintf('B%d',k);
    if ~isfield(Sys,Bk), Sys.(Bk) = zeros(1,2*k+1); end
    Sys.(Bk)(k+1-terms(t,2)) = terms(t,3);
  end
  ok(s,1) = strcmp(hamsymm(Sys),HamSymmetry);

  % State with the symmetry of the zero-field Hamiltonian
  H0 = full(ham(Sys,[0 0 0]));
  rho = H0 + (1+norm(H0))*eye(2*S+1);
  ok(s,2) = strcmp(gridsymmetry(Sys,rho),sameState);

  % State with D2h symmetry
  ok(s,3) = strcmp(gridsymmetry(Sys,sop(S,'x')^2+2*sop(S,'y')^2),rhombicState);

  % State that is not invariant under time reversal
  ok(s,4) = strcmp(gridsymmetry(Sys,S*eye(2*S+1)+sop(S,'z')),'C1');

  % State defined in the eigenbasis of the Hamiltonian
  ok(s,5) = strcmp(gridsymmetry(Sys,{1:2*S+1,'eigen'}),sameState);
end

end

function symmetry = gridsymmetry(Sys,initState)
Sys.initState = initState;
Opt = struct('disorderedSample',true,'partiallyOrderedSample',false,'GridSize',5);
Opt.GridSymmetry = '';
Opt.GridFrame = [];
[~,Opt] = runprivate('p_gridsetup',Sys,struct,Opt);
symmetry = Opt.GridSymmetry;
end

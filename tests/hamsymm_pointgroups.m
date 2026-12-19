function ok = test() %#ok<FNDEF>

% Check point group and symmetry frame for high-spin systems with Stevens
% operator terms that give all possible point groups except O3

% point group, spin, terms [k q Bkq]
systems = {
  'Ci',  7/2, [2 0 50; 2 1 20; 4 -3 3; 4 2 3]
  'C2h', 7/2, [2 0 50; 2 2 20; 4 -2 3]
  'D2h', 7/2, [2 0 50; 2 2 20; 4 4 3]
  'C4h', 7/2, [2 0 50; 4 4 20; 6 -4 3]
  'D4h', 7/2, [2 0 50; 4 4 20]
  'S6',  7/2, [2 0 50; 4 3 20; 6 -3 3]
  'D3d', 7/2, [2 0 50; 4 3 20]   % C2 axis along y
  'D3d', 7/2, [2 0 50; 4 -3 20]  % C2 axis along x
  'C6h', 4,   [2 0 50; 6 6 5; 8 -6 0.1]
  'D6h', 7/2, [2 0 50; 6 6 5]
  'D6h', 6,   [2 0 50; 12 12 1e-4]  % C12 axis along z, must not be mistaken for Dinfh
  'Th',  7/2, [4 0 50; 4 4 250; 6 2 5; 6 6 -5]
  'Oh',  7/2, [4 0 50; 4 4 250]
  'Oh',  7/2, [4 0 50; 4 4 250; 6 0 10; 6 4 -210]
  'Dinfh', 7/2, [2 0 50; 4 0 3]
  };
frames = [0 0 0; 0.3 0.7 1.1];  % non-tilted and tilted

ok = false(size(systems,1),size(frames,1));
for s = 1:size(systems,1)
  for f = 1:size(frames,1)
    Sys = stevenssystem(systems{s,2},systems{s,3},frames(f,:));
    [pointGroup,R_M2S] = hamsymm(Sys);
    ok(s,f) = strcmp(pointGroup,systems{s,1}) && symmetryvalid(Sys,pointGroup,R_M2S);
  end
end

end

%-------------------------------------------------------------------------------
function Sys = stevenssystem(S,terms,frame)
Sys.S = S;
Sys.g = [2 2 2];
Sys.gFrame = frame;
for t = 1:size(terms,1)
  k = terms(t,1);
  q = terms(t,2);
  Bk = sprintf('B%d',k);
  if ~isfield(Sys,Bk)
    Sys.(Bk) = zeros(1,2*k+1);
    Sys.([Bk 'Frame']) = frame;
  end
  Sys.(Bk)(k+1-q) = terms(t,3);
end
end

function ok = test() %#ok<FNDEF>

% Isotope lists given as char, string, and cell arrays give the same result,
% also via the wrappers nucspin, nucgval, nucqmom, nucabund

[I0,gn0,qm0,w0] = nucdata('1H,14N,63Cu');
ref = {I0,gn0,qm0,w0};

inputs = {"1H,14N,63Cu", ' 1H , 14N,63Cu ', {'1H','14N','63Cu'}, ...
  {' 1H','14N ',"63Cu"}, {'1H,14N','63Cu'}};
for k = 1:numel(inputs)
  [I,gn,qm,w] = nucdata(inputs{k});
  ok(k) = isequal({I,gn,qm,w},ref); %#ok<AGROW>
end

% Wrappers, with char, string, and cell input
ok(end+1) = isequal(nucspin('1H,14N,63Cu'),I0);
ok(end+1) = isequal(nucspin("1H,14N,63Cu"),I0);
ok(end+1) = isequal(nucspin({' 1H','14N,63Cu'}),I0);
ok(end+1) = isequal(nucgval("1H,14N,63Cu"),gn0);
ok(end+1) = isequal(nucgval({' 1H','14N,63Cu'}),gn0);
ok(end+1) = isequal(nucqmom("1H,14N,63Cu"),qm0);
ok(end+1) = isequal(nucqmom({' 1H','14N,63Cu'}),qm0);
ok(end+1) = isequal(nucabund("1H,14N,63Cu"),w0);
ok(end+1) = isequal(nucabund({' 1H','14N,63Cu'}),w0);

% Basic values and output shape
ok(end+1) = isequal(I0,[1/2 1 3/2]);
ok(end+1) = areequal(gn0(1),5.5857,1e-4,'rel');
ok(end+1) = all(w0>0 & w0<=1);

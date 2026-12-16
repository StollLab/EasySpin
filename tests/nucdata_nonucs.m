function ok = test() %#ok<FNDEF>

% Empty isotope lists give empty outputs

emptyInputs = {'', "", ' ', ',', ' , ', {}, {''}, []};
for k = 1:numel(emptyInputs)
  Isotopes = emptyInputs{k};
  I = nucdata(Isotopes); %#ok<NASGU>
  [I,gn,qm,ab] = nucdata(Isotopes);
  ok(k) = isempty(I) && isempty(gn) && isempty(qm) && isempty(ab); %#ok<AGROW>
end

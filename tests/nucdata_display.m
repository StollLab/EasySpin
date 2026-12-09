function ok = test() %#ok<FNDEF>

% Without output arguments, nucdata prints a table (in input order) instead
% of the help text

txt = evalc('nucdata(''14N,1H'')');
lines = splitlines(strtrim(txt));

ok(1) = numel(lines)==3;
ok(2) = startsWith(lines{2},'14N') && startsWith(lines{3},'1H');
ok(3) = ~contains(txt,'Nuclear spin data');

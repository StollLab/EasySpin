function ok = test() %#ok<FNDEF>

% Parameters returned for ESP files must match the contents of the .par file

[~,~,p] = eprload('eprfiles/inga17MAY3.PAR');

% Values that continue on one or more indented lines
ok(1) = isequal(p.XPD1,[0 0 0 1 37 3 0 0 63 3 0 0 1045 2 0 0 1073 3 6]);
ok(2) = isequal(p.XLID,[256 208 224 224 2000 400 zeros(1,24) 48 48 0 0]);

% Value followed by an indented blank line
ok(3) = isequal(p.XPD11,[31 0 0 1 31 3 0 0 57 3]);

% Single-line values after continued ones
ok(4) = p.SSX==160 && strcmp(p.XLEF,'hyscore');

% Keywords that are not in the file must not be added
ok(5) = ~isfield(p,'JEX') && ~isfield(p,'JEY');

% Keywords that are in the file are returned
[~,~,p] = eprload('eprfiles/EMX_2Dpowersweep.par');
ok(6) = strcmp(p.JEX,'field-sweep') && strcmp(p.JEY,'mw-power-sweep');

end

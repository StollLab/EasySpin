function ok = test() %#ok<FNDEF>

% Test handling of descriptor file entries for BES3T files (.DTA/.DSC)

fileBase = tempname;
cleanup = onCleanup(@()delete([fileBase '.*']));

realFormat = {'IKKF REAL','IRFMT D'};
complexFormat = {'IKKF CPLX','IRFMT D','IIFMT D'};
twoValuesFormat = {'IKKF CPLX,REAL','IRFMT D,D','IIFMT D,D'};
raw = [1 -2 3 5];
nl = newline;

% Continued value with * and a last line without backslash
writebes3t(fileBase,[realFormat {'Prg begin\n\','a = 2 * b\n\','end exp','AVGS 3'}],raw);
[~,~,p] = eprload(fileBase);
ok(1) = strcmp(p.Prg,['begin' nl 'a = 2 * b' nl 'end exp']);
ok(2) = ~isfield(p,'xEnd') && p.AVGS==3;

% Blank line after backslash
writebes3t(fileBase,[realFormat {'Prg begin\n\','a = 2\','','AVGS 3'}],raw);
[~,~,p] = eprload(fileBase);
ok(3) = strcmp(p.Prg,['begin' nl 'a = 2']) && p.AVGS==3;

% End of file after backslash
writebes3t(fileBase,[realFormat {'Prg begin\n\','a = 2\'}],raw);
[~,~,p] = eprload(fileBase);
ok(4) = strcmp(p.Prg,['begin' nl 'a = 2']);

% Offset and slope, real data
writebes3t(fileBase,[realFormat {'IRTOF 100','IRTSP 2'}],raw);
[~,y] = eprload(fileBase);
ok(5) = isreal(y) && areequal(y(:),100+2*raw(:),1e-12,'rel');

% Offset and slope, complex data (missing IITSP means slope 1)
writebes3t(fileBase,[complexFormat {'IRTOF 100','IRTSP 2','IITOF -7'}],[raw; 10*raw]);
[~,y] = eprload(fileBase);
ok(6) = areequal(y(:),complex(100+2*raw(:),-7+10*raw(:)),1e-12,'rel');

% Offset and slope, two values per point, combined with scaling
writebes3t(fileBase,[twoValuesFormat {'IRTOF 100,4','IRTSP 2,3','IITOF -7,0','AVGS 5','EXPT CW'}],[raw; 10*raw; 20*raw]);
[~,y] = eprload(fileBase,'n');
ok(7) = areequal(y{1}(:),complex(100+2*raw(:),-7+10*raw(:))/5,1e-12,'rel');
ok(8) = isreal(y{2}) && areequal(y{2}(:),(4+3*20*raw(:))/5,1e-12,'rel');

% Mixed number formats are not supported
writebes3t(fileBase,{'IKKF REAL,REAL','IRFMT D,F'},[raw; raw]);
ok(9) = throwserror(@()eprload(fileBase),'mixed number formats');

% Units in brackets are not supported
writebes3t(fileBase,[realFormat {'EXPT CW','MWPW 4 [mW]'}],raw);
ok(10) = throwserror(@()eprload(fileBase,'P'),'MWPW');

% Comments after numbers are ignored (offset example from BES3T 2.0 manual, p. 32)
writebes3t(fileBase,[twoValuesFormat {'IRTOF 13.6,12.8   * Offset pairs for double-detection'}],[raw; 10*raw; 20*raw]);
[~,y] = eprload(fileBase);
ok(11) = areequal(y{1}(:),complex(13.6+raw(:),10*raw(:)),1e-12,'rel') && ...
  areequal(y{2}(:),12.8+20*raw(:),1e-12,'rel');

% Brackets in a comment are not mistaken for a unit
writebes3t(fileBase,[realFormat {'EXPT CW','MWPW 0.004 * power [W]'}],raw);
[~,y] = eprload(fileBase,'P');
ok(12) = areequal(y(:),raw(:)/2,1e-12,'rel');

end

%-------------------------------------------------------------------------------
function writebes3t(fileBase,lines,data)
% Write .DSC file with the given extra lines, and .DTA file with data
% (float64, big-endian, one column per point)
header = {'#DESC 1.2 * DESCRIPTOR INFORMATION *','BSEQ BIG','XTYP IDX',...
  sprintf('XPTS %d',size(data,2)),'XMIN 3400','XWID 30'};
f = fopen([fileBase '.DSC'],'w');
fprintf(f,'%s\n',header{:},lines{:});
fclose(f);
f = fopen([fileBase '.DTA'],'w','ieee-be');
fwrite(f,data,'float64');
fclose(f);
end

%-------------------------------------------------------------------------------
function tf = throwserror(fcn,text)
% True if fcn throws an error with a message that contains the given text
tf = false;
try
  fcn();
catch err
  tf = contains(err.message,text);
end
end

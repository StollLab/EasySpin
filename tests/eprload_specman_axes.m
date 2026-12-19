function ok = test() %#ok<FNDEF>

% Test that the axes of SpecMan files are assigned to the correct data dimensions.
% Data are stored in the order transient, X, Y, Z. Sum (S) and parameter (P) axes
% don't add a data dimension.

fileBase = tempname;
cleanup = onCleanup(@()delete([fileBase '.*']));

B = (10:2:16).';  % mT
T = (5:5:20).';  % K
t = (0:4).'*4e-9;  % s

integrated = 'transient = I,100,1,a';
transient = 'transient = T,5,1,a';

% X and Y axes of equal length, defined in either order
writespecman(fileBase,[4 4],{integrated,'sweep0 = X,4,1,B0','sweep1 = Y,4,1,Temp'});
[x,~,p] = eprload([fileBase '.d01']);
ok(1) = areequal(x{1},B,1e-12,'rel') && areequal(x{2},T,1e-12,'rel');
ok(2) = startsWith(p.xlabel,'B0') && startsWith(p.ylabel,'Temp');

writespecman(fileBase,[4 4],{integrated,'sweep0 = Y,4,1,Temp','sweep1 = X,4,1,B0'});
[x,~,p] = eprload([fileBase '.d01']);
ok(3) = areequal(x{1},B,1e-12,'rel') && areequal(x{2},T,1e-12,'rel');
ok(4) = startsWith(p.xlabel,'B0') && startsWith(p.ylabel,'Temp');

% Sum axis before and after X axis, with and without type suffix
sumTypes = {'S','Srf'};
for k = 1:2
  sumAxis = [sumTypes{k} ',8,1,ph'];

  writespecman(fileBase,[5 4],{transient,['sweep0 = ' sumAxis],'sweep1 = Xr,4,1,B0'});
  x = eprload_axes(fileBase);
  ok(end+1) = iscell(x) && areequal(x{1},t,1e-12,'rel') && areequal(x{2},B,1e-12,'rel'); %#ok<AGROW>

  writespecman(fileBase,4,{integrated,'sweep0 = X,4,1,B0',['sweep1 = ' sumAxis]});
  x = eprload_axes(fileBase);
  ok(end+1) = ~iscell(x) && areequal(x,B,1e-12,'rel'); %#ok<AGROW>
end

% Parameter axis before X axis
writespecman(fileBase,4,{integrated,'sweep0 = P,3,1,ph','sweep1 = X,4,1,B0'});
x = eprload_axes(fileBase);
ok(end+1) = ~iscell(x) && areequal(x,B,1e-12,'rel');

% Three dimensions: transient, X, Y
RF = [1; 2; 5];  % MHz
writespecman(fileBase,[5 4 3],{transient,'sweep0 = X,4,1,B0','sweep1 = Y,3,1,RF'});
[x,y,p] = eprload([fileBase '.d01']);
ok(end+1) = isequal(size(y),[5 4 3]) && numel(x)==3;
ok(end+1) = areequal(x{1},t,1e-12,'rel') && areequal(x{2},B,1e-12,'rel') && areequal(x{3},RF,1e-12,'rel');
ok(end+1) = startsWith(p.zlabel,'RF');

% Four dimensions: transient, X, Y, Z
writespecman(fileBase,[5 4 3 4],{transient,'sweep0 = X,4,1,B0','sweep1 = Y,3,1,RF','sweep2 = Z,4,1,Temp'});
[x,y,p] = eprload([fileBase '.d01']);
ok(end+1) = isequal(size(y),[5 4 3 4]) && numel(x)==4;
ok(end+1) = areequal(x{1},t,1e-12,'rel') && areequal(x{2},B,1e-12,'rel') && ...
  areequal(x{3},RF,1e-12,'rel') && areequal(x{4},T,1e-12,'rel');
ok(end+1) = startsWith(p.zlabel,'RF') && startsWith(p.x4label,'Temp');

end

%-------------------------------------------------------------------------------
function x = eprload_axes(fileBase)
[x,~] = eprload([fileBase '.d01']);
end

%-------------------------------------------------------------------------------
function writespecman(fileBase,dims,sweepLines)
% Write .d01 file with a single stream of the given dimensions in float format,
% and .exp file with the given lines in the [sweep] section
f = fopen([fileBase '.d01'],'w','ieee-le');
fwrite(f,[1 1],'uint32');  % number of streams, data format (1 = float)
fwrite(f,[numel(dims) dims ones(1,4-numel(dims)) prod(dims)],'int32');
fwrite(f,1:prod(dims),'float32');
fclose(f);

lines = [{'[general]','name = test','[sweep]'},sweepLines,...
  {'[params]','B0 = 10 mT step 2 mT;p;Field@FLD',...
  'Temp = 5 K to 20 K;p;Temperature@ITC','RF = 1 MHz, 2 MHz, 5 MHz;p;Freq@Gen','ph = 1 to 8;p;PPL variable',...
  '[streams]','names = Re','units = V','dwelltime = 4 ns','triggers = 1'}];
f = fopen([fileBase '.exp'],'w');
fprintf(f,'%s\n',lines{:});
fclose(f);
end

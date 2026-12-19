function ok = test() %#ok<FNDEF>

% Test that eprload finds the .exp file that belongs to a SpecMan .d01 file,
% and that it returns the data if there is no .exp file

folder = fullfile(tempname,'run_d01');
mkdir(folder);
cleanup = onCleanup(@()rmdir(fileparts(folder),'s'));

data = reshape(1:20,5,4);
t = (0:4).'*4e-9;  % s
B = (10:2:16).';  % mT

% 'd01' in folder name and file name
fileBase = fullfile(folder,'d01_sample');
writed01([fileBase '.d01'],data);
writeexp([fileBase '.exp']);
[x,y,p] = eprload([fileBase '.d01']);
ok(1) = areequal(y,data) && strcmp(strtrim(p.general_name),'test');
ok(2) = areequal(x{1},t,1e-12,'rel') && areequal(x{2},B,1e-12,'rel');

% Upper-case file extensions
fileBase = fullfile(folder,'uppercase');
writed01([fileBase '.D01'],data);
writeexp([fileBase '.EXP']);
[x,y] = eprload([fileBase '.D01']);
ok(3) = areequal(y,data) && areequal(x{2},B,1e-12,'rel');

% Missing .exp file: data with point indices as axes, no parameters
warningState = warning('off');
restoreWarnings = onCleanup(@()warning(warningState));
fileName = fullfile(folder,'noexp.d01');

writed01(fileName,data);
lastwarn('');
[x,y,p] = eprload(fileName);
ok(4) = areequal(y,data) && isempty(p) && contains(lastwarn,'noexp.exp');
ok(5) = areequal(x{1},(1:5).') && areequal(x{2},(1:4).');

writed01(fileName,data(:,1));
[x,y] = eprload(fileName);
ok(6) = areequal(y,data(:,1)) && areequal(x,(1:5).');

end

%-------------------------------------------------------------------------------
function writed01(fileName,data)
% Write .d01 file with a single stream of 2D data in float format
f = fopen(fileName,'w','ieee-le');
fwrite(f,[1 1],'uint32');  % number of streams, data format (1 = float)
fwrite(f,[2 size(data) 1 1 numel(data)],'int32');
fwrite(f,data,'float32');
fclose(f);
end

%-------------------------------------------------------------------------------
function writeexp(fileName)
% Write .exp file for a 5-point transient and a 4-point field axis
lines = {'[general]','name = test',...
  '[sweep]','transient = T,5,1,a','sweep0 = X,4,1,B0',...
  '[params]','B0 = 10 mT step 2 mT;p;Field@FLD',...
  '[streams]','names = Re','units = V','dwelltime = 4 ns','triggers = 1'};
f = fopen(fileName,'w');
fprintf(f,'%s\n',lines{:});
fclose(f);
end

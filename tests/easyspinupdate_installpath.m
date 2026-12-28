function ok = test()

% Check that easyspinupdate installs the new version next to the old one, and
% that it names the old installation folder (and not its parent) for removal.
% This runs offline: the functions that access the installation, the web and the
% saved search path are replaced by stubs in the current folder.

workDir = tempname;
parentDir = fullfile(workDir,'parent');
oldRoot = fullfile(parentDir,'easyspin-1.0.0');
stubDir = fullfile(workDir,'stubs');
mkdir(oldRoot);
mkdir(stubDir);

% Build zip file with new version
newVersion = 'easyspin-1.0.1';
mkdir(fullfile(workDir,newVersion,'easyspin'));
writefile(fullfile(workDir,newVersion,'easyspin','dummy.txt'),'dummy');
zipSource = fullfile(workDir,'source.zip');
zip(zipSource,newVersion,workDir);

writefile(fullfile(stubDir,'easyspin.m'),sprintf( ...
  'function info = easyspin(~)\ninfo.Root = ''%s'';\ninfo.Version = ''1.0.0'';\n',oldRoot));
writefile(fullfile(stubDir,'websave.m'),sprintf( ...
  'function f = websave(f,varargin)\ncopyfile(''%s'',f);\n',zipSource));
writefile(fullfile(stubDir,'savepath.m'),sprintf('function savepath()\n'));

oldPath = path;
oldDir = cd(stubDir);
cleanup = onCleanup(@()restore(oldPath,oldDir,workDir));

msg = evalc('easyspinupdate(''1.0.1'')');
ok(1) = isfolder(fullfile(parentDir,newVersion,'easyspin'));
ok(2) = contains(msg,['(' oldRoot ')']);

% Installed version is not downloaded again
msg = evalc('easyspinupdate(''1.0.0'')');
ok(3) = contains(msg,'already installed') && ~contains(msg,'Downloading');

% Current installation is not overwritten if its folder has the name of the
% requested version
writefile(fullfile(stubDir,'easyspin.m'),sprintf( ...
  'function info = easyspin(~)\ninfo.Root = ''%s'';\ninfo.Version = ''1.0.0'';\n',fullfile(parentDir,'easyspin-1.0.2')));
clear easyspin
try
  evalc('easyspinupdate(''1.0.2'')');
  ok(4) = false;
catch ME
  ok(4) = contains(ME.message,'rename this folder');
end

end

function writefile(fileName,str)
fid = fopen(fileName,'w');
fwrite(fid,str);
fclose(fid);
end

function restore(oldPath,oldDir,workDir)
cd(oldDir);
path(oldPath);
rmdir(workDir,'s');
end

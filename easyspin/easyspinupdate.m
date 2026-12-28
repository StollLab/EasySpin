% easyspinupdate  Checks online for a new version and installs it
%
% Possible calls:
%   easyspinupdate            installs the newest version of the installed
%                             release channel, if an update is available
%   easyspinupdate('stable')  installs the newest version of the given release
%                             channel ('stable' or 'development')
%   easyspinupdate('6.0.15')  installs the given EasySpin version
%
% The new version is installed next to the folder of the current installation
% and added to the MATLAB search path. The current installation is not removed.

function easyspinupdate(onlineVersion)

% ---------------------------------------------------------------
% If easyspinupdate is called without argument, a version check is run.
% If a newer version is available, easyspinupdate is called again with the
% newer version as argument.
if nargin == 0
  [UpdateAvailable, onlineVersion] = easyspinversioncheck;
  if UpdateAvailable
    easyspinupdate(onlineVersion);
  end
  return
end

if all(isstrprop(onlineVersion,'alpha'))
  installedVersion = easyspin('info');
  UpdateOpt.Channel = onlineVersion;
  UpdateOpt.Silent = true;
  [~, onlineVersion] = easyspinversioncheck(installedVersion,UpdateOpt);
  if isempty(onlineVersion)
    msg = ['Could not find the latest version for release channel "' UpdateOpt.Channel '". Please check the channel name and your internet connection.'];
    disp(msg)
    return
  end
end

% ---------------------------------------------------------------
% Download and install

versionToGet = onlineVersion;

% Determine installation path of currently installed EasySpin
installedVersion = easyspin('info');
oldPath = installedVersion.Root;

if strcmp(versionToGet,installedVersion.Version)
  disp(['EasySpin version ' versionToGet ' is already installed.']);
  return
end

% The new version is installed next to the folder of the current one
installationPath = fileparts(oldPath);

% Don't unzip over the current installation, e.g. if its folder was renamed
if strcmpi(fullfile(installationPath,['easyspin-' versionToGet]),oldPath)
  error('EasySpin %s is installed in %s, which is the folder needed for version %s. Please rename this folder, update the MATLAB search paths, and try again.',installedVersion.Version,oldPath,versionToGet);
end

% Before downloading, check if the previous installation is in a write
% protected directory
fileName = join([installationPath "easyspininstalltest.txt"],filesep);
[fid,errmsg] = fopen(fileName, 'w');
if ~isempty(errmsg) 
  error(['The EasySpin installation directory (' installationPath ') appears to be write protected. Please move EasySpin to a different directory and retry update or manually install the new EasySpin version.']);
else
  fclose(fid);
  delete(fileName);
end

disp(['Downloading EasySpin version (' versionToGet ')']);
zipName = ['easyspin-' versionToGet '.zip'];

% set time out to 60 seconds
options = weboptions('Timeout',60);

% download from easyspin.org to the temporary folder
try
  zipFile = websave(fullfile(tempdir,zipName),['https://easyspin.org/easyspin/' zipName],options);
catch ME
  if contains(ME.identifier,'HTTP404')
    error('The file %s was not found on easyspin.org.',zipName);
  else
    error('Could not download %s from easyspin.org. Please check your internet connection and try again.\n%s',zipName,ME.message);
  end
end

disp('Installing...');
  
% unzip to destination
Destination = [installationPath filesep];
unzip(zipFile,Destination);

% remove downloaded zip
delete(zipFile);

% ---------------------------------------------------------------
% Add to Path and clean up
newESPath = [Destination 'easyspin-' versionToGet filesep 'easyspin' filesep];

if exist(newESPath,'dir')
  addpath(newESPath);
  savepath
  msg = ['EasySpin was successfully installed to' newline newESPath newline 'and added to the MATLAB search paths.' newline];
  if installedVersion.Version(1)=='$'
    % source checkout: don't suggest deleting it
    msg = [msg 'Please remove your EasySpin source folder (' oldPath ') from the MATLAB search paths.'];
  else
    msg = [msg 'For optimal performance, you should remove the old EasySpin installation (' oldPath ') from the MATLAB search paths and delete the folder from your system.'];
  end
  disp(msg);
else
  errMsg = ['EasySpin was successfully downloaded to' newline newESPath newline];
  errMsg = [errMsg 'But adding it to the path failed. Please do so manually.'];
  error(errMsg);
end

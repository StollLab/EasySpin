% easyspinversioncheck  Checks online for a new version
%
% Possible calls:
%
%   easyspinversioncheck
%   easyspinversioncheck(InstallInfo)
%   easyspinversioncheck(InstallInfo,Opt)
%
%   [UpdateAvailable,OnlineVersion] = easyspinversioncheck
%   [UpdateAvailable,OnlineVersion] = easyspinversioncheck(InstallInfo)
%   [UpdateAvailable,OnlineVersion] = easyspinversioncheck(InstallInfo,Opt)
%
% Input:
%   InstallInfo             structure with information about the installation,
%                           as returned by InstallInfo = easyspin('info')
%         .ReleaseChannel   release channel of the installation
%         .Version          EasySpin version
%   Opt                     structure with options
%         .Silent           true/false; if true, suppress messages
%         .Channel          release channel to look up instead of the installed
%                           one, e.g. 'stable'; the installed version is then
%                           ignored, and UpdateAvailable is true if the
%                           channel is found
%
% Output:
%   UpdateAvailable         true if an update is available, false otherwise
%   OnlineVersion           newest version available online for the release
%                           channel, e.g. '6.0.15'; empty if it could not be
%                           determined

function varargout = easyspinversioncheck(VersionInfo, Opt)

messages = true;
testing = false;

if nargin == 2
  if isfield(Opt,'Silent') && Opt.Silent
    messages = false;
  end
  if isfield(Opt,'Test') && Opt.Test
    testing = true;
  end
end

% Output for all cases where no update can be determined
if nargout > 0
  varargout = {false []};
end

% Process info of installed version
%--------------------------------------------------------------
if nargin == 0
  % get version if called without input argument
  VersionInfo = easyspin_info;
end

if nargin == 2 && isfield(Opt,'Channel')
  ReleaseChannel = Opt.Channel;
  installedVersion =  '0.0.0';
else
  ReleaseChannel   =  VersionInfo.ReleaseChannel;
  installedVersion =  VersionInfo.Version;
end

% stop looking for an update if EasySpin is on source control
if strcmp(ReleaseChannel,'$ReleaseChannel$')
  msg = 'Your EasySpin installation appears to be on version control. Use your source control tool to check for a newer version.';
  if messages; disp(msg); end
  return
end

matchVersioning = '(\d+).(\d+).(\d+)-?([a-z]+)?.?(\d+)?';

VersionInfo = regexp(installedVersion,matchVersioning,'tokens');

if isempty(VersionInfo)
  error('Error determining currently installed EasySpin version.')
else
  VersionInfo = VersionInfo{:};
end

installedVersion = convertVersionNumber(VersionInfo);

% Get online versions and put them into a structure
%--------------------------------------------------------------
msg = 'Checking for a new version...';
if messages, disp(msg); end

if testing
  versionsText = fileread('./data/versions.txt');
else
  try
    options = weboptions('ContentType','text','Timeout',10);
    versionsText = webread('https://easyspin.org/versions.txt',options);
  catch
    versionsText = '';
  end
end

expression = ['([a-z]+):' matchVersioning];
onlineVersions = struct;
versionsLines = splitlines(versionsText);
for k = 1:numel(versionsLines)
  V = regexp(versionsLines{k},expression,'tokens');
  if ~isempty(V)
    V = V{:};
    [onlineVersions.(V{1}).Numeric, onlineVersions.(V{1}).String] = convertVersionNumber(V(2:end));
  end
end

% No versions are found if offline, if easyspin.org is down, or if a network
% login page is returned instead of the file
if isempty(fieldnames(onlineVersions))
  msg = 'Could not get version information from easyspin.org. Please check your internet connection or try again later.';
  if messages; disp(msg); end
  return
end

% Check if the releasechannel of the currently installed version (or the
% requested releasechannel) are tracked on easyspin.org
%----------------------------------------------------------
if ~isfield(onlineVersions,ReleaseChannel)
  msg = ['The release channel "' ReleaseChannel '" does not support automatic updates.'];
  if messages; disp(msg); end
  return
end

% Compare versions if a new version is available
%----------------------------------------------------------
onlineVersion = onlineVersions.(ReleaseChannel).Numeric;

% Subtract local version from online version. Any version numbers of the
% local installation that are larger than the online versions, are
% negative. If online and local version are idential, Diffs is a vector of
% zeros.
Diffs = onlineVersion - installedVersion;

% if both versions arent identical, Diffs contains nonzero elements
if any(Diffs > 0) && any(Diffs < 0)
  % if Diffs contains both negative and positive values (and zeros) their
  % positions must be compared. if the positive value has a lower index 
  % than the negative, a newer version is available to download
  UpdateAvailable = find(Diffs > 0,1) < find(Diffs < 0,1);
elseif any(Diffs > 0) && ~any(Diffs < 0)
  % if Diffs contains only positive values (and zeros), a newer version is
  % available
  UpdateAvailable = true;
elseif ~any(Diffs > 0) && any(Diffs < 0)
  % if Diffs contains only negative values (and zeros), the local version
  % is up to date
  UpdateAvailable = false;
else
  % if both versions are identical, all elements in Diffs are zero
  UpdateAvailable = false;
end

if UpdateAvailable
  msg = ['A new EasySpin version (' onlineVersions.(ReleaseChannel).String ') is available online.' newline];
  msg = [msg 'Type and run "easyspinupdate" to update.'];
else
  msg = 'You are using the most recent version of EasySpin.';
end
if messages; disp(msg); end

if nargout > 0
  varargout = {UpdateAvailable onlineVersions.(ReleaseChannel).String};
end

function [VersionArray, VersionString] = convertVersionNumber(VersionInfo)
% Translates the cell array, obtained from regexp, to a numeric value
% that encodes the EasySpin version
% This version number, as well as the semantic version number in string
% form is returned

VersionString = join(VersionInfo(1:3),'.');

if isempty(VersionInfo{4})
  VersionInfo{4} = '5';
else
  VersionString = join({VersionString{:} VersionInfo{4}},'-');
  switch VersionInfo{4}
    case 'dev'
      VersionInfo{4} = '0';
    case 'alpha'
      VersionInfo{4} = '1';
    case 'beta'
      VersionInfo{4} = '2';
  end
end

if isempty(VersionInfo{5})
  VersionInfo{5} = '0';
else
  VersionString = join({VersionString{:} VersionInfo{5}},'.');
end

VersionArray = cellfun(@str2double,VersionInfo);

VersionString = VersionString{1};


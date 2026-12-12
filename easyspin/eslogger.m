% eslogger   Set or get the EasySpin log level
%
%   eslogger(level)        % set log level
%   level = eslogger       % get log level
%
%   Sets the log level for subsequent EasySpin function calls. The setting
%   persists between calls. The log level can be given as a number or as
%   a name:
%
%     0  'off'     no messages
%     1  'info'    normal messages
%     2  'detail'  detailed messages
%     3  'debug'   debug messages
%     4  'trace'   very detailed debug messages
%
%   Examples:
%     eslogger(2)       % set log level to 2
%     eslogger detail   % same, using the level name
%     eslogger('off')   % switch off log messages
%     level = eslogger  % returns the current log level
%
%   Individual functions can still override the log level for a single
%   call with Opt.Verbosity, which accepts the same numbers and names.

function level = eslogger(newLevel)

if nargin==0
  level = logmsg;
else
  logmsg(loglevel(newLevel));
  level = logmsg;
end

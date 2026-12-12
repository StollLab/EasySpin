% logmsg    EasySpin logging function
%
%   logmsg(logLevel)             % set log level
%   logLevel = logmsg            % get log level
%
%   logmsg(msgLevel,varargin)    % log message
%
%   Prints log messages to the command window if the log level of the message
%   is lower or equal to the set log level. varargin is passed on to fprintf.
%
%   Log levels:
%     0  (off) no messages
%     1  (info) normal messages
%     2  (detail) detailed messages
%     3  (debug) debug messages
%     4  (trace) very detailed debug messages

function varargout = logmsg(varargin)

% Store log level in persistent variable
persistent logLevel
if isempty(logLevel)
  logLevel = 0;  % default
end

% Get log level
if nargin==0
  varargout = {logLevel};
  return
end

% Set log level (number or name, e.g. from Opt.Verbosity)
if nargin==1
  logLevel = loglevel(varargin{1});
  return
end

msgLevel = loglevel(varargin{1});

% Don't display if message level is above loglevel
if msgLevel>logLevel
  return
end

% Print message
printMessage(varargin{2:end});

end

%===============================================================================
% Print log message
function printMessage(varargin)
fprintf(varargin{:});
fprintf('\n');

end

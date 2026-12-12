% loglevel   Convert a log level specification to a number
%
%   level = loglevel(spec)
%
%   Converts a log level given either as a number (0 to 4) or as a name
%   ('off', 'info', 'detail', 'debug', 'trace') to the corresponding
%   number. Names are case-insensitive and can be given as char or string.

function level = loglevel(spec)

names = {'off','info','detail','debug','trace'};

if isnumeric(spec) && isscalar(spec) && any(spec==0:4)
  level = double(spec);
elseif ischar(spec) || (isstring(spec) && isscalar(spec))
  idx = find(strcmpi(strtrim(char(spec)),names),1);
  if isempty(idx)
    error('Log level name must be ''off'', ''info'', ''detail'', ''debug'' or ''trace''.');
  end
  level = idx - 1;
else
  error('Log level must be 0, 1, 2, 3, 4 or ''off'', ''info'', ''detail'', ''debug'', ''trace''.');
end

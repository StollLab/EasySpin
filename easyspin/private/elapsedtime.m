% elapsedtime   Format a run time for log messages
%
%   str = elapsedtime(t)
%
% Input:
%   t     time, in seconds (e.g. from toc)
% Output:
%   str   hours, minutes and seconds, such as '0.250s', '2m5.000s', '1h2m5.000s'

function str = elapsedtime(t)

% Round before splitting, to prevent outputs such as 1m60.000s
t = round(t,3);

hours = floor(t/3600);
minutes = floor(rem(t,3600)/60);
seconds = rem(t,60);

if hours>0
  str = sprintf('%dh%dm%0.3fs',hours,minutes,seconds);
elseif minutes>0
  str = sprintf('%dm%0.3fs',minutes,seconds);
else
  str = sprintf('%0.3fs',seconds);
end

end

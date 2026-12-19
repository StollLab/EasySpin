% clight  Speed of light 
% 
%   c = clight
%   [c,sigma] = clight
%
%   Returns the vacuum speed of light in SI units, m s^-1.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [c,sigma] = clight

% 2022 CODATA value

c = 299792458; % exact, by definition of the SI
sigma = 0;

end

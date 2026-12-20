% hbar  Reduced Planck constant, Planck constant over 2 pi
%
%   value = hbar
%   [value,sigma] = hbar
%
%   Returns the reduced Planck constant, h/(2*pi), in SI units, J s.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [value,sigma] = hbar

% 2022 CODATA value
 
value = planck/2/pi; % exact, as of 2019 SI redefinition
sigma = 0;

end

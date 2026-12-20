% echarge  Elementary charge 
%
%   e = echarge
%   [e,sigma] = echarge
%
%   Returns the (positive) elementary charge in SI units, C.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [e,sigma] = echarge

% 2022 CODATA value
 
e = 1.602176634e-19; % exact, as of 2019 SI redefinition
sigma = 0;

end

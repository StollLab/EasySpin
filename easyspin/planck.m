% planck  Planck constant 
%
%   h = planck
%   [h,sigma] = planck
%
%   Returns the Planck constant in SI units (J s = J Hz^-1).
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [h,sigma] = planck

% 2022 CODATA value

h = 6.62607015e-34; % exact, as of 2019 SI redefinition
sigma = 0;

end

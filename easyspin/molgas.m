% molgas  Molar gas constant
%
%   R = molgas
%   [R,sigma] = molgas
%
%   Returns the molar gas constant in SI units, J mol^-1 K^-1.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [R,sigma] = molgas

% 2022 CODATA value

R = avogadro*boltzm; % exact, as of 2019 SI redefinition
sigma = 0;

end

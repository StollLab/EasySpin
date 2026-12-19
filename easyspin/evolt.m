% evolt  Electron volt (unit of energy)
%
%   eV = evolt
%   [eV,sigma] = evolt
%
%   Returns the electron volt, a conventional unit of energy,
%   in SI units, J.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [eV,sigma] = evolt

% 2022 CODATA value
 
eV = echarge; % exact, as of 2019 SI redefinition
sigma = 0;

end

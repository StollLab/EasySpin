% boltzm  Boltzmann constant 
%
%   kB = boltzm
%   [kB,sigma] = boltzm
%
%   Returns the Boltzmann constant in SI units, J K^-1.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [kB,sigma] = boltzm

% 2022 CODATA value

kB = 1.380649e-23; % exact, as of 2019 SI redefinition
sigma = 0;

end

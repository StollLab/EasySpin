% faraday  Faraday constant 
%
%   F = faraday
%   [F,sigma] = faraday
%
%   Returns the Faraday constant in SI units, C mol^-1.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [F,sigma] = faraday

% 2022 CODATA value
  
F = evolt*avogadro; % exact, as of 2019 SI redefinition
sigma = 0;

end

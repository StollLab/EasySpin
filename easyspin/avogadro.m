% avogadro  Avogadro constant
%
%   NA = avogadro
%   [NA,sigma] = avogadro
%
%   Returns the Avogadro constant in mol^-1.
%   sigma is the standard uncertainty, which is zero since the value is exact.

function [NA,sigma] = avogadro

% 2022 CODATA value

NA =   6.02214076e23; % exact, as of 2019 SI redefinition
sigma = 0;

end

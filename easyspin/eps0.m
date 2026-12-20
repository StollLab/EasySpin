% eps0  Electric constant, vacuum permittivity
%
%   e = eps0
%   [e,sigma] = eps0
%
%   Returns the electric constant (also known as vacuum
%   permittivity) in SI units, F m^-1 = C^2 N^-1 m^-2.
%   sigma is the standard uncertainty.

function [e,sigma] = eps0

% 2022 CODATA value

e =     8.8541878188e-12;
sigma = 0.0000000014e-12;

end

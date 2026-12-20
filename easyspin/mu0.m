% mu0  Magnetic constant, vacuum permeability
%
%   m = mu0
%   [m,sigma] = mu0
%
%   Returns the magnetic constant (also known as vacuum
%   permeability) in SI units (N A^-2 = T^2 m^3 J^-1).
%   sigma is the standard uncertainty.

function [m,sigma] = mu0

% 2022 CODATA value

m =     1.25663706127e-6;
sigma = 0.00000000020e-6;

end

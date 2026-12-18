% gammae  Electron gyromagnetic ratio
%
%   value = gammae
%   [value,sigma] = gammae
%
%   Returns the value of the gyromagnetic ratio of the electron, in SI
%   units, rad s^-1 T^-1. The value is negative, since the magnetic moment
%   of the electron is antiparallel to its spin.
%   sigma is the standard uncertainty.

function [value,sigma] = gammae

% 2022 CODATA value (a magnitude), with negative sign added

value = -1.76085962784e11;
sigma =  0.00000000055e11;

end

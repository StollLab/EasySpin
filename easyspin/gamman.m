% gamman  Nuclear gyromagnetic ratio
%
%   value = gamman(Iso)
%
%   Returns the value of the gyromagnetic ratio for the nuclear isotopes listed
%   in Iso, in SI units (rad s^-1 T^-1).
%
%   Example:
%     g1H = gamman('1H')

function value = gamman(Iso)

if nargin==0, help(mfilename); return; end

value = nmagn*nucgval(Iso)/hbar;

end

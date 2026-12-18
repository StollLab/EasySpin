% gfree  Free electron g factor 
%
%   g = gfree
%   [g,sigma] = gfree
%
%   Returns the g factor of the free electron, as a positive number.
%   sigma is the standard uncertainty.

function [g,sigma] = gfree

% 2022 CODATA value, with sign flipped (CODATA lists g_e as negative)

g =     2.00231930436092;
sigma = 0.00000000000036;

end

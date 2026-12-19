% timeevenstate  Time-even part of a non-equilibrium state
%
%   [Sys,wasTimeEven] = timeevenstate(Sys)
%
%   Replaces the state in Sys.initState by its time-even part, i.e. the part that
%   does not change under time reversal. The remaining part changes sign. It
%   contains, for example, a net polarization of the spins along a molecular axis.
%
%   Input:
%     Sys          spin system processed by validatespinsys
%
%   Output:
%     Sys          spin system with time-even state; unchanged if the state is
%                  already time-even, or if there is none
%     wasTimeEven  true if the state in the input is time-even
%
%   Reversing the magnetic field has the same effect on the spectrum as time
%   reversal of the state. The time-even part therefore gives the average
%   spectrum of two opposite field directions. This is only valid for
%   intensities that are linear in the state.
%
%   States with coherences between zero-field eigenstates are returned
%   unchanged, with wasTimeEven = false, since the phases of these eigenstates
%   are arbitrary.

function [Sys,wasTimeEven] = timeevenstate(Sys)

wasTimeEven = true;
if isempty(Sys.initState), return; end

[rho,basis] = Sys.initState{:};
switch basis
  case 'eigen'
    % Time reversal maps the eigenstates for a magnetic field onto the ones for the
    % opposite field, so the populations remain the same. Coherences are not considered.
    return
  case 'zerofield'
    % The Hamiltonian at zero field is time-even, and so are the populations of its
    % eigenstates (degenerate ones must have equal populations, see initstate).
    wasTimeEven = isvector(rho) || isdiag(rho);
    return
end

rho = full(rho);
if isvector(rho), rho = diag(rho); end

% Time reversal operator: Y*K, with Y = exp(-i*pi*Jy) and complex conjugation K
spins = Sys.S;
if length(rho)~=prod(2*spins+1), spins = Sys.Spins; end  % state of all spins
Jy = 0;
for iSpin = 1:numel(spins)
  Jy = Jy + full(sop(spins,[iSpin,2]));
end
Y = expm(-1i*pi*Jy);
reversedRho = Y*conj(rho)*Y';

wasTimeEven = norm(reversedRho-rho,'fro') <= 1e-10*norm(rho,'fro');
if ~wasTimeEven
  Sys.initState = {(rho+reversedRho)/2,'uncoupled'};
end

end

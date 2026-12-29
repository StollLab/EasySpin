% sf_dettimestep  Default detection time step of saffron
%
%   dt = sf_dettimestep(Program,Exp)
%
%   Transients are given in the detection frame, which rotates at DetFreq.
%   Spins excited by a pulse of frequency nu oscillate there at about
%   nu - DetFreq. The default step is a quarter of the shortest of these
%   periods, but at most 1 ns, which samples frequencies up to 500 MHz
%   (resonance offsets and nuclear frequencies). It depends neither on the
%   spin system nor on the simulation method, so the time axis is the same
%   for both engines and does not change during a fit.
%
%   Input:
%     Program   pulse program, from sf_pulseprogram; uses Pulses, isRF
%     Exp       experiment, with fields
%       mwFreq    microwave carrier frequency (GHz), optional; without it,
%                 pulse frequencies are absolute
%       DetFreq   detection frame frequency (GHz), optional, default
%                 mwFreq, or 0 without mwFreq (as in sf_propagationsetup)
%
%   Output:
%     dt        detection time step (µs)

function dt = sf_dettimestep(Program,Exp)

mwFreq = 0;
if isfield(Exp,'mwFreq'), mwFreq = Exp.mwFreq; end
detFreq = mwFreq;
if isfield(Exp,'DetFreq') && ~isempty(Exp.DetFreq), detFreq = Exp.DetFreq; end

% Carrier and microwave pulse frequencies in the detection frame
pulseFreqs = cellfun(@(P)P.Frequency(:).'/1e3,Program.Pulses(~Program.isRF),'UniformOutput',false);
pulseFreqs = [pulseFreqs{:}];  % MHz -> GHz
if isempty(pulseFreqs), pulseFreqs = 0; end  % no microwave pulses
maxFreq = max(abs(mwFreq + pulseFreqs - detFreq));  % GHz

dt = min(1e-3,1/(4*maxFreq*1e3));  % µs

end

% sf_simframe  Simulation frame and integration time step of saffron
%
%   [frameShift,NyquistTime,intTimeStep] = sf_simframe(Program,mwFreq,SimFreq)
%
%   The full-space engine simulates in a frame that rotates 2 to 3 GHz
%   slower than the lowest microwave frequency (lab frame if this is
%   negative). The integration time step is set by the highest microwave
%   frequency in this frame.
%
%   Input:
%     Program      pulse program, from sf_pulseprogram; uses Pulses, isRF
%     mwFreq       microwave carrier frequency (GHz), 0 without carrier
%     SimFreq      frequency (GHz) of the simulation frame (Opt.SimFreq),
%                  empty for the default
%
%   Output:
%     frameShift   frequency of the simulation frame (GHz)
%     NyquistTime  longest time step (µs) that samples the highest
%                  frequency, Inf if it is zero
%     intTimeStep  default integration time step (µs), 1/50 of NyquistTime

function [frameShift,NyquistTime,intTimeStep] = sf_simframe(Program,mwFreq,SimFreq)

% Frequencies of the microwave pulses in the lab frame (RF pulses don't
% determine the frame)
pulseFreqs = cellfun(@(P)P.Frequency(:).'/1e3,Program.Pulses(~Program.isRF),'UniformOutput',false);
labFreqs = mwFreq + [pulseFreqs{:}];  % GHz
if isempty(labFreqs), labFreqs = mwFreq; end  % no microwave pulses

if ~isempty(SimFreq)
  frameShift = SimFreq;
else
  % At least 2 GHz below the lowest frequency. Only shift down, not up: if
  % there are lab-frame frequencies below 2 GHz, simulate in the lab frame.
  frameShift = max(floor(min(labFreqs)-2),0);
end

maxFreq = max(abs(labFreqs-frameShift));  % GHz; pulses can be below the simulation frame
NyquistTime = 1/(2*maxFreq*1e3);  % µs
intTimeStep = round(NyquistTime/50,2,'significant');

end

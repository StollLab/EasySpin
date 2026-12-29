% sf_mwwaveform  Waveform of a finite microwave pulse
%
%   [t,nu1,ringing] = sf_mwwaveform(Pulse,Resonator)
%
%   Computes the complex microwave field nu1(t) that acts on the spins:
%   the pulse shape, including the pulse phase, after the resonator (if
%   any). In a rotating frame, the pulse Hamiltonian is
%   Re(nu1)*Sx + Im(nu1)*Sy (in MHz), with nu1 in that frame.
%
%   Frame of the waveform:
%   - Pulses defined by their parameters: the frame rotating at the
%     microwave carrier (Exp.mwFreq), so a pulse with the frequency offset f
%     (Pulse.Frequency) rotates as exp(2i*pi*f*t), t from the start of the
%     pulse. Without a carrier, Pulse.Frequency is absolute, and the frame
%     is the lab frame.
%   - User-defined waveforms (Pulse.IQ): as given, i.e. in the lab frame,
%     upconverted with the carrier.
%
%   Input:
%     Pulse      pulse parameters, see pulse(), including TimeStep (µs); or
%                a user-defined waveform IQ (MHz) with its time axis t (µs),
%                both in cell arrays, of which the first element is used,
%                and Phase (radians)
%     Resonator  arguments of resonator() after the waveform, cell array;
%                empty without resonator
%
%   Output:
%     t          time axis (µs), starting at 0 for pulses defined by their
%                parameters
%     nu1        waveform (MHz), complex row vector
%     ringing    duration (µs) by which the resonator lengthens the pulse,
%                empty without resonator

function [t,nu1,ringing] = sf_mwwaveform(Pulse,Resonator)

if isfield(Pulse,'IQ')
  t = Pulse.t{1};
  nu1 = exp(1i*Pulse.Phase)*Pulse.IQ{1}(:).';
else
  [t,nu1] = pulse(Pulse);
end

ringing = [];
if ~isempty(Resonator)
  tEnd = t(end);
  [t,nu1] = resonator(t,nu1,Resonator{:});
  ringing = t(end) - tEnd;
end

end

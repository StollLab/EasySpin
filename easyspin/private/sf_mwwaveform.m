% sf_mwwaveform  Waveform of a finite microwave pulse
%
%   [t,nu1,ringing] = sf_mwwaveform(Pulse,mwFreq,Resonator)
%
%   Computes the complex microwave field nu1(t) that acts on the spins:
%   the pulse shape, including the pulse phase, after the resonator (if
%   any). It is given in the frame rotating at the microwave carrier, in
%   which the pulse Hamiltonian is Re(nu1)*Sx + Im(nu1)*Sy (in MHz). A pulse
%   with the frequency offset f (Pulse.Frequency) rotates as
%   exp(2i*pi*f*t), t from the start of the pulse. Without a carrier, this
%   is the lab frame, and Pulse.Frequency is absolute.
%
%   Input:
%     Pulse      pulse parameters, see pulse(), including TimeStep (µs); or
%                a user-defined waveform IQ (MHz) in the lab frame, i.e.
%                including the carrier, with its time axis t (µs), both in
%                cell arrays, of which the first element is used, and Phase
%                (radians)
%     mwFreq     microwave carrier frequency (GHz), 0 without a carrier
%     Resonator  arguments of resonator() after mwFreq, cell array; empty
%                without resonator
%
%   Output:
%     t          time axis (µs), from the start of the pulse
%     nu1        waveform (MHz), complex row vector
%     ringing    duration (µs) by which the resonator lengthens the pulse,
%                empty without resonator

function [t,nu1,ringing] = sf_mwwaveform(Pulse,mwFreq,Resonator)

if isfield(Pulse,'IQ')
  t = Pulse.t{1}(:).';
  nu1 = exp(1i*Pulse.Phase)*Pulse.IQ{1}(:).';
  if numel(t)~=numel(nu1)
    error('A user-defined waveform (Pulse.IQ) and its time axis (Pulse.t) must have equal lengths.');
  end
  nu1 = nu1.*exp(-2i*pi*mwFreq*1e3*t);  % lab frame -> frame of the carrier
  t = t - t(1);  % time from the start of the pulse
else
  [t,nu1] = pulse(Pulse);
end

ringing = [];
if ~isempty(Resonator)
  tEnd = t(end);
  [t,nu1] = resonator(t,nu1,mwFreq,Resonator{:});
  ringing = t(end) - tEnd;
end

end

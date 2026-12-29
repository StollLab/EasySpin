function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Chirp echo with T1 and T2 relaxation in Liouville space, for an electron
% spin coupled to a spin-1 nucleus, powder. Axial g gives a small
% orientational grid.

Sys.S = 1/2;
Sys.g = [2.0076 2.0076 2.0023];
Sys.A = [11.5 11.5 95];
Sys.Nucs = '14N';
Sys.lwpp = 10;
Sys.T1 = 2;
Sys.T2 = 0.5;

Exp.Field = 1240; % run the experiment at Q band
Exp.mwFreq = 34.78;

Chirp90.Type = 'quartersin/linear';
Chirp90.trise = 0.030;
Chirp90.tp = 0.100;
Chirp90.Flip = pi/2;
Chirp90.Frequency = [-300 300]; % excitation band, MHz

Chirp180.Type = 'quartersin/linear';
Chirp180.trise = 0.015;
Chirp180.tp = 0.050;
Chirp180.Flip = pi;
Chirp180.Frequency = [-300 300];

Exp.Sequence = {Chirp90 0.25 Chirp180 0.25};
Exp.DetWindow = [-0.05 0.05] + Chirp180.tp;
Exp.DetTimeStep = 8e-5;  % µs
Exp.DetPhase = 0;

Opt.GridSize = 7;
Opt.Method = 'fullspace';

[x, y] = saffron(Sys,Exp,Opt);

data.x = x;
data.y = y;

if (opt.Display)
  if ~isempty(olddata)
    p1 = subplot(3,1,[1 2]);
    plot(x,real(y),x,real(olddata.y));
    axis tight
    legend('new','old');
    title(mfilename);
    p2 = subplot(3,1,3);
    plot(x,real(olddata.y-y));
    axis tight
    xlabel('time (µs)');
    title('old - new')
    linkaxes([p1,p2],'x')
  end
end

if ~isempty(olddata)
  ok = areequal(y,olddata.y,1e-3,'abs');
else
  ok = [];
end


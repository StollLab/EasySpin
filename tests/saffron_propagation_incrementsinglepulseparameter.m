function ok = test() %#ok<FNDEF>

% Sweep of one element of a pulse parameter with two values (order n(2) of a
% sech pulse), Sz detected over the whole sequence, against single
% simulations of each value

% System ------------------------
Sys.S = 1/2;

% Experiment -------------------
HS.Type = 'sech/uniformQ';
HS.beta = 10;
HS.n = [10 10];
HS.tp = 0.2;
HS.Frequency = 1000* [-0.1 0.1];

HS1 = HS;
HS1.Flip = pi/2;

HS2 = HS;
HS2.Flip = pi;


orders = {[10 10] [10 7] [10 4]};
Exp.mwFreq = 33.5;
Exp.Field = mhz2mt(33500);  % mT, resonance field for g = gfree
Exp.MolFrame = [0 0 0];  % single orientation
Exp.DetWindow = 'sequence';

% Options ---------------------------
Exp.DetOperator = {'z1'};
% simulation frame at the microwave frequency: long time steps
Opt.SimFreq = 33.5;



% Sweep and single simulations --------
HS1.n = orders;
Exp.Sequence = {HS1 0.5 HS2};
[~, signal] = saffron(Sys,Exp,Opt);
for k = 1:3
  HS1.n = orders{k};
  Exp.Sequence = {HS1 0.5 HS2};
  signal1 = saffron(Sys,Exp,Opt);
  ok(k) = areequal(signal(k,:),reshape(signal1,1,[]),1e-4,'abs'); %#ok<AGROW>
end



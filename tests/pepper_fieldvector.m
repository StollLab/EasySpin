function ok = test() %#ok<FNDEF>

% A field or frequency axis vector in Exp.Field/Exp.mwFreq: an evenly
% spaced one gives the same spectrum as the corresponding range and number
% of points, an unevenly spaced one gives the analytical line shape at its
% values, and a decreasing one gives the reversed spectrum

Sys = struct('g',[2 2.1 2.2],'lw',1);

% Field sweep, evenly spaced column vector as returned by eprload
Exp = struct('mwFreq',9.5,'Field',[300 350],'nPoints',301);
[x0,y0] = pepper(Sys,Exp);
Exp = struct('mwFreq',9.5,'Field',x0.');
[x1,y1] = pepper(Sys,Exp);
ok(1) = areequal(x0,x1,1e-12,'rel') && areequal(y0,y1,1e-10,'rel');

% Frequency sweep
Sys.lw = 20;  % MHz
Exp = struct('Field',330,'mwFreq',[9 10],'nPoints',201);
[x0,y0] = pepper(Sys,Exp);
Exp = struct('Field',330,'mwFreq',x0);
[x1,y1] = pepper(Sys,Exp);
ok(2) = areequal(x0,x1,1e-12,'rel') && areequal(y0,y1,1e-10,'rel');

% Unevenly spaced field axis (step varies randomly by up to 40%, as for
% measured fields), isotropic Gaussian line, absorption and first harmonic
rng(1);
mwFreq = 9.5;  % GHz
g = 2;
fwhm = 1;  % mT
B0 = planck*mwFreq*1e9/(g*bmagn)*1e3;  % mT
steps = 1 + 0.4*(2*rand(1,599)-1);
B = cumsum([0 steps]);
B = B0 - 5 + 10*B/B(end);
Sys = struct('g',g,'lw',[fwhm 0]);
for h = 0:1
  Exp = struct('mwFreq',mwFreq,'Field',B,'Harmonic',h);
  [x,y] = pepper(Sys,Exp);
  yref = gaussian(B,B0,fwhm,h);
  yref = yref(:).';
  yref = yref*(yref*y.')/(yref*yref.');  % same scaling as y
  ok(3+h) = isequal(x,B) && areequal(y,yref,1e-3,'rel');
end

% Decreasing field axis
Exp = struct('mwFreq',mwFreq,'Field',B,'Harmonic',1);
[~,y1] = pepper(Sys,Exp);
Exp.Field = fliplr(B);
[x2,y2] = pepper(Sys,Exp);
ok(5) = isequal(x2,fliplr(B)) && areequal(y2,fliplr(y1),1e-12,'rel');

end

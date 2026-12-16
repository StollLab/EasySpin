function ok = test() %#ok<FNDEF>

% A vector of axis values for the swept quantity is converted to the range
% [min max] and an evenly spaced simulation grid (Exp.nPoints), and is
% returned as a row

cwAxes = {'Field','mwFreq'};

% Field sweep, evenly spaced column vector as returned by eprload: the
% simulation grid is the vector itself
B = linspace(300,400,201).';
Exp = struct('mwFreq',9.5,'Field',B);
[ax,R,Exp,x] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(1) = strcmp(ax,'Field') && isequal(R,[300 400]) && ...
  isequal(Exp.Field,[300 400]) && Exp.nPoints==201 && isequal(x,B.');

% Frequency sweep, row vector, with matching Exp.nPoints
Exp = struct('Field',340,'mwFreq',linspace(9,10,51),'nPoints',51);
[ax,R,Exp] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(2) = strcmp(ax,'mwFreq') && isequal(R,[9 10]) && Exp.nPoints==51;

% ENDOR rf sweep
Exp = struct('Field',340,'rfFreq',1:0.5:30);
[ax,R,Exp] = runprivate('p_sweepaxis',Exp,{'rfFreq'},true);
ok(3) = strcmp(ax,'rfFreq') && isequal(R,[1 30]) && Exp.nPoints==59;

% Field axis across zero
Exp = struct('mwFreq',9.5,'Field',-400:2:400);
[~,R,Exp] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(4) = isequal(R,[-400 400]) && Exp.nPoints==401;

% Unevenly spaced values with a gap: the grid step is the median spacing
B = [300:0.1:310, 320:0.1:330];
Exp = struct('mwFreq',9.5,'Field',B);
[~,R,Exp,x] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(5) = isequal(R,[300 330]) && Exp.nPoints==301 && isequal(x,B);

% Decreasing values
B = 400:-0.5:300;
Exp = struct('mwFreq',9.5,'Field',B);
[~,R,Exp,x] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(6) = isequal(R,[300 400]) && Exp.nPoints==201 && isequal(x,B);

% Mostly closely spaced values: the grid is limited to 10 points per value
Exp = struct('mwFreq',9.5,'Field',[300 300.001 300.002 300.003 400]);
[~,R,Exp] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(7) = isequal(R,[300 400]) && Exp.nPoints==50;

% Ranges are unaffected and do not set Exp.nPoints
Exp = struct('mwFreq',9.5,'Field',[300 400]);
[~,R,Exp,x] = runprivate('p_sweepaxis',Exp,cwAxes,true);
ok(8) = isequal(R,[300 400]) && ~isfield(Exp,'nPoints') && isempty(x);

end

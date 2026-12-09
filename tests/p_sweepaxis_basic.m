function ok = test() %#ok<FNDEF>

% The swept quantity is the one given as a range [min max], or the one not
% given (automatic range)

cwAxes = {'Field','mwFreq'};

Exp = struct('mwFreq',9.5,'Field',[300 400]);
[ax,R] = runprivate('p_sweepaxis',Exp,cwAxes);
ok(1) = strcmp(ax,'Field') && isequal(R,[300 400]);

Exp = struct('Field',340,'mwFreq',[9; 10]);
[ax,R] = runprivate('p_sweepaxis',Exp,cwAxes);
ok(2) = strcmp(ax,'mwFreq') && isequal(R,[9 10]);

Exp = struct('mwFreq',9.5,'Field',[]);
[ax,R] = runprivate('p_sweepaxis',Exp,cwAxes);
ok(3) = strcmp(ax,'Field') && isempty(R);

Exp = struct('Field',0);
[ax,R] = runprivate('p_sweepaxis',Exp,cwAxes);
ok(4) = strcmp(ax,'mwFreq') && isempty(R);

Exp = struct('mwFreq',9.5,'Field',[-400 400]);
[ax,R] = runprivate('p_sweepaxis',Exp,cwAxes);
ok(5) = strcmp(ax,'Field') && isequal(R,[-400 400]);

Exp = struct('Field',350,'mwFreq',9.8,'rfFreq',[1 30]);
[ax,R] = runprivate('p_sweepaxis',Exp,{'rfFreq'});
ok(6) = strcmp(ax,'rfFreq') && isequal(R,[1 30]);

Exp = struct('Field',350);
[ax,R] = runprivate('p_sweepaxis',Exp,{'rfFreq'});
ok(7) = strcmp(ax,'rfFreq') && isempty(R);

end

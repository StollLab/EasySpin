function ok = test() %#ok<FNDEF>

Pulse.Type = 'quartersin/linear';
Pulse.trise = 0.015; % µs
Pulse.tp = 0.1;
Pulse.Flip = pi;
Pulse.Frequency = 1000* [-0.100 0.100];

Exp.Sequence = {Pulse 0.5 Pulse Pulse};
Exp.Field = 1240; 
Exp.TimeStep = 0.0001; % µs

Exp.mwFreq = 33.5;
Exp.DetWindow = 'sequence';

Opt = struct;

% First Test ---------------------------------------

Exp.nPoints = [3 3];
Exp.Dim1 = {'d1', 0.2};
Exp.Dim2 = {'p1.t', 0.2};

[~, Vary1] = runprivate('sf_buildevents',Exp,Opt);

Exp.Dim1 = {'d1', [0 0.2 0.4]};
Exp.Dim2 = {'p1.t', [0 0.2 0.4]};

[~, Vary2] = runprivate('sf_buildevents',Exp,Opt);

% Second Test ---------------------------------------

Exp.Sequence{end} = 0.8;
Exp = rmfield(Exp,'Dim2');
Exp.nPoints = 3;
Exp.Dim1 = {'p2.Position', 0.2};

[~, Vary3] = runprivate('sf_buildevents',Exp,Opt);

Exp.Dim1 = {'p2.Position', [0 0.2 0.4]};

[~, Vary4] = runprivate('sf_buildevents',Exp,Opt);


ok(1) = isequal(Vary1,Vary2);
ok(2) = isequal(Vary3,Vary4);

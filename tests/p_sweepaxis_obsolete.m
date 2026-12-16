function ok = test() %#ok<FNDEF>

% Older sweep range fields (Range, CenterSweep, mwRange, mwCenterSweep) are
% converted to ranges in the new fields, with a warning

cwAxes = {'Field','mwFreq'};

% Exp, Axes, swept quantity, range
Cases = {
  struct('mwFreq',9.5,'Range',[300 400]), cwAxes, 'Field', [300 400]
  struct('mwFreq',9.5,'CenterSweep',[350 100]), cwAxes, 'Field', [300 400]
  struct('mwFreq',9.5,'CenterSweep',[350 100],'Range',[0 1]), cwAxes, 'Field', [300 400]
  struct('mwFreq',9.5,'Range',[-400 400]), cwAxes, 'Field', [-400 400]
  struct('Field',340,'mwRange',[9 10]), cwAxes, 'mwFreq', [9 10]
  struct('Field',340,'mwCenterSweep',[9.5 1]), cwAxes, 'mwFreq', [9 10]
  struct('Field',350,'Range',[1 30]), {'rfFreq'}, 'rfFreq', [1 30]
  struct('Field',340,'Range',[9 10]), {'mwFreq'}, 'mwFreq', [9 10]
  struct('mwFreq',9.5,'Range',[300 400]), {'Field'}, 'Field', [300 400]
  };

warnState = warning('off','EasySpin:SweepRangeFields');
for k = size(Cases,1):-1:1
  lastwarn('');
  [ax,R,Exp] = runprivate('p_sweepaxis',Cases{k,1},Cases{k,2});
  [~,warnId] = lastwarn;
  oldFieldsLeft = any(isfield(Exp,{'Range','CenterSweep','mwRange','mwCenterSweep'}));
  ok(k) = strcmp(ax,Cases{k,3}) && areequal(R,Cases{k,4},1e-12,'abs') && ...
    areequal(Exp.(ax),Cases{k,4},1e-12,'abs') && ~oldFieldsLeft && ...
    strcmp(warnId,'EasySpin:SweepRangeFields');
end

% Empty or NaN older fields are removed without a warning
lastwarn('');
[ax,R,Exp] = runprivate('p_sweepaxis',struct('mwFreq',9.5,'Field',[300 400],'Range',NaN,'CenterSweep',[]),cwAxes);
[~,warnId] = lastwarn;
ok(end+1) = strcmp(ax,'Field') && isequal(R,[300 400]) && ...
  ~any(isfield(Exp,{'Range','CenterSweep'})) && isempty(warnId);

% mwRange is ignored, with a warning, where the mw frequency is not swept
lastwarn('');
[ax,R,Exp] = runprivate('p_sweepaxis',struct('Field',350,'mwRange',[9 10]),{'rfFreq'});
[~,warnId] = lastwarn;
ok(end+1) = strcmp(ax,'rfFreq') && isempty(R) && ~isfield(Exp,'mwRange') && ...
  ~isfield(Exp,'mwFreq') && strcmp(warnId,'EasySpin:SweepRangeFields');
warning(warnState);

% An older field cannot be combined with the new field it maps to
Exps = {
  struct('mwFreq',9.5,'Field',[300 400],'Range',[300 400]), cwAxes
  struct('Field',340,'mwFreq',9.5,'mwRange',[9 10]), cwAxes
  struct('Field',350,'rfFreq',[1 30],'CenterSweep',[15 30]), {'rfFreq'}
  };
for k = 1:size(Exps,1)
  try
    runprivate('p_sweepaxis',Exps{k,1},Exps{k,2});
    ok(end+1) = false; %#ok<AGROW>
  catch
    ok(end+1) = true; %#ok<AGROW>
  end
end

end

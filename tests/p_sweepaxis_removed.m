function ok = test() %#ok<FNDEF>

% Removed sweep range fields give an error that names the replacement

Exps = {
  struct('mwFreq',9.5,'Range',[300 400]), {'Field','mwFreq'}, 'Exp.Range is no longer supported. Use Exp.Field = [min max] (mT).'
  struct('mwFreq',9.5,'CenterSweep',[350 100]), {'Field','mwFreq'}, 'Exp.CenterSweep is no longer supported. Use Exp.Field = [min max] (mT).'
  struct('Field',340,'mwRange',[9 10]), {'Field','mwFreq'}, 'Exp.mwRange is no longer supported. Use Exp.mwFreq = [min max] (GHz).'
  struct('Field',340,'mwCenterSweep',[9.5 1]), {'Field','mwFreq'}, 'Exp.mwCenterSweep is no longer supported. Use Exp.mwFreq = [min max] (GHz).'
  struct('Field',350,'Range',[1 30]), {'rfFreq'}, 'Exp.Range is no longer supported. Use Exp.rfFreq = [min max] (MHz).'
  struct('Field',340,'Range',[9 10]), {'mwFreq'}, 'Exp.Range is no longer supported. Use Exp.mwFreq = [min max] (GHz).'
  struct('Field',350,'mwRange',[9 10]), {'rfFreq'}, 'Exp.mwRange is no longer supported.'
  };

for k = size(Exps,1):-1:1
  try
    runprivate('p_sweepaxis',Exps{k,1},Exps{k,2});
    ok(k) = false;
  catch err
    ok(k) = strcmp(err.message,Exps{k,3});
  end
end

end

function ok = test() %#ok<FNDEF>

% Invalid or inconsistent field, frequency and number-of-points inputs are
% rejected

n = 1024;
cw = {'Field','mwFreq'};
rf = {'rfFreq'};
Exps = {
  struct('nPoints',n), cw, 'one of them as a range'  % neither given
  struct('nPoints',n,'mwFreq',9.5,'Field',340), cw, 'are both single values'
  struct('nPoints',n,'mwFreq',[9 10],'Field',[300 400]), cw, 'Only one of'
  struct('nPoints',n,'Field',[300 400]), cw, 'Exp.mwFreq is missing'
  struct('nPoints',n,'Field',350,'rfFreq',12), rf, 'Exp.rfFreq must be a range'
  struct('nPoints',n,'mwFreq',9.5,'Field',[400 300]), cw, 'min must be smaller than max'
  struct('nPoints',n,'mwFreq',9.5,'Field',[300 Inf]), cw, 'single value or a range'
  struct('nPoints',n,'mwFreq',9.5,'Field',[300 350 400]), cw, 'single value or a range'
  struct('nPoints',n,'mwFreq',9.5,'Field','300'), cw, 'single value or a range'
  struct('nPoints',n,'Field',340,'mwFreq',[-1 10]), cw, 'cannot contain negative values'
  struct('nPoints',n,'mwFreq',-9.5), cw, 'Exp.mwFreq must be positive'
  struct('nPoints',n,'Field',-340), cw, 'Exp.Field cannot be negative'
  struct('nPoints',1,'mwFreq',9.5), cw, 'Problem with Exp.nPoints'
  struct('nPoints',100.5,'mwFreq',9.5), cw, 'Problem with Exp.nPoints'
  struct('nPoints',NaN,'mwFreq',9.5), cw, 'Problem with Exp.nPoints'
  struct('nPoints',n,'mwFreq',9.5,'Mode','parallel'), cw, 'Exp.Mode is no longer supported'
  struct('nPoints',n,'mwFreq',9.5,'Range',{{300,400}}), cw, 'Exp.Range must be a two-element array'
  };

for k = size(Exps,1):-1:1
  try
    runprivate('p_sweepaxis',Exps{k,1},Exps{k,2});
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,Exps{k,3});
  end
end

end

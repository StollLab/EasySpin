function ok = test() %#ok<FNDEF>

% Invalid vectors of axis values are rejected, and vectors are rejected
% altogether unless allowed

cw = {'Field','mwFreq'};
B = linspace(300,400,101);
Exps = {
  struct('mwFreq',9.5,'Field',B), cw, false, 'single value or a range [min max], in mT.'
  struct('mwFreq',9.5,'Field',sin(B)), cw, true, 'strictly increasing or strictly decreasing'
  struct('mwFreq',9.5,'Field',[300 301 301 302]), cw, true, 'strictly increasing or strictly decreasing'
  struct('mwFreq',9.5,'Field',B,'nPoints',1024), cw, true, 'Exp.nPoints is 1024, but Exp.Field has 101 values'
  struct('mwFreq',9.5,'Field',reshape(B(1:100),10,10)), cw, true, 'or a vector of values'
  struct('mwFreq',linspace(9,10,11),'Field',B), cw, true, 'Only one of'
  struct('Field',340,'mwFreq',linspace(-1,10,12)), cw, true, 'cannot contain negative values'
  struct('Field',340,'rfFreq',[1 2 NaN]), {'rfFreq'}, true, 'or a vector of values'
  };

for k = size(Exps,1):-1:1
  try
    runprivate('p_sweepaxis',Exps{k,1},Exps{k,2},Exps{k,3});
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,Exps{k,4});
  end
end

end

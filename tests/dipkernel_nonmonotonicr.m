function ok = test() %#ok<FNDEF>

% A distance vector with repeated values, or one that is not strictly
% increasing or decreasing, must be rejected with an error.

t = linspace(0,2,11);  % us
rList = {[3 3 3],[2 3 3],[1 3 2],[4 2 3]};  % nm

for k = numel(rList):-1:1
  try
    dipkernel(t,rList{k});
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,'strictly increasing or decreasing');
  end
end

end

function ok = test() %#ok<FNDEF>

% Invalid rotational dynamics input is rejected, with a message that names
% the field

Sys = { ...
  struct('tcorr',1e-9,'logtcorr',-9)     % more than one field
  struct('tcorr',1e-9,'Diff',1e8)
  struct('g',2)                          % no field
  struct('tcorr',[])
  struct('tcorr',-1e-9)                  % negative
  struct('Diff',[1 -1]*1e8)
  struct('logtcorr',9)                   % sign forgotten
  struct('logtcorr',[-9 9])
  struct('tcorr',0)                      % infinite rate
  struct('Diff',Inf)
  struct('tcorr',NaN)                    % not a valid number
  struct('logDiff',8+1i)
  struct('tcorr','1e-9')
  struct('Diff',[1 1 1 1]*1e8)           % wrong size
  };
field = {'tcorr','tcorr','tcorr','tcorr','tcorr','Diff','logtcorr',...
  'logtcorr','tcorr','Diff','tcorr','logDiff','tcorr','Diff'};

for k = numel(Sys):-1:1
  try
    runprivate('p_rotdiffusion',Sys{k},true);
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,['Sys.' field{k}]);
  end
end

end

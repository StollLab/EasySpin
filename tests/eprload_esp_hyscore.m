function ok = test() %#ok<FNDEF>

% 2D data from ESP machines must be returned with both axes, also if the lower
% axis limits XXLB and XYLB are missing in the .par file

files = {'inga17MAY3.PAR','inga2ABR01.PAR'};
t = linspace(0,7632,160); % ns

for k = numel(files):-1:1
  [x,y] = eprload(['eprfiles/' files{k}]);
  ok(k) = iscell(x) && numel(x)==2 && isequal(size(y),[160 160]) && ...
    areequal(x{1},t,1e-10,'rel') && areequal(x{2},t,1e-10,'rel');
end

end

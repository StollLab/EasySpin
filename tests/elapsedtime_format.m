function ok = test() %#ok<FNDEF>

% Make sure run times are split correctly into hours, minutes and seconds

t =      [0        0.25     59.9994   59.9996    125        3599.9999    3725.5];
strref = {'0.000s','0.250s','59.999s','1m0.000s','2m5.000s','1h0m0.000s','1h2m5.500s'};

for k = numel(t):-1:1
  ok(k) = strcmp(runprivate('elapsedtime',t(k)),strref{k});
end

end

function ok = test() %#ok<FNDEF>

% Elements without naturally occurring isotopes (here Tc) give a clear error,
% both as first and as later nucleus in the list

ok(1) = errorContains('Tc');
ok(2) = errorContains('1H,Tc');

% A specific isotope of such an element works
iso = isotopologues('99Tc');
ok(3) = isscalar(iso) && iso.weight==1;

end

function ok = errorContains(Nucs)
try
  isotopologues(Nucs);
  ok = false;
catch err
  ok = contains(err.message,'no naturally occurring isotopes') && ...
    contains(err.message,'99Tc');
end
end

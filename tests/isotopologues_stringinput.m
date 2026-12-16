function ok = test() %#ok<FNDEF>

% Nuclear lists given as strings (instead of char arrays) give the same
% isotopologues, including custom isotope mixtures

iso0 = isotopologues('(63,65)Cu,1H',[1 1],{[0.3 0.7],1});
iso = isotopologues("(63,65)Cu,1H",[1 1],{[0.3 0.7],1});
ok(1) = isequal(iso,iso0);

iso0 = isotopologues('Cu,1H');
iso = isotopologues("Cu,1H");
ok(2) = isequal(iso,iso0);

% Custom mixture without abundances gives an error
ok(3) = errorContains('(63,65)Cu');
ok(4) = errorContains("(63,65)Cu");
ok(5) = errorContains("1H, (63,65)Cu");

end

function ok = errorContains(Nucs)
try
  isotopologues(Nucs);
  ok = false;
catch err
  ok = contains(err.message,'abundances must be given');
end
end

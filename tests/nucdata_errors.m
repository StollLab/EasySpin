function ok = test() %#ok<FNDEF>

% Invalid isotopes give errors with helpful messages

ok(1) = errorContains('1H,15Cu','63Cu, 65Cu');   % isotope not in database
ok(2) = errorContains('1H,13Xx','Unknown element ''Xx''');
ok(3) = errorContains('Cu','63Cu, 65Cu');        % mass number missing
ok(4) = errorContains({'1H',14},'string');      % non-string cell entry
ok(5) = errorContains(14,'string');             % numeric input

end

function ok = errorContains(Isotopes,msg)
try
  nucdata(Isotopes);
  ok = false;
catch err
  ok = contains(err.message,msg);
end
end

function ok = test()

% Save and restore the log level around the test
level0 = eslogger;
restore = onCleanup(@() eslogger(level0));

% Set by number, get returns it
eslogger(2);
ok(1) = (eslogger==2);

% Set by name, including command syntax and case-insensitivity
eslogger detail;
ok(2) = (eslogger==2);
eslogger('off');
ok(3) = (eslogger==0);
eslogger('TRACE');
ok(4) = (eslogger==4);
eslogger("info");
ok(5) = (eslogger==1);

% Setting returns the new level
ok(6) = (eslogger(3)==3);

% Invalid levels error
ok(7) = throws(@() eslogger(5));
ok(8) = throws(@() eslogger('verbose'));
ok(9) = (eslogger==3);  % unchanged after failed sets

end

function tf = throws(fcn)
try
  fcn();
  tf = false;
catch
  tf = true;
end
end

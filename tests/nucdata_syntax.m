function ok = test() %#ok<FNDEF>

% Calling syntaxes with one to four outputs give consistent values

Isotopes = '112Sn,2H';
I1 = nucdata(Isotopes);
[I2,gn2] = nucdata(Isotopes);
[I3,gn3,qm3] = nucdata(Isotopes);
[I4,gn4,qm4,ab4] = nucdata(Isotopes);

ok(1) = isequal(I1,I2,I3,I4,[0 1]);
ok(2) = isequal(gn2,gn3,gn4);
ok(3) = isequal(qm3,qm4);
ok(4) = gn4(1)==0 && gn4(2)>0;
ok(5) = isequal(size(ab4),[1 2]) && all(ab4>0 & ab4<1);

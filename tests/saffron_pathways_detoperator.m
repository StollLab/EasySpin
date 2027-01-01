function ok = test() %#ok<FNDEF>

% Coherence pathway selection (Exp.Pathways) with detection operators other
% than S+ (Exp.DetOperator). Pathways must end in an order that the operators
% detect: +1 for S-, 0 for Sz, +1 and -1 for Sx. Since the density matrix is
% Hermitian, the signal of a mirror pathway (all orders reversed) detected with
% S- is the complex conjugate of that of the pathway detected with S+.

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz

p90.Flip = pi/2;
p90.tp = 0.010;  % µs
p90.Phase = 0.3;  % makes the echo complex
p180.Flip = pi;
p180.tp = 0.020;  % µs
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.Sequence = {p90 0.2 p180 0.2};
Exp.DetWindow = [-0.05 0.05];  % µs
Exp.DetPhase = 0;
Exp.MolFrame = [0.3 0.7 0.2];

  function [y,info] = signal(Exp,pathways,operator)
    Exp.Pathways = pathways;
    Exp.DetOperator = operator;
    [~,y,info] = saffron(Sys,Exp);
    y = y(:);
  end

  function threw = throwsError(pathways,operator)
    threw = false;
    try
      signal(Exp,pathways,operator);
    catch err
      threw = contains(err.message,'Exp.Pathways');
    end
  end

thr = 1e-10;
Sm = [0 0 0 0; 0 0 0 0; 1 0 0 0; 0 1 0 0];  % S- for S = 1/2, I = 1/2

% S+ and S-: complex conjugate signals of mirror pathways
[yp,infop] = signal(Exp,'+-','+1');
[ym,infom] = signal(Exp,'-+','-1');
ok(1) = max(abs(imag(yp)))>0.1 && areequal(ym,conj(yp),thr,'abs');
ok(2) = areequal(signal(Exp,'-+',Sm),ym,thr,'abs');

% 'echo' selects the detected one of the mirror pathways, or both
[ymEcho,infoEcho] = signal(Exp,'echo','-1');
ok(3) = areequal(ymEcho,ym,thr,'abs') && strcmp(infoEcho.Pathways,'-+');
ok(4) = strcmp(infop.Pathways,'+-') && strcmp(infom.Pathways,'-+') && ...
  areequal(infop.EchoTimes,infom.EchoTimes,thr,'abs');
[yx,infox] = signal(Exp,'echo','x1');
ok(5) = areequal(yx,2*real(yp),thr,'abs') && isequal(sortrows(infox.Pathways),['+-';'-+']);
ok(6) = areequal(signal(Exp,['+-';'-+'],'x1'),yx,thr,'abs');

% Sz: the pathways that end in the orders 0, +1 and -1 add up to all pathways;
% only those that end in 0 contribute
yz = signal(Exp,'all','z1');
yzSum = signal(Exp,'+0','z1') + signal(Exp,'-0','z1') + signal(Exp,'00','z1');
ok(7) = max(abs(yz))>0.1 && areequal(yzSum,yz,thr,'abs');
ok(8) = areequal(signal(Exp,'c0','z1'),2*real(signal(Exp,'+0','z1')),thr,'abs');

% several operators: one of them has to detect the pathway
y2 = reshape(signal(Exp,['+-';'-+'],{'+1','-1'}),[],2);
ok(9) = areequal(y2,[yp ym],thr,'abs');

% errors: no operator detects the pathway
ok(10) = throwsError('-+','+1') && throwsError('+-','-1') && ...
  throwsError('+-','z1') && throwsError('+0','x1') && throwsError('echo','z1');

% detection during the whole sequence: any final order
ExpS = Exp;
ExpS.DetWindow = 'sequence';
ok(11) = max(abs(signal(ExpS,'+-','z1')))>0.1;

% double-quantum coherence of two electron spins
Sys = struct('S',[1/2 1/2],'g',[2;2.002],'J',20);  % J in MHz
ydq = signal(Exp,'all','+1+2');
ok(12) = max(abs(ydq))>0.01 && areequal(signal(Exp,[NaN -2],'+1+2'),ydq,thr,'abs');

end

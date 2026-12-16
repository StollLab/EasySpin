function ok = test(opt) %#ok<FNDEF>

% MD-HMM with the ISTOs method: for the same random numbers, the spectrum must
% agree with the one from the fast method

rng(1)

% Synthetic MD trajectory: label wobbles around one orientation in each of three
% states
nStates = 3;
nLag = 2;
nFrames = 300;
stateAngles = [0 0 0; 0.5 1.2 0.3; 2 0.6 1];
state = repelem(randi(nStates,1,nFrames/10),10);
for k = nFrames:-1:1
  R(:,:,k) = erot(stateAngles(state(k),:) + 0.2*randn(1,3));
end

MD.dt = 0.5e-9;  % s
MD.tLag = nLag*MD.dt;
MD.FrameTraj = R;
MD.FrameTrajwrtProt = R;
MD.removeGlobal = false;

MD.HMM.nStates = nStates;
MD.HMM.nLag = nLag;
MD.HMM.TransProb = [0.90 0.05 0.05; 0.05 0.85 0.10; 0.05 0.10 0.85];
MD.HMM.eqDistr = [1 1 1]/3;
MD.HMM.viterbiTraj = state(1:nLag:end).';

Sys.g = [2.009 2.006 2.002];
Sys.Nucs = '14N';
Sys.A = unitconvert([6 6 36]/10,'mT->MHz');
Sys.lw = [0 0.1];  % mT

Exp.mwFreq = 9.4;  % GHz
Exp.Field = [328 343];  % mT

Par.Model = 'MD-HMM';
Par.nSteps = 100;
Par.nTraj = 5;
Par.nOrients = 4;

% Without and with averaging over several jump time steps per spin time step
blockLength = [1 2];
for k = 1:2
  Par.dtSpin = blockLength(k)*MD.tLag;
  
  Opt.Method = 'fast';
  rng(1)
  [B,spcFast] = cardamom(Sys,Exp,Par,Opt,MD);
  
  Opt.Method = 'ISTOs';
  rng(1)
  [~,spcISTOs] = cardamom(Sys,Exp,Par,Opt,MD);
  
  ok(k) = areequal(spcISTOs,spcFast,1e-3,'rel');
  
  if opt.Display
    subplot(2,1,k)
    plot(B,spcFast,B,spcISTOs)
    xlabel('B (mT)')
    legend('fast','ISTOs')
  end
end

end

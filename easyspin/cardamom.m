% cardamom  Trajectory-based simulation of CW-EPR spectra.
%
%   cardamom(Sys,Exp,Par)
%   cardamom(Sys,Exp,Par,Opt)
%   cardamom(Sys,Exp,Par,Opt,MD)
%   spc = cardamom(...)
%   [B,spc] = cardamom(...)
%   [B,spc,TDSignal,t] = cardamom(...)
%   
%   Computes a CW-EPR spectrum of an S=1/2 spin label using stochastic or
%   molecular dynamics trajectories.
%   
%   Sys: stucture with spin system's static and dynamical parameters
%     tcorr          double or numeric vector, size = (1,3)
%                    correlation time (in seconds)
%     logtcorr       double or numeric vector, size = (1,3)
%                    log10 of rotational correlation time (in seconds)
%     Diff           double or numeric vector, size = (1,3)
%                    diffusion rate (rad^2 s^-1)
%     logDiff        double or numeric vector, size = (1,3)
%                    log10 of diffusion rate (rad^2 s^-1)
%
%         All fields can have 1 (isotropic), 2 (axial) or 3 (rhombic) elements.
%         Precedence: logtcorr > tcorr > logDiff > Diff.
%
%     DiffGlobal     double or numeric vector, size = (1,3)
%                    global diffusion rate (s^-1)
%     Potential      defines an orienting potential using one of the following:
%                    a) set of LMKs and lambdas for an expansion in terms of
%                       Wigner functions [L1 M1 K1 lambda1; L2 M2 K2 lambda2]
%                       lambda can be real or complex
%                    b) 3D array defining the potential over a grid, with the
%                       first dimension representing alpha [0,2*pi], the second
%                       beta [0,pi], and the third gamma [0,2*pi]
%                    c) a function handle for a function that takes three
%                       arguments (alpha, beta, and gamma) and returns the value
%                       of the orientational potential for that orientation. The
%                       function should be vectorized, i.e. work with arrays of
%                       alpha, beta, and gamma.
%     TransRates     numeric, size = (nStates,nStates)
%                    transition rate matrix describing inter-state dynamics
%                    for kinetic Monte Carlo simulations
%     TransProb      numeric, size = (nStates,nStates)
%                    transition probability matrix describing inter-state 
%                    dynamics for kinetic Monte Carlo simulations, note
%                    that a time step must be given to use Sys.TransProb
%                    (alternative input to TransRates; ignored if TransRates
%                    is given)
%     Orientations   numeric, size = (3,nStates)
%                    Euler angles for each state's orientation
%     lw             double or numeric vector, size = (1,2)
%                    vector with FWHM residual broadenings (in mT)
%                         1 element:  GaussianFWHM
%                         2 elements: [GaussianFWHM LorentzianFWHM]
%     lwpp           peak-to-peak linewidths (mT), same format as lw
%                    use either lw or lwpp
%
%     At most one nucleus is supported. Equivalent nuclei (Sys.n) and nuclear
%     quadrupole interaction (Sys.Q) are not supported.
%
%   Exp: experimental parameter settings
%     mwFreq         microwave frequency, in GHz
%                      field sweep: mwFreq (single value)
%                      frequency sweep: [min max] or vector of values
%     Field          magnetic field, in mT
%                      field sweep: [min max] or vector of values, omit
%                        for automatic range
%                      frequency sweep: Field (single value)
%     nPoints        number of points
%     Harmonic       detection harmonic: 0, 1, 2 (default: 1 for field sweeps,
%                    0 for frequency sweeps)
%     ModAmp         peak-to-peak modulation amplitude, in mT (field sweeps only)
%     mwPhase        detection phase (0 = absorption, pi/2 = dispersion)
%     Temperature    not supported; must be omitted (or NaN)
%     mwMode='parallel', lightBeam, Ordering, SampleFrame, SampleRotation,
%     MolFrame and CrystalSymmetry are not supported
%
%   Par: structure with simulation parameters
%     Model      model for spin label dynamics
%                'diffusion': Brownian rotation diffusion with given rotational
%                   diffusion tensor and ordering potential
%                'jump': Markovian jumps between a given set of discrete states
%                'MD-direct': use molecular orientations in MD
%                  trajectories directly as input for simulating the
%                  spectrum
%                'MD-HBD': coarse grain the MD trajectories by using 
%                  the Euler angle probability distribution (for 
%                  pseudopotential) from the spin label's orientations 
%                  to perform further stochastic rotational dynamics 
%                  simulations
%                'MD-HMM': coarse grain the MD trajectories by using 
%                  the spin label's side chain dihedral angles to build 
%                  a hidden Markov model model to perform further 
%                  stochastic jump dynamics simulations
%     dtSpatial  spatial dynamics propagation time step (in seconds)
%                (not used for 'MD-direct')
%     dtSpin     spin dynamics propagation time step (in seconds)
%     nSteps     number of time steps per simulation
%     nTraj      number of trajectories
%     OriStart   numeric, size = (3,1), (1,3), or (3,nTraj)
%                Euler angles for starting orientation(s)
%     nOrients   number of lab-to-molecule orientations to loop over
%                (default 100)
%     Orients    (optional) (phi,theta) angles of lab-to-molecule
%                orientations, either a 2-element vector (one orientation,
%                used nOrients times) or a (2,N) array (N orientations,
%                sets nOrients). If not given, the orientations are chosen
%                as points on a spherical spiral grid.
%
%   Opt: simulation options
%     chkCon         if equal to 1, after the first nSteps of the 
%                    trajectories are calculated, both inter- and intra-
%                    trajectory convergence is checked using the Gelman-
%                    Rubin R statistic such that R<1.1, and if this 
%                    condition is not satisfied, then propagation will be 
%                    extended by either a length of time equal to the 
%                    average of tcorr or by 20% more time steps, whichever 
%                    is larger
%     specCon        true or false (default); if true, the number of
%                    orientations is doubled repeatedly until the spectrum
%                    converges. Without Par.Orients, this starts with
%                    nOrients/2 orientations; with Par.Orients, the given
%                    orientations are repeated with new random trajectories
%                    (no effect for 'MD-direct').
%     Verbosity      0: no display, 1: show info
%     Method         string
%                    fast: propagate the density matrix using an 
%                      analytical expression for the matrix exponential in 
%                      the m_S=-1/2 subspace (S=1/2 with up to one nucleus)
%                    ISTOs: propagate the density matrix using
%                      irreducible spherical tensor operators (general, slower)
%     FFTWindow       1: use a Hamming window (default), 0: no window
%     nTrials        number of initialization trials for k-means
%                    clustering; used for the Markov method
%     LagTime        lag time for sliding window processing (only used for
%                    'MD-direct')
%
%   MD: structure with molecular dynamics simulation parameters
%
%     FrameTraj      frame trajectories, size (3,3,nSteps,nTraj)
%     FrameTrajwrtProtein frame trajecoties with respect to protein frame,
%                    size (3,3,nSteps,nTraj)
%     dt             time step (in s) for saving MD trajectory snapshots
%     tLag           time lag (in s) for sampling the MD trajectory to 
%                    determine states and transitions, used for the hidden
%                    Markov model
%     nStates        number of states in the hidden Markov model
%     DiffGlobal     diffusion coefficient for isotropic global rotational
%                    diffusion (s^-1)
%     removeGlobal   integer
%                    1: (default) remove protein global diffusion
%                    0: no removal (e.g. if protein is fixed)
%     LabelName      name of spin label, 'R1' (default) or 'TOAC'
%     HMM            structure, output from 'mdhmm'
%      .TransProb    transition probability matrix
%      .eqDistr      equilibrium distribution vector
%      .mu           center vectors of states
%      .Sigma        covariance matrices of states
%      .viterbiTraj  Viterbi state trajectory (most likely given the dihedrals)
%      .tauRelax     relaxation times of HMM
%      .logLik       log-likelihood of HMM during optimization
%
%   Output:
%     B              magnetic field vector (mT)
%     spc            EPR spectrum
%     TDSignal       FID time-domain signal
%     t              time axis (in s)


function varargout = cardamom(Sys,Exp,Par,Opt,MD)

if nargin==0, help(mfilename); return; end

% Check expiry date
error(eschecker('internal'));

% Check Matlab version
warning(chkmlver);

% Preprocessing
% -------------------------------------------------------------------------
if nargin<3
  error('At least 3 inputs (Sys,Exp,Par) are required.');
end
if nargin>5
  error('At most 5 inputs (Sys,Exp,Par,Opt,MD) are possible.');
end
if nargin<4, Opt = struct; end
if nargin<5, MD = []; end

if ~isstruct(Exp)
  error('The second input (Exp) must be a structure.');
end

switch nargout
  case 0 % plotting
  case 1 % spc
  case 2 % B,spc
  case 3 % B,spc,TDSignal
  case 4 % B,spc,TDSignal,t
  otherwise
    error('Incorrect number of output arguments.');
end

if ~isfield(Opt,'Verbosity')
  Opt.Verbosity = 0; % Log level
end
logmsg(Opt.Verbosity);

% Check Sys
% -------------------------------------------------------------------------

% Equivalent nuclei and nuclear quadrupole interaction
% (before validatespinsys, since it adds these fields)
unsupportedFields = {'n','Q'};
for k = 1:numel(unsupportedFields)
  f = unsupportedFields{k};
  if isfield(Sys,f) && ~isempty(Sys.(f))
    error('Sys.%s is not supported by cardamom.',f);
  end
end

[Sys,err] = validatespinsys(Sys);
error(err);

if Sys.nElectrons>1, error('cardamom does not support more than one electron.'); end
if Sys.nNuclei>1, error('cardamom does not support more than one nucleus.'); end

if isfield(Sys, 'lw')
  isBroadening = any(Sys.lw>0);
else
  isBroadening = false;
end

% Check Exp
%-------------------------------------------------------------------------------

logmsg(1,'Experimental settings:');

DefaultExp.nPoints = 1024;
DefaultExp.Harmonic = [];
DefaultExp.ModAmp = 0;
DefaultExp.mwPhase = 0;
DefaultExp.mwMode = 'perpendicular';
DefaultExp.Temperature = NaN;  % high-temperature limit
DefaultExp.lightBeam = '';
DefaultExp.Ordering = [];
DefaultExp.SampleFrame = [];
DefaultExp.SampleRotation = [];
DefaultExp.MolFrame = [];
DefaultExp.CrystalSymmetry = '';

% Field or frequency sweep, sweep range (automatic range for field sweeps
% only), number of points
% (before adding defaults, since a vector of axis values sets Exp.nPoints)
[SweepAxis,SweepRange,Exp,xValues] = p_sweepaxis(Exp,{'Field','mwFreq'},true);
Exp = adddefaults(Exp,DefaultExp);
FieldSweep = strcmp(SweepAxis,'Field');
Exp.FrequencySweep = ~FieldSweep;
if FieldSweep
  if any(SweepRange<0)
    error('Negative fields in Exp.Field are not supported.');
  end
  if isempty(SweepRange)
    logmsg(1,'  automatic estimation of sweep range');
    [minB,maxB] = p_resfieldspan(Sys,Exp.mwFreq);
    Stretch = 1.25;
    SweepRange = (maxB+minB)/2 + [-1 1]/2*Stretch*max(maxB-minB,5);
  end
  Exp.Field = SweepRange;
  CenterField = mean(Exp.Field);
  logmsg(1,'  field range (mT): min %g, max %g',Exp.Field(1),Exp.Field(2));
else
  if isempty(SweepRange)
    error('Give the frequency range in Exp.mwFreq = [min max] (GHz).');
  end
  if Exp.Field==0
    error('Exp.Field cannot be zero.');
  end
  Exp.mwFreq = SweepRange;
  CenterField = Exp.Field;
  logmsg(1,'  frequency range (GHz): min %g, max %g',Exp.mwFreq(1),Exp.mwFreq(2));
end

% Microwave phase
if ~FieldSweep
  % flip dispersion lineshape depending on field or freq sweep
  Exp.mwPhase = -Exp.mwPhase;
end

% Resonator mode
if ~isequal(Exp.mwMode,'perpendicular')
  error('cardamom supports only perpendicular-mode spectra (Exp.mwMode = ''perpendicular'').');
end
logmsg(1,'  resonator mode: %s',Exp.mwMode);

% Temperature
if p_temperature(Exp)
  error('Exp.Temperature is not supported by cardamom.');
end

% Photoselection, partial ordering, sample orientations and crystals
unsupportedFields = {'lightBeam','Ordering','SampleFrame','SampleRotation','MolFrame','CrystalSymmetry'};
for k = 1:numel(unsupportedFields)
  f = unsupportedFields{k};
  if ~isempty(Exp.(f))
    error('Exp.%s is not supported by cardamom.',f);
  end
end

% Detection harmonic and field modulation amplitude
% (relaxation always broadens the spectrum)
[Exp,derivsLeft] = p_harmonic(Exp,FieldSweep,true);

if FieldSweep
  omega0 = 2*pi*Exp.mwFreq*1e9;  % GHz -> rad s^-1
else
  omega0 = 2*pi*mean(Exp.mwFreq)*1e9;  % GHz -> rad s^-1
end

% Check local dynamics models
%-------------------------------------------------------------------------------
if ~isfield(Par,'Model')
  error('Please specify a simulation model in Par.Model.')
end

if ~ischar(Par.Model)
  error('Par.Model must be a string.')
end

switch Par.Model
  case {'diffusion','jump'}
    if ~isempty(MD)
      error('For stochastic diffusion/jump model, do not provide an MD trajectory.');
    end
    
  case {'MD-direct','MD-HBD','MD-HMM'}
    if isempty(MD)
      error('For the model ''%s'', MD simulation information must be provided in the input argument ''MD''.',Par.Model);
    end
  otherwise
    error('Setting ''%s'' for Par.Model not recognized.', Par.Model);
end
LocalDynamicsModel = Par.Model;
useMDdirect = strcmp(LocalDynamicsModel,'MD-direct');
useMD = ~isempty(MD);

% Check MD
%-------------------------------------------------------------------------------
if useMD
  logmsg(1,'  using MD trajectory data');
  
  if ~isfield(MD,'dt')
    error('The MD trajectory time step MD.dt must be given.')
  end
    
  if ~isfield(MD,'DiffGlobal')
    MD.DiffGlobal = [];
  end
  
  if ~isfield(MD,'LabelName')
    MD.LabelName = 'R1';
  end
  
  if ~isfield(MD,'FrameTraj')
    error('The spin label frame trajectory MD.FrameTraj must be given.');
  end
  if size(MD.FrameTraj,1)~=3 || size(MD.FrameTraj,2)~=3
    error('Frame trajectory in MD must be of size (3,3,nSteps,nTraj).');
  end
  
  % Swap last two dimensions if size (...,nTraj,nSteps) is given, to get
  % size (...,nSteps,nTraj)
  dimsSwapped = size(MD.FrameTraj,3)<size(MD.FrameTraj,4);
  if dimsSwapped
    perm34 = @(x)permute(x,[1 2 4 3]);
    MD.FrameTraj = perm34(MD.FrameTraj);
    MD.FrameTrajwrtProt = perm34(MD.FrameTrajwrtProt);
    MD.dihedrals = perm34(MD.dihedrals);
  end
  
  if ~isfield(MD,'FrameTrajwrtProt')
    error('The spin label frame trajectory MD.FrameTrajwrtProt must be given.');
  end
  
  if ~isfield(MD,'removeGlobal')
    MD.removeGlobal = true;
  end
  
  if MD.removeGlobal
    MD.RTraj = MD.FrameTrajwrtProt;
  else
    MD.RTraj = MD.FrameTraj;
  end
  
  MD.nTraj = size(MD.RTraj,4);  % number of trajectories
  MD.nSteps = size(MD.RTraj,3); % number of time steps
  if MD.nTraj~=1
    error('Can only handle MD data with a single trajectory.');
  end
    
  % Check for orthogonality of rotation matrices
  RTrajInv = permute(MD.RTraj,[2,1,3,4]);
  if ~allclose(pagemtimes(MD.RTraj,RTrajInv),...
               repmat(eye(3),1,1,size(MD.RTraj,3),size(MD.RTraj,4)),...
               1e-10)
    error('Rotation matrices in frame trajectory are not orthogonal.')
  end
  clear RTrajInv
  
  logmsg(1,'    label: %s',MD.LabelName);
  logmsg(1,'    number of trajectories: %d',MD.nTraj);
  logmsg(1,'    number of time steps: %d',MD.nSteps);
  logmsg(1,'    size of time step: %g ps',MD.dt/1e-12);
  logmsg(1,'    remove global diffusion: %d',MD.removeGlobal);
  
  % Build Markov state model
  if strcmp(LocalDynamicsModel,'MD-HMM')
    logmsg(1,'Building HMM model');
    if isfield(MD,'HMM')
      logmsg(1,'  using provided HMM parameters');
      
      HMM = MD.HMM;
      if ~isfield(HMM,'TransProb')
        error('The transition probability matrix must be provided in HMM.transmat.')
      end
      if ~isfield(HMM,'nLag')
        error('The time lag (an integer multiple of the MD time step) must be provided in HMM.nLag.')
      end
      if ~isfield(HMM,'eqDistr')
        error('The equilibrium state distribution must be provided in HMM.eqdistr.')
      end
      if ~isfield(HMM,'viterbiTraj')
        error('The Viterbi trajectory must be provided in HMM.viterbiTraj.')
      end
      
    else
      logmsg(1,'  constructing HMM from MD');

      nLag = round(MD.tLag/MD.dt);
      HMM = mdhmm(MD.dihedrals,MD.dt,MD.nStates,nLag,Opt);
      
    end
    % provides HMM.transmat, HMM.eqdistr, HMM.viterbiTraj, etc
    MD.viterbiTraj = HMM.viterbiTraj.';
    MD.nStates = HMM.nStates;
    
    % Set the Markov chain time step based on the (scaled) sampling lag time
    Par.dtSpatial = MD.tLag;
  end
  
end


% Check dynamics and ordering
%-------------------------------------------------------------------------------

isDiffSim = (useMD && strcmp(LocalDynamicsModel,'MD-HBD')) || ...
   strcmp(LocalDynamicsModel,'diffusion');

dynamInfoGiven = ( isfield(Sys,'tcorr') || isfield(Sys,'Diff') ...
                   || isfield(Sys,'logtcorr') || isfield(Sys,'logDiff') );
if useMD && strcmp(LocalDynamicsModel,'MD-HBD') && ~dynamInfoGiven
  % estimate rotational diffusion tensor
  % currently only supports a single MD trajectory
  % TODO: make this work for multiple MD trajectories
  logmsg(1,'Sys.Diff not specified, estimating from MD trajectory data')
  stopFitT = floor(MD.nSteps/2)*MD.dt;
  [Sys.Diff, ~, ~] = runprivate('cardamom_estimatedifftensor',...
                                squeeze(MD.FrameTraj), MD.dt, stopFitT);
  logmsg(1,'Estimated Sys.Diff eigenvalues:  (%g, %g, %g) rad^2/µs',Sys.Diff/1e6);
end

Dynamics = validate_dynord('cardamom',Sys,FieldSweep,isDiffSim);

if isDiffSim
  DiffLocal = Dynamics.Diff;
  Sys.Diff = DiffLocal;
end

if useMD
  Dynamics.DiffGlobal = MD.DiffGlobal;
end
includeGlobalDynamics = ~isempty(Dynamics.DiffGlobal);

if isfield(Sys,'Potential')
  useLocalPotential = true;
  LocalPotential = Sys.Potential;
else
  useLocalPotential = false;
end

% Check Opt
%-------------------------------------------------------------------------------

fastMethodApplicable = Sys.nElectrons==1 && Sys.S==1/2 && Sys.nNuclei<=1;
if ~isfield(Opt,'Method')
  if fastMethodApplicable
    Opt.Method = 'fast';
  else
    Opt.Method = 'ISTOs';
  end
end
if strcmp(Opt.Method,'fast')
  if ~fastMethodApplicable
    error('Opt.Method = ''fast'' is not applicable for this spin system.');
  end
end

if ~isfield(Opt,'FFTWindow')
  Opt.FFTWindow = true;
end
FFTWindow = Opt.FFTWindow;

if ~isfield(Opt,'specCon')
  Opt.specCon = false;
end
checkConvergence = Opt.specCon;

% Lag time for sliding window processing (used in MD-direct only)
if ~isfield(Opt,'LagTime')
  Opt.LagTime = 2e-9; % seconds
end

% Check Par
%-------------------------------------------------------------------------------

% Require Par.dtSpin
if ~isfield(Par,'dtSpin')
  error('Par.dtSpin (spin propagation time step) must be given.');
end

% Require and check Par.nSteps
if ~isfield(Par,'nSteps')
  error('Par.nSteps must be given.');
end
if ~isnumeric(Par.nSteps) || numel(Par.nSteps)~=1 || ~isreal(Par.nSteps) || ...
    mod(Par.nSteps,1) || Par.nSteps<1
  error('Par.nSteps must be a positive integer.');
end

% Check Par.dtSpatial
if isfield(Par,'dtSpatial')
  if useMDdirect
    error('For MD-direct simulations, Par.dtSpatial is not allowed. The time step is taken from the MD input.');
  end
  if Par.dtSpin<Par.dtSpatial
    error('The spatial dynamics time step Par.dtSpatial must be less than or equal to the spin dynamics time step Par.dtSpin.')
  end
else
  if ~useMDdirect
    error('The spatial dynamics time step Par.dtSpatial must be specified when using an %s model.',LocalDynamicsModel);
  end
  Par.dtSpatial = MD.dt;
end

% Make sure Par.dtSpin is an (approx.) integer multiple of Par.dtSpatial
r = Par.dtSpin/Par.dtSpatial;
if abs(r-round(r))>1e-4 || r<1
  error('The spin propagation time step (Par.dtSpin) must be a multiple of the trajectory time step (Par.dtSpatial or MD.dt).');
end
r = round(r);
Par.dtSpatial = Par.dtSpin/r;
Par.BlockLength = r; % used for block averaging

nStepsSpin = Par.nSteps;
nStepsSpatial = nStepsSpin*round(Par.dtSpin/Par.dtSpatial);
dtSpin = Par.dtSpin;
dtSpatial = Par.dtSpatial;

% Set default number of (stochastic) trajectories
if ~useMDdirect && ~isfield(Par,'nTraj')
  Par.nTraj = 100; 
end

% Determine whether to process single long MD trajectory into multiple short
% MD trajectories
if useMDdirect
  Par.lag = ceil(Opt.LagTime/Par.dtSpin);
  nBlocks = floor(MD.nSteps/Par.BlockLength);
  if nBlocks < Par.nSteps
    error('MD trajectory is too short (%g ns) for the required FID length (%g ns.',...
      MD.nSteps*MD.dt,Par.nSteps*Par.dtSpin);
  end
  Par.nTraj = floor((nBlocks-Par.nSteps)/Par.lag) + 1;
else
  Par.lag = 0;
end

% Set number of orientations: one orientation repeated nOrients times, or as
% many as given in Par.Orients
if isfield(Par,'Orients')
  if isvector(Par.Orients)
    if numel(Par.Orients)~=2
      error('Par.Orients must contain 2 angles (phi,theta).');
    end
  else
    if size(Par.Orients,1)~=2
      error('Par.Orients must have 2 rows (phi,theta), one column per orientation.');
    end
    if isfield(Par,'nOrients') && Par.nOrients~=size(Par.Orients,2)
      error('Par.nOrients (%d) differs from the number of columns of Par.Orients (%d).',...
        Par.nOrients,size(Par.Orients,2));
    end
    Par.nOrients = size(Par.Orients,2);
  end
end
if ~isfield(Par,'nOrients')
  Par.nOrients = 100;
end

logmsg(1,'Parameter settings:');
logmsg(1,'  Local dynamics model:   ''%s''',LocalDynamicsModel);
if includeGlobalDynamics
  logmsg(1,'  Global correlation time:  %g rad^2/µs',Dynamics.DiffGlobal/1e6);
else
  logmsg(1,'  Global correlation time:  none');
end  
logmsg(1,'  Number of orientations: %d',Par.nOrients);
logmsg(1,'  Number of trajectories: %d',Par.nTraj);
logmsg(1,'  Spin propagation:       %d steps of %g ns (%g ns total)',nStepsSpin,dtSpin/1e-9,nStepsSpin*dtSpin/1e-9);
logmsg(1,'  Spatial propagation:    %d steps of %g ns (%g ns total)',nStepsSpatial,dtSpatial/1e-9,nStepsSpatial*dtSpatial/1e-9);
logmsg(1,'  Lag time:               %g MD steps',Par.lag);


% Check local dynamics model
%-------------------------------------------------------------------------------
switch LocalDynamicsModel
  case 'diffusion'
    
    DiffLocal = Dynamics.Diff;
    
  case 'jump'
    
  case {'MD-direct','MD-HBD','MD-HMM'} % TODO process RTraj based on size of input
    
    if ~isfield(Par,'nOrients')
      error('Par.nOrients must be specified for an MD-based model.')
    end
    
    if strcmp(LocalDynamicsModel,'MD-HBD')
      % The MD frames only determine the orientational potential; the local
      % trajectories are simulated for each orientation
      useLocalPotential = true;
      LocalPotential = mdtraj2oripot(MD.FrameTraj);
    else
      % The MD frames are used directly (MD-direct) or to calculate averages over
      % the HMM states (MD-HMM)
      RTrajLocal = MD.RTraj;
      if strcmp(LocalDynamicsModel,'MD-HMM')
        RTrajLocal = RTrajLocal(:,:,1:HMM.nLag:end,:);
      end
      if strcmp(Opt.Method,'ISTOs')
        Par.qTraj = rotmat2quat(RTrajLocal);
      else
        Par.RTraj = RTrajLocal;
      end
      clear RTrajLocal
    end
    
    % Delete very large arrays that are no longer needed
    fields = {'FrameTraj','RTraj','FrameTrajwrtProt','RProtDiff'};
    for iField = 1:numel(fields)
      if isfield(MD,fields{iField})
        MD = rmfield(MD,fields{iField});
      end
    end
    
end

% Generate grids for powder averaging in the lab frame
%-------------------------------------------------------------------------------

nOrientations = Par.nOrients;
Orientations = [];
if isfield(Par,'Orients')
  Orientations = Par.Orients;
  if isvector(Orientations)
    Orientations = repmat(Orientations(:),[1,nOrientations]);
  end
end

% Set up orientational grid for powder averaging
if ~isempty(Orientations)
  gridPhi = Orientations(1,:);
  gridTheta = Orientations(2,:);
  weight = ones(size(gridPhi));
  weight = weight/sum(weight);
else
  if checkConvergence
    % Generate Sobol sequence over a spiral grid
    nOrientations = ceil(nOrientations/2);
    gridPts = 2*sobol1d(nOrientations,0)-1;
    gridPhi = sqrt(pi*nOrientations)*asin(gridPts);
    gridTheta = acos(gridPts);
    weight = ones(size(gridPhi));
  else
    % Generate a spiral grid over the full sphere
    gridPts = linspace(-1,1,nOrientations);
    gridPhi = sqrt(pi*nOrientations)*asin(gridPts);
    gridTheta = acos(gridPts);
    weight = ones(size(gridPhi));
    weight = weight/sum(weight);
    % Generate a triangular grid over the upper hemisphere (since EPR spectra
    % are invariant under inversion)
    %GridSize = ceil(sqrt(nOrientations));
    %grid = sphgrid('Ci',GridSize);
    %gridPhi = grid.phi;
    %gridTheta = grid.theta;
    %weight = grid.weights;
    %weight = weight/sum(weight);
  end
end


% Run simulation
%-------------------------------------------------------------------------------
logmsg(1,'Quantum propagation method: ''%s''',Opt.Method);
logmsg(1,'Running simulation');

clear cardamom_propagatedm % to clear persistent variables in function

% Generate trajectories as quaternions. They are converted to rotation matrices
% only where needed (fast method).
Opt.quatOnly = true;

iter = 1;
spcArray = [];
nOrientsTot = 0;

t = linspace(0, nStepsSpin*Par.dtSpin, nStepsSpin).';

converged = false;
dspcLast = 0;
while ~converged
  tic
  
  % store signals from trajectories in cell array
  TDSignal = {};
  tCell = [];
  
  % temporary cells to store intermediate results
  iTDSignal = cell(1,nOrientations);
  itCell = cell(1,nOrientations);
  
  updateuser(0);
  for iOri = 1:nOrientations
    
    % Generate trajectory of local dynamics
    switch LocalDynamicsModel
      
      case {'diffusion','MD-HBD'}
        
        Sys.Diff = DiffLocal;
        if useLocalPotential
          Sys.Potential = LocalPotential;
        end
        % With an orientational potential, equilibrate the trajectories first. For
        % MD-HBD, this is only needed for user-given starting orientations, since
        % the others are sampled from the equilibrium distribution.
        equilibrate = useLocalPotential && ...
          (strcmp(LocalDynamicsModel,'diffusion') || isfield(Par,'OriStart'));
        Par.dt = dtSpatial;
        if equilibrate
          Par.nSteps = 2*nStepsSpatial;
        else
          Par.nSteps = nStepsSpatial;
        end
        [~, qTrajLocal] = stochtraj_diffusion(Sys,Par,Opt);
        if equilibrate
          qTrajLocal = qTrajLocal(:,nStepsSpatial+1:end,:);
        end

      case 'jump'
        
        Par.dt = dtSpatial;
        Par.nSteps = nStepsSpatial;
        [~, qTrajLocal] = stochtraj_jump(Sys,Par,Opt);
        
      case 'MD-direct'
        
        % the MD trajectories are not changing with orientation,
        % Par.RTraj or Par.qTraj was set earlier outside of the
        % orientation loop
        
      case 'MD-HMM'
        
        Sys.TransProb = HMM.TransProb;
        Par.dt = dtSpatial;
        Par.nSteps = nStepsSpatial;
        % Sample the starting states from the equilibrium distribution
        CumulDist = cumsum(HMM.eqDistr)/sum(HMM.eqDistr);
        for k = 1:Par.nTraj
          Par.StatesStart(k) = find(CumulDist>rand(),1);
        end
        Opt.statesOnly = true;
        [~, Par.stateTraj] = stochtraj_jump(Sys,Par,Opt);
        
    end
    
    if any(strcmp(LocalDynamicsModel,{'diffusion','jump','MD-HBD'}))
      if strcmp(Opt.Method,'ISTOs')
        Par.qTraj = qTrajLocal;
      else
        Par.RTraj = quat2rotmat(qTrajLocal);
      end
    end
    
    qLab = euler2quat(0, gridTheta(iOri), gridPhi(iOri), 'active');
    qLab = repmat(qLab,[1,nStepsSpin,Par.nTraj]);
    
    % Generate trajectory of global dynamics with a time step equal to that 
    % of the spin propagation (these rotations will be performed AFTER
    % the time-dependent interaction tensors are calculated and possibly 
    % averaged)
    if includeGlobalDynamics
      Sys_.Diff = Dynamics.DiffGlobal;
      Par.dt = dtSpin;
      Par.nSteps = nStepsSpin;
      [~, qTrajGlobal] = stochtraj_diffusion(Sys_,Par,Opt);
      % Combine global trajectories with starting orientations
      qLab = quatmult(qLab,qTrajGlobal);
    end
    
    if strcmp(Opt.Method,'ISTOs')
      Par.qLab = qLab;
    else
      Par.RLab = quat2rotmat(qLab);
    end
    
    % Propagate the density matrix
    Par.nSteps = nStepsSpin;
    Par.dtSpin = dtSpin;
    Par.dtSpatial = dtSpatial;
    % and calculate the time-domain signal, i.e. the expectation value of S_{+}
    iTDSignal{1,iOri} = weight(iOri)*cardamom_propagatedm(Sys,Par,Opt,MD,omega0,CenterField);
    
    if Opt.Verbosity
      updateuser(iOri,nOrientations,true);
    end
    
    itCell{1,iOri} = t;
    
  end
  
  % Store simulations at new starting orientations from each iteration
  TDSignal = cat(2, TDSignal, iTDSignal);
  tCell = cat(2, tCell, itCell);

  % Perform FFT
  % -------------------------------------------------------------------------

  % windowing
  if FFTWindow
    %hamming = cellfun(@(x) 0.54 + 0.46*cos(pi*x/max(x)), tCell, 'UniformOutput', false);
    hann = cellfun(@(x) 0.5*(1 + cos(pi*x/max(x))), tCell, 'UniformOutput', false);
    Window = hann;
    TDSignal = cellfun(@times, TDSignal, Window, 'UniformOutput', false);
  end

  % zero padding for FFT to ensure sufficient B-field resolution (at most 0.1 G)
  Bres = 0.1; % G
  tReq = 1/(unitconvert(Bres/10,'mT->MHz')*1e6); % mT -> s

  tMax = max(cellfun(@(x) max(x), tCell));
  if tMax<tReq
    M = ceil(tReq/Par.dtSpin);
  else
    M = ceil(tMax/Par.dtSpin);
  end
  TDSignal = cell2mat(cellfun(@(x) zeropad(x, M), TDSignal, 'UniformOutput', false));
  tLong = linspace(0, M*Par.dtSpin, M).';

  % convolute for linewidth broadening
  if isBroadening
    if Sys.lw(1)>0
      % Gaussian broadening
      fwhm = unitconvert(Sys.lw(1),'mT->MHz')*1e6;  % mT -> Hz
      alpha = pi^2*fwhm^2/(4*log(2));
      TDSignal = exp(-alpha*tLong.^2).*TDSignal;
    end
    if numel(Sys.lw)==2 && Sys.lw(2)>0
      % Lorentzian broadening
      TL = Dynamics.T2;
      TDSignal = exp(-tLong/TL).*TDSignal;
    end
  end
  
  % Absorption spectrum via FFT (halving the t=0 point avoids a baseline offset)
  TDSignalHalf = TDSignal;
  TDSignalHalf(1,:) = TDSignalHalf(1,:)/2;
  spcArray = cat(2, spcArray, real(fftshift(fft(TDSignalHalf, [], 1))));
  spcNew = mean(spcArray,2);

  if checkConvergence
    % judge convergence on the first derivative, which is more sensitive
    % than the absorption
    dspcNew = diff(spcNew);
    span = max(dspcNew)-min(dspcNew);
    rmsdNew = sqrt(mean((dspcNew-dspcLast).^2))/span;
    if rmsdNew<2e-2
      converged = true;
    elseif iter>2
      rmsdRelativeChange = abs((rmsdNew-rmsdLast)/rmsdLast);
      converged = rmsdRelativeChange<0.5;
    end
  else
    converged = true;
  end
  
  if ~converged
    % double the number of orientations in powder averaging
    msg = sprintf('Convergence not achieved. Propagation is being extended.\n');
    if Opt.Verbosity
      fprintf(msg);
    end
    rmsdLast = rmsdNew;
    dspcLast = dspcNew;  % store for comparison after next iteration completes
    nOrientsTot = nOrientsTot + nOrientations;
    
    nOrientations = nOrientsTot;
    if ~isempty(Orientations)
      gridPhi = repmat(Orientations(1,:),[1,2^(iter-1)]);
      gridTheta = repmat(Orientations(2,:),[1,2^(iter-1)]);
    else
      % continue the Sobol sequence after the points used so far
      gridPts = 2*sobol1d(nOrientations,nOrientsTot)-1;
      gridPhi = sqrt(pi*nOrientations)*asin(gridPts);
      gridTheta = acos(gridPts);
    end
    weight = weight(1)*ones(size(gridPhi));  % all orientations have equal weight
    iter = iter + 1;
  else
    spcAvg = spcNew;
    minsTot = floor(toc/60);
    if Opt.Verbosity
      msg = sprintf('Done!\nTotal simulation time: %0d:%02.0f\n',minsTot,mod(toc,60));
     fprintf(msg);
    end
  end

end

clear RTraj qTraj
% Par = rmfield(Par,{'RTraj','qTraj'});

if strcmp(LocalDynamicsModel(1:2), 'MD')
  % these variables can take up a lot of memory and might prevent the user 
  % from implementing a fine enough grid for powder averaging 
  clear MD
end

freq = 1/(Par.dtSpin*M)*(-M/2:M/2-1);  % TODO check for consistency between FieldSweep and FFT window/resolution

% center the spectrum around the isotropic component of the g-tensor
if FieldSweep
  fftAxis = unitconvert(freq/1e6+Exp.mwFreq*1e3,'MHz->mT', mean(Sys.g));  % MHz -> mT, note use of g0, not ge
else
  fftAxis = freq/1e9+unitconvert(Exp.Field,'mT->MHz',mean(Sys.g))/1e3;  % GHz
end

% scale so that the first derivative along the sweep axis equals the
% t-weighted spectrum imag(fft(t*S(t))) = dt*M/(2*pi)*d(real(fft(S)))/dk
spcAvg = spcAvg*Par.dtSpin*M/(2*pi)*abs(fftAxis(2)-fftAxis(1));

% set up horizontal sweep axis
if FieldSweep
  xAxis = linspace(Exp.Field(1),Exp.Field(2),Exp.nPoints);  % field axis, mT
  unitstr = 'mT';
else
  xAxis = linspace(Exp.mwFreq(1),Exp.mwFreq(2),Exp.nPoints);  % frequency axis, GHz
  unitstr = 'GHz';
end

% interpolate over horizontal sweep range
if FieldSweep
  outspc = interp1(fftAxis,spcAvg,xAxis,'linear',0);
else
  spcAvg = spcAvg(end:-1:1);   % reverse the axis for frequency sweep
  outspc = interp1(fftAxis,spcAvg,xAxis,'spline',0);
end

% Phase, harmonic and field modulation
outspc = p_lineshape(xAxis,outspc,[0 0],derivsLeft,Exp.mwPhase,Exp,unitstr,0,true);

% Interpolate onto the axis values given as a vector
if ~isempty(xValues)
  outspc = interp1(xAxis,outspc,xValues,'spline');
  xAxis = xValues;
end

% average over trajectories for time-domain signal output
TDSignal = mean(TDSignal, 2);
TDSignal = TDSignal(1:Par.nSteps);

% Plotting, output
%-------------------------------------------------------------------------------
switch nargout
case 0
  cla
  if FieldSweep
    if xAxis(end)<10000
      plot(xAxis,outspc);
      xlabel('magnetic field (mT)');
    else
      plot(xAxis/1e3,outspc);
      xlabel('magnetic field (T)');
    end
    axis tight
    ylabel('intensity (arb.u.)');
    title(sprintf('%0.8g GHz',Exp.mwFreq));
  else
    if xAxis(end)<1
      plot(xAxis*1e3,outspc);
      xlabel('frequency (MHz)');
    else
      plot(xAxis,outspc);
      xlabel('frequency (GHz)');
    end
    axis tight
    ylabel('intensity (arb.u.)');
    title(sprintf('%0.8g mT',Exp.Field));
  end
case 1
  varargout = {outspc};
case 2
  varargout = {xAxis,outspc};
case 3
  varargout = {xAxis,outspc,TDSignal};
case 4
  varargout = {xAxis,outspc,TDSignal,t};
end

end
%===============================================================================


% Helper functions
% -------------------------------------------------------------------------

function updateuser(iOrient,nOrient,reverse)
% Update user on progress

persistent reverseStr

if iOrient==0
  reverseStr = '';
  return
end

secsElapsed = toc;
minsElapsed =  floor(secsElapsed/60);
avgTime = secsElapsed/iOrient;
secsLeft = (nOrient - iOrient)*avgTime;
minsLeft = floor(secsLeft/60);

msg2 = sprintf('  Orientation %d/%d:\n',iOrient,nOrient); 
msg3 = sprintf('   Time elapsed %02d:%02d:%02.0f (%0.3g s/orientation)\n', floor(minsElapsed/60), mod(minsElapsed,60), mod(secsElapsed,60),avgTime);
msg4 = sprintf('   remaining %02d:%02d:%02.0f\n', floor(minsLeft/60), mod(minsLeft,60), mod(secsLeft,60));
msg = [msg2 msg3 msg4];

if reverse
  fprintf([reverseStr msg]);
else
  fprintf(msg);
end

reverseStr = repmat(sprintf('\b'), 1, length(msg));

end

function x = sobol1d(N,skip)
% Points skip+1 to skip+N of the one-dimensional Sobol sequence, as a row vector
% in [0,1). In one dimension, the Sobol sequence is the base-2 van der Corput
% sequence in Gray-code order: point n is the Gray code of n with its bits
% mirrored at the binary point.
%   Antonov, Saleev, USSR Comput. Math. Math. Phys. 19, 252 (1979)
%   https://doi.org/10.1016/0041-5553(79)90085-5
n = uint32(skip+(0:N-1));
g = bitxor(n,bitshift(n,-1));  % Gray code
x = zeros(1,N);
for b = 1:32
  x = x + double(bitget(g,b))*2^-b;
end
end

function  y = zeropad(x, M)
  N = length(x);
  if iscolumn(x), y = [x; zeros(M-N, 1)]; end
  if isrow(x), y = [x, zeros(1, M-N)]; end
end

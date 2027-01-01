% sf_predefinedexperiments  Expand a predefined pulse experiment
%
%   Exp = sf_predefinedexperiments(Exp)
%
%   Expands a predefined experiment into a user-defined experiment. The
%   result is the same for all simulation engines, and saffron returns it
%   in info.Exp.
%
%   Input:
%     Exp  experiment structure, with fields
%       Sequence        name of the predefined experiment: '2pESEEM',
%                       '3pESEEM', '4pESEEM', 'HYSCORE', 'MimsENDOR',
%                       'DaviesENDOR'
%       tau, T, t1, t2  initial delays (µs)
%       dt              increment(s) (µs)
%       tp              mw pulse length(s) (µs), 0 or absent = ideal pulses;
%                       a scalar applies to all mw pulses, a vector gives
%                       one length per mw pulse
%       rfFreq          RF range [min max] (MHz) for ENDOR
%       tprf            RF pulse length (µs) for ENDOR (default 20)
%       nPoints         number of points (default [256 256] for HYSCORE,
%                       1001 for ENDOR, 512 otherwise)
%       DetWindow       detection window (default 0)
%
%   Output:
%     Exp  experiment structure, with the parameters (tau, T, t1, t2,
%          dt, tp, tprf) removed, and with the fields
%       Sequence        pulse sequence: cell array of pulses and delays (µs)
%       nPoints, Dim1, Dim2   incrementation scheme
%       Pathways        coherence pathway selection
%       DetWindow, DetPhase   detection window and phase
%       rfFreq          RF carrier frequency (MHz) at the first point, for
%                       ENDOR (replaces the range)
%       predefinedExp   name of the predefined experiment

function Exp = sf_predefinedexperiments(Exp)

name = Exp.Sequence;
predefined = {'2pESEEM','3pESEEM','4pESEEM','HYSCORE','MimsENDOR','DaviesENDOR'};
if ~any(strcmp(name,predefined))
  error('Exp.Sequence = ''%s'' is not a predefined experiment. Use one of: %s.',...
    name,strjoin(predefined,', '));
end

if isfield(Exp,'PhaseCycle') && ~isempty(Exp.PhaseCycle)
  error('Exp.PhaseCycle cannot be used with predefined experiments. Use a user-defined experiment instead.');
end
if isfield(Exp,'DetPhase')
  error('Exp.DetPhase cannot be used with predefined experiments. Use a user-defined experiment instead.');
end
if isfield(Exp,'Pathways')
  error('Exp.Pathways cannot be used with predefined experiments. Use a user-defined experiment instead.');
end
isENDOR = any(strcmp(name,{'MimsENDOR','DaviesENDOR'}));

forbidden = {'Dim1','Dim2'};
if ~isENDOR, forbidden{end+1} = 'rfFreq'; end
for f = forbidden
  if isfield(Exp,f{1})
    error('Exp.%s cannot be used with predefined experiments. Use a user-defined experiment instead.',f{1});
  end
end
if isfield(Exp,'Range')
  if isENDOR
    error('Exp.Range is no longer supported. Give the RF range in Exp.rfFreq = [min max] (MHz).');
  else
    error('Exp.Range is not a parameter of %s.',name);
  end
end

% Parameters that this experiment does not use
switch name
  case '2pESEEM', used = {'tau','dt'};
  case {'3pESEEM','4pESEEM'}, used = {'tau','T','dt'};
  case 'HYSCORE', used = {'tau','t1','t2','dt'};
  case {'MimsENDOR','DaviesENDOR'}, used = {'tau','T','tprf'};
end
for f = setdiff({'tau','T','t1','t2','dt','tprf'},used,'stable')
  if isfield(Exp,f{1}) && ~isempty(Exp.(f{1}))
    error('Exp.%s is not a parameter of %s, which uses %s.',f{1},name,strjoin(strcat('Exp.',used),', '));
  end
end

% Delays
if ~isfield(Exp,'tau')
  if any(strcmp(name,{'2pESEEM'}))
    Exp.tau = 0;
  else
    error('Exp.tau is missing.');
  end
end
if ~isscalar(Exp.tau) || Exp.tau<0
  error('Exp.tau must be a single nonnegative number (in µs).');
end
if ~strcmp(name,'2pESEEM') && Exp.tau==0
  error('Exp.tau must be larger than 0.');
end
if ~isfield(Exp,'T'), Exp.T = 0; end
if ~isfield(Exp,'t1'), Exp.t1 = 0; end
if ~isfield(Exp,'t2'), Exp.t2 = 0; end
if ~isscalar(Exp.T), error('Exp.T must be a single number (in µs).'); end
if ~isscalar(Exp.t1), error('Exp.t1 must be a single number (in µs).'); end
if ~isscalar(Exp.t2), error('Exp.t2 must be a single number (in µs).'); end

% Increments and number of points
if ~isENDOR
  if ~isfield(Exp,'dt')
    error('Exp.dt is missing.');
  end
end
if ~isfield(Exp,'nPoints')
  switch name
    case 'HYSCORE', Exp.nPoints = [256 256];
    case {'MimsENDOR','DaviesENDOR'}, Exp.nPoints = 1001;
    otherwise, Exp.nPoints = 512;
  end
end
if strcmp(name,'HYSCORE')
  Exp.nPoints = Exp.nPoints.*[1 1];
  if numel(Exp.nPoints)~=2
    error('Exp.nPoints needs 1 or 2 elements for HYSCORE.');
  end
  if numel(Exp.dt)>2
    error('Exp.dt needs either 1 or 2 elements, one per dimension. You gave %d.',numel(Exp.dt));
  end
elseif numel(Exp.nPoints)~=1
  error('Exp.nPoints must be a single number for %s.',name);
elseif isfield(Exp,'dt') && numel(Exp.dt)~=1
  error('Exp.dt must be a single value for %s. You gave %d.',name,numel(Exp.dt));
end

% mw pulses (along x)
nmwPulses = [2 3 4 4 3 3];
nmwPulses = nmwPulses(strcmp(name,predefined));
if ~isfield(Exp,'tp') || isempty(Exp.tp)
  tp = zeros(1,nmwPulses);
else
  tp = Exp.tp;
  if isscalar(tp), tp = tp*ones(1,nmwPulses); end
  if numel(tp)~=nmwPulses
    error('Exp.tp must have 1 or %d elements (one per microwave pulse) for %s.',nmwPulses,name);
  end
  if any(tp<0)
    error('Exp.tp cannot be negative.');
  end
end
if strcmp(name,'DaviesENDOR') && any(tp==0)
  error(['Davies ENDOR needs finite, selective microwave pulses. Give their lengths ' ...
    'in Exp.tp (µs), e.g. Exp.tp = [0.2 0.1 0.2] for the inversion, pi/2 and pi pulses.']);
end
flips = {[pi/2 pi],[pi/2 pi/2 pi/2],[pi/2 pi/2 pi pi/2],[pi/2 pi/2 pi pi/2],...
  [pi/2 pi/2 pi/2],[pi pi/2 pi]};
flips = flips{strcmp(name,predefined)};
P = cell(1,nmwPulses);
for k = 1:nmwPulses
  P{k}.Flip = flips(k);
  if tp(k)>0
    P{k}.tp = tp(k);
  end
end

% RF pulse for ENDOR
if isENDOR
  if ~isfield(Exp,'rfFreq')
    error('The RF range (Exp.rfFreq = [min max], in MHz) must be given for an ENDOR experiment.');
  end
  rfRange = Exp.rfFreq;
  if ~isnumeric(rfRange) || numel(rfRange)~=2 || ~(rfRange(1)>0) || ~(rfRange(2)>rfRange(1))
    error('Exp.rfFreq must be the RF range [min max], in MHz, with 0 < min < max.');
  end
  if ~isfield(Exp,'tprf'), Exp.tprf = 20; end
  RF.Channel = 'rf';
  RF.Flip = pi;
  RF.tp = Exp.tprf;
  Exp.rfFreq = rfRange(1);  % RF carrier, swept over the range
  if Exp.nPoints>1
    rfStep = diff(rfRange)/(Exp.nPoints-1);
  else
    rfStep = 0;
  end
end

% Sequence, indirect dimensions, pathways, detection phase. The detection
% phase makes the echo real and positive for ideal pulses: the pulse
% transfer prefactors of the echo pathways are -i/2 (2pESEEM), -i/8
% (3pESEEM, Mims ENDOR) and +i/8 (4pESEEM, HYSCORE). The ENDOR signal is
% the echo: in Mims ENDOR, the RF pulse reduces the stimulated echo; in
% Davies ENDOR, the inversion pulse makes the echo negative, and the RF
% pulse reduces the inversion.
switch name
  case '2pESEEM'
    Exp.Sequence = {P{1} Exp.tau P{2} Exp.tau};
    Exp.Dim1 = {'d1,d2' Exp.dt};
    Exp.Pathways = '+-';
    Exp.DetPhase = -pi/2;
  case '3pESEEM'
    Exp.Sequence = {P{1} Exp.tau P{2} Exp.T P{3} Exp.tau};
    Exp.Dim1 = {'d2' Exp.dt};
    Exp.Pathways = '+0-';
    Exp.DetPhase = -pi/2;
  case '4pESEEM'
    Exp.Sequence = {P{1} Exp.tau P{2} Exp.T P{3} Exp.T P{4} Exp.tau};
    Exp.Dim1 = {'d2,d3' Exp.dt};
    Exp.Pathways = '+00-';
    Exp.DetPhase = +pi/2;
  case 'HYSCORE'
    dt = Exp.dt.*[1 1];
    Exp.Sequence = {P{1} Exp.tau P{2} Exp.t1 P{3} Exp.t2 P{4} Exp.tau};
    Exp.Dim1 = {'d2' dt(1)};
    Exp.Dim2 = {'d3' dt(2)};
    Exp.Pathways = '+00-';
    Exp.DetPhase = +pi/2;
  case 'MimsENDOR'
    Exp.Sequence = {P{1} Exp.tau P{2} Exp.T RF 0 P{3} Exp.tau};
    Exp.Dim1 = {'rfFreq' rfStep};
    Exp.Pathways = '+00-';
    Exp.DetPhase = -pi/2;
  case 'DaviesENDOR'
    Exp.Sequence = {P{1} Exp.T RF 0 P{2} Exp.tau P{3} Exp.tau};
    Exp.Dim1 = {'rfFreq' rfStep};
    Exp.Pathways = '00+-';
    Exp.DetPhase = -pi/2;
end
if ~isfield(Exp,'DetWindow') || isempty(Exp.DetWindow)
  Exp.DetWindow = 0;
end
Exp.predefinedExp = name;

% Remove parameters for predefined experiments
Exp = rmfield(Exp,intersect(fieldnames(Exp),{'tau','T','t1','t2','dt','tp','tprf'}));

end

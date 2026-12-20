% validatespinsys   Validation of spin system structure
%
%   [fullSys,err] = validatespinsys(Sys)
%
%   Input:
%     Sys     ... spin system to process
%   Output:
%     fullSys ... processed spin system
%     err     ... non-empty error string if spin system is invalid
%
%   This function does the following:
%    (a) it normalizes all tensor representations
%    (b) it supplements missing fields with default values
%    (c) it adds informational fields, such as
%           nElectrons, nNuclei, nL, Spins, nStates, I, gn,
%           fullg, fullD, fullee, fullA, fullQ, fullnn, fullsigma,
%           MO_present, StrainData

function [fullSys,err] = validatespinsys(Sys)

fullSys = [];
err = '';

if ~isstruct(Sys) || numel(Sys)~=1
  err = 'Spin system must be a structure.';
  return
end

% Return processed systems as they are. Systems with Sys.processed = false
% are reprocessed, e.g. after removal of nuclei.
reprocessing = false;
if isfield(Sys,'processed')
  if Sys.processed
    fullSys = Sys;
    return
  else
    reprocessing = true;
  end
end

% Keep the unmodified input (used by strains_setup)
SysIn = Sys;

% Compile MEX files if necessary (checked once per session)
%-------------------------------------------------------------------------------
persistent mexFilesPresent
if isempty(mexFilesPresent)
  fileName = 'cubicsolve';
  if exist(fileName,'file')~=3
    easyspin_compile;
    if exist(fileName,'file')~=3
      error('EasySpin: Generation of mex files failed.');
    end
  end
  mexFilesPresent = true;
end

% Field names: capitalization, obsolete and unsupported fields
%-------------------------------------------------------------------------------
BNames = {'B1','B2','B3','B4','B5','B6','B7','B8','B9','B10','B11','B12'};
BFrameNames = {'B1Frame','B2Frame','B3Frame','B4Frame','B5Frame','B6Frame',...
  'B7Frame','B8Frame','B9Frame','B10Frame','B11Frame','B12Frame'};
CFNames = {'CF1','CF2','CF3','CF4','CF5','CF6','CF7','CF8','CF9','CF10','CF11','CF12'};
correctFields = [{'S','Nucs','Abund','n','gnscale',...
  'g','g_','gFrame',...
  'D','D_','DFrame',...
  'ee','J','dip','dvec','eeFrame',...
  'ee2',...
  'A','A_','AFrame',...
  'Q','QFrame',...
  'nn','nnFrame',...
  'sigma','sigmaFrame',...
  'lwAnisoG','HStrain','StrainPars','StrainFWHM','StrainCorr','StrainModes',...
  'lw','lwpp','lwEndor',...
  'L', 'soc', 'gL',...
  'initState',...
  'tdm',...
  'tcorr','logtcorr','Diff','logDiff','DiffFrame'},...
  BNames,BFrameNames,CFNames];

% Capitalization
givenFields = fieldnames(Sys);
for f = 1:numel(givenFields)
  givField = givenFields{f};
  idx = find(strcmpi(givField,correctFields));
  if ~isempty(idx) && ~strcmp(givField,correctFields{idx})
    err = sprintf('Fix capitalization: Sys.%s should be Sys.%s',givField,correctFields{idx});
    return
  end
end

% Higher-order Zeeman fields Sys.HamxyL: capitalization and valid indices
% (x,y = 0...8, |x-y| <= L <= x+y)
hamFields = givenFields(strncmpi(givenFields,'Ham',3));
for f = 1:numel(hamFields)
  field = hamFields{f};
  if ~strncmp(field,'Ham',3)
    err = sprintf('Fix capitalization: Sys.%s should be Sys.Ham%s',field,field(4:end));
    return
  end
  tokens = regexp(field,'^Ham(\d)(\d)(\d+)$','tokens','once');
  validName = ~isempty(tokens);
  if validName
    lB = str2double(tokens{1});
    lS = str2double(tokens{2});
    l = str2double(tokens{3});
    validName = lB<=8 && lS<=8 && l>=abs(lB-lS) && l<=lB+lS && strcmp(tokens{3},num2str(l));
  end
  if ~validName
    err = sprintf('Sys.%s is not a valid field name. Use Sys.HamxyL, with x,y = 0...8 and |x-y| <= L <= x+y.',field);
    return
  end
end

% Obsolete Euler angle fields (gpa, Apa, etc.)
err = frames_obsoletemsg(Sys);
if ~isempty(err), return; end

% Obsolete strain fields (gStrain, AStrain, etc.)
err = strains_obsoletemsg(Sys);
if ~isempty(err), return; end

% Other obsolete and unsupported fields
if isfield(Sys,'aF') || isfield(Sys,'aFFrame')
  err = 'Sys.aF and Sys.aFFrame are no longer supported. Use Sys.B4 and Sys.B4Frame instead.';
  return
end
if isfield(Sys,'eeD')
  err = 'Sys.eeD is obsolete. Use Sys.dip instead.';
  return
end
if isfield(Sys,'Pop')
  err = 'Sys.Pop is obsolete. Use Sys.initState to specify a non-equilibrium state for the spin system.';
  return
end
% (Sys.BFrame is added internally, so it is present when reprocessing)
if isfield(Sys,'BFrame') && ~reprocessing
  err = 'Sys.BFrame is not supported. Use Sys.B1Frame, Sys.B2Frame, etc. instead.';
  return
end
if isfield(Sys,'ZeemanFreq')
  err = sprintf(['Sys.ZeemanFreq is no longer supported. Use Sys.g instead: for a Zeeman frequency nu (GHz),\n' ...
    'set Exp.Field = mhz2mt(nu*1e3) (with the default g = gfree), or Sys.g = gfree*mhz2mt(nu*1e3)/Exp.Field.']);
  return
end


% Electron spins
%-------------------------------------------------------------------------------
if ~isfield(Sys,'S')
  Sys.S = 1/2;
end
if isempty(Sys.S) || ~isnumeric(Sys.S) || ~isreal(Sys.S) || any(mod(Sys.S,1/2)) || any(Sys.S<0)
  err = 'Electron spin quantum numbers in Sys.S must be non-negative multiples of 1/2.';
  return
end
if any(Sys.S==0)
  err = 'Systems with zero spin are not allowed.';
  return
end

nElectrons = numel(Sys.S);
Sys.nElectrons = nElectrons;


% g tensor(s) (Sys.g, Sys.g_, Sys.gFrame)
%-------------------------------------------------------------------------------
if isfield(Sys,'g') && isfield(Sys,'g_')
  err = 'Both Sys.g and Sys.g_ are given. Remove one of them.';
  return
end

if isfield(Sys,'g')

  Sys.fullg = issize(Sys.g,[3*nElectrons 3]);
  if Sys.fullg
    % full g tensors
  elseif numel(Sys.g)==nElectrons
    % isotropic g factors
    Sys.g = Sys.g(:)*[1 1 1];
  elseif issize(Sys.g,[nElectrons 2])
    % two principal values (axial tensors)
    Sys.g = Sys.g(:,[1 1 2]);
  elseif issize(Sys.g,[nElectrons 3])
    % three principal values (rhombic tensors)
  elseif issize(Sys.g,[nElectrons 6])
    % symmetric tensors [xx yy zz xy xz yz]
    Sys.g = sym2full(Sys.g);
    Sys.fullg = true;
  else
    err = 'Sys.g has wrong size.';
    return
  end

elseif isfield(Sys,'g_')

  Sys.fullg = false;
  % [iso axial rhombic], supplement missing components with zeros
  if numel(Sys.g_)==nElectrons
    Sys.g_ = Sys.g_(:);
    Sys.g_(nElectrons,3) = 0;
  elseif issize(Sys.g_,[nElectrons 2])
    Sys.g_(nElectrons,3) = 0;
  elseif ~issize(Sys.g_,[nElectrons 3])
    err = 'Sys.g_ has wrong size.';
    return
  end
  for iElectron = 1:nElectrons
    g_spherical = Sys.g_(iElectron,:);
    g_cartesian = g_spherical(1) + ...
                  g_spherical(2)*[-1 -1 2] + ...
                  g_spherical(3)*[-1 +1 0];
    Sys.g(iElectron,:) = g_cartesian;
  end

else

  % Supplement g: free-electron value, or zero if Sys.Ham* fields are given
  Sys.fullg = false;
  if any(strncmp(givenFields,'Ham',3))
    Sys.g = zeros(nElectrons,3);
  else
    Sys.g = gfree*ones(nElectrons,3);
  end

end

% Euler angles for g tensor(s)
if ~isfield(Sys,'gFrame') || isempty(Sys.gFrame)
  Sys.gFrame = zeros(nElectrons,3);
else
  err = sizecheck(Sys,'gFrame',[nElectrons 3]);
  if ~isempty(err), return; end
  if Sys.fullg
    err = fullframecheck(Sys,'g');
    if ~isempty(err), return; end
  end
end


% Zero-field splittings (Sys.D, Sys.D_, Sys.DFrame)
%-------------------------------------------------------------------------------
if isfield(Sys,'D') && isfield(Sys,'D_')
  err = 'Both Sys.D and Sys.D_ are given. Remove one of them.';
  return
end

if isfield(Sys,'D')
  Sys.fullD = issize(Sys.D,[3*nElectrons 3]);
  if Sys.fullD
    % full D tensors
  elseif numel(Sys.D)==nElectrons
    % only D values
    Sys.D = Sys.D(:)*[-1/3,-1/3,+2/3];
  elseif issize(Sys.D,[nElectrons 2])
    % D and E values
    Sys.D = Sys.D(:,1)*[-1/3,-1/3,+2/3] + Sys.D(:,2)*[+1,-1,0];
  elseif issize(Sys.D,[nElectrons 3])
    % D principal values
  elseif issize(Sys.D,[nElectrons 6])
    % symmetric D tensors [xx yy zz xy xz yz]
    Sys.D = sym2full(Sys.D);
    Sys.fullD = true;
  else
    err = 'Sys.D has wrong size.';
    return
  end
elseif isfield(Sys,'D_')
  Sys.fullD = false;
  if issize(Sys.D_,[nElectrons 2])
    % [D E/D] -> principal values
    D = Sys.D_(:,1);
    E = D.*Sys.D_(:,2);
    Sys.D = D*[-1/3,-1/3,+2/3] + E*[+1,-1,0];
  else
    err = 'Sys.D_ has wrong size.';
    return
  end
else
  % Supplement D
  Sys.D = zeros(nElectrons,3);
  Sys.fullD = false;
end

% Euler angles for D tensor(s)
if ~isfield(Sys,'DFrame') || isempty(Sys.DFrame)
  Sys.DFrame = zeros(nElectrons,3);
else
  err = sizecheck(Sys,'DFrame',[nElectrons 3]);
  if ~isempty(err), return; end
  if Sys.fullD
    err = fullframecheck(Sys,'D');
    if ~isempty(err), return; end
  end
end


% High-order zero-field terms (Sys.B*)
%-------------------------------------------------------------------------------
Sys.B = [];
D_present = any(Sys.D(:));
% (ismember is slow, so it is skipped if no field starts with B)
BIdx = [];
if any(strncmp(givenFields,'B',1))
  BIdx = find(ismember(BNames,givenFields));
end
for k = BIdx
  fieldname = BNames{k};
  Bk = Sys.(fieldname);

  if k==2 && any(Bk(:)) && D_present
    err = 'Cannot use Sys.D and Sys.B2 simultaneously. Remove one of them.';
    return
  end

  if size(Bk,1)~=nElectrons
    err = sprintf('Field Sys.%s has to have %d rows, since there are %d electron spins.',fieldname,nElectrons,nElectrons);
    return
  end

  if size(Bk,2)==1
    Bk = [zeros(nElectrons,k) Bk(:) zeros(nElectrons,k)];
  elseif size(Bk,2)==2*k+1
    % full form
  else
    err = sprintf('Field Sys.%s has %d columns, but %d are required.',fieldname,size(Bk,2),2*k+1);
    return
  end

  if any(~isreal(Bk))
    err = sprintf('Field Sys.%s contains complex numbers. Only real values are allowed.',fieldname);
    return
  end

  Sys.(fieldname) = Bk;
  Sys.B{k} = Bk;

  frameField = BFrameNames{k};
  if isfield(Sys,frameField) && any(Sys.(frameField)(:)~=0)
    err = sizecheck(Sys,frameField,[nElectrons 3]);
    if ~isempty(err), return; end
    Sys.BFrame{k} = Sys.(frameField);
  else
    Sys.BFrame{k} = zeros(nElectrons,3);
  end

end


% Electron-electron couplings (Sys.ee, Sys.J, Sys.dvec, Sys.dip, Sys.eeFrame)
%-------------------------------------------------------------------------------
if ~isfield(Sys,'fullee'), Sys.fullee = false; end
if nElectrons>1 && ~reprocessing

  eeMatrix = isfield(Sys,'ee') && ~isempty(Sys.ee);
  JdD = (isfield(Sys,'J') && ~isempty(Sys.J)) || ...
        (isfield(Sys,'dvec') && ~isempty(Sys.dvec)) || ...
        (isfield(Sys,'dip') && ~isempty(Sys.dip));

  if ~eeMatrix && ~JdD
    err = 'Spin system contains 2 or more electron spins, but coupling terms are missing (ee; or J, dip, dvec)!';
    return
  end

  if eeMatrix && JdD
    err = 'Both Sys.ee and (Sys.J,Sys.dip,Sys.dvec) are given - use only one or the other!';
    return
  end

  nElPairs = nElectrons*(nElectrons-1)/2;

  if eeMatrix
    % Bilinear coupling defined via Sys.ee

    % Expand isotropic couplings into 3 equal principal values
    if numel(Sys.ee)==nElPairs
      Sys.ee = Sys.ee(:)*[1 1 1];
    end

    % Expand symmetric matrices [xx yy zz xy xz yz] to full matrices
    if issize(Sys.ee,[nElPairs 6])
      Sys.ee = sym2full(Sys.ee);
    end

    Sys.fullee = issize(Sys.ee,[3*nElPairs,3]);
    if ~Sys.fullee
      err = sizecheck(Sys,'ee',[nElPairs 3]);
      if ~isempty(err), return; end
    end

  else
    % Bilinear coupling defined via J, dip, and dvec
    % J:    isotropic exchange +J*S1*S2
    % dip:  dipolar coupling
    %        - 1 value: axial component
    %        - 2 values: axial and rhombic component
    %        - 3 values: principal values of dipolar tensor
    % dvec: antisymmetric exchange dvec.(S1xS2)

    % Size check on list of isotropic exchange coupling constants
    if ~isfield(Sys,'J') || isempty(Sys.J), Sys.J = zeros(nElPairs,1); end
    Sys.J = Sys.J(:);
    err = sizecheck(Sys,'J',[nElPairs 1]);
    if ~isempty(err), return; end

    % Size check on list of antisymmetric exchange vectors
    if ~isfield(Sys,'dvec') || isempty(Sys.dvec), Sys.dvec = zeros(nElPairs,3); end
    err = sizecheck(Sys,'dvec',[nElPairs,3]);
    if ~isempty(err), return; end

    % Size check on dipolar tensor diagonals
    if ~isfield(Sys,'dip') || isempty(Sys.dip), Sys.dip = zeros(nElPairs,3); end
    if numel(Sys.dip)==nElPairs
      Sys.dip = Sys.dip(:);
    end
    if size(Sys.dip,1)~=nElPairs
      err = sprintf('Sys.dip must contain %d rows, since there are %d unique pairs of electron spins.',nElPairs,nElPairs);
      return
    end

    % Convert axial/rhombic components to principal values
    switch size(Sys.dip,2)
      case 1
        Sys.dip = Sys.dip*[1 1 -2];
      case 2
        Sys.dip = Sys.dip(:,1)*[1 1 -2] + Sys.dip(:,2)*[+1 -1 0];
      case 3
        % Remove isotropic component to guarantee zero traces of dipolar tensors
        Sys.dip = Sys.dip - mean(Sys.dip,2);
      otherwise
        err = 'Sys.dip must contain 1, 2, or 3 columns.';
        return
    end

    % Combine (Sys.J,Sys.dip,Sys.dvec) into Sys.ee: full matrices if dvec is
    % nonzero, otherwise principal values
    Sys.fullee = any(Sys.dvec(:)~=0);
    if Sys.fullee
      idx = 1:3;
      for iPair = 1:nElPairs
        J = Sys.J(iPair);
        d = Sys.dvec(iPair,:);
        ee = J*eye(3) + ...
          [0 d(3) -d(2); -d(3) 0 d(1); d(2) -d(1) 0] + ...
          diag(Sys.dip(iPair,:));
        Sys.ee(idx,:) = ee;
        idx = idx + 3;
      end
    else
      Sys.ee = Sys.J + Sys.dip;
    end

  end

  % Euler angles for ee tensor(s)
  % (full matrices built from J, dip and dvec can be combined with eeFrame)
  if ~isfield(Sys,'eeFrame') || isempty(Sys.eeFrame)
    Sys.eeFrame = zeros(nElPairs,3);
  else
    err = sizecheck(Sys,'eeFrame',[nElPairs 3]);
    if ~isempty(err), return; end
    if eeMatrix && Sys.fullee
      err = fullframecheck(Sys,'ee');
      if ~isempty(err), return; end
    end
  end

end


% Isotropic biquadratic exchange (Sys.ee2)
%-------------------------------------------------------------------------------
if nElectrons>1

  nElPairs = nElectrons*(nElectrons-1)/2;
  if ~isfield(Sys,'ee2') || isempty(Sys.ee2)
    Sys.ee2 = zeros(nElPairs,1);
  else
    Sys.ee2 = Sys.ee2(:);
  end
  err = sizecheck(Sys,'ee2',[nElPairs 1]);
  if ~isempty(err), return; end

end


% Orbital angular momentum (Sys.L, Sys.soc, Sys.gL, Sys.CF*)
%-------------------------------------------------------------------------------
% (ismember is slow, so it is skipped if no field starts with CF)
CFIdx = [];
if any(strncmp(givenFields,'CF',2))
  CFIdx = find(ismember(CFNames,givenFields));
end
if isfield(Sys,'L') && ~isempty(Sys.L)
  if ~isreal(Sys.L) || any(mod(Sys.L,1)) || any(Sys.L<0)
    err = 'Orbital angular momentum in Sys.L must be nonnegative integers.';
    return
  end
  if numel(Sys.L)~=nElectrons
    err = 'Sys.L and Sys.S must have the same number of elements.';
    return
  end
  if ~isfield(Sys,'soc')
    err = 'Sys.L is given, but no spin-orbit coupling is defined in Sys.soc.';
    return
  end
  if isempty(Sys.soc) || any(~isreal(Sys.soc))
    err = 'Spin-orbit coupling in soc must be real numbers.';
    return
  end
  if size(Sys.soc,1)~=nElectrons
    if issize(Sys.soc,[1,nElectrons])
      Sys.soc = Sys.soc.';
    else
      err = 'Number of spin-orbit couplings in Sys.soc must match number of spins in Sys.S.';
      return
    end
  end
  if ~isfield(Sys,'gL')
    Sys.gL = ones(nElectrons,1);
  else
    if length(Sys.gL)~=nElectrons
      err ='Number of orbital g factors must match number of orbital angular momenta!';
      return
    end
    if isempty(Sys.gL) || any(~isreal(Sys.gL))
      err = 'Orbital g factors in Sys.gL must be real numbers.';
      return
    end
  end
  for k = CFIdx
    fieldname = CFNames{k};
    CFk = Sys.(fieldname);

    if size(CFk,1)~=nElectrons
      err = sprintf('Field Sys.%s has to have %d rows, since there are %d orbital angular momenta.',fieldname,nElectrons,nElectrons);
      return
    end

    if size(CFk,2)==1
      CFk = [zeros(nElectrons,k) CFk(:) zeros(nElectrons,k)];
    elseif size(CFk,2)~=2*k+1
      err = sprintf('Field Sys.%s has %d columns, but %d are required.',fieldname,size(CFk,2),2*k+1);
      return
    end
    Sys.(fieldname) = CFk;
  end
else
  if isfield(Sys,'gL') && ~isempty(Sys.gL)
    err = 'Sys.gL is given, but Sys.L is missing. Specify Sys.L.';
    return
  end
  if isfield(Sys,'soc') && ~isempty(Sys.soc)
    err = 'Sys.soc is given, but Sys.L is missing. Specify Sys.L.';
    return
  end
  for k = CFIdx
    if ~isempty(Sys.(CFNames{k}))
      err = sprintf('Sys.%s is given, but Sys.L is missing. Specify Sys.L.',CFNames{k});
      return
    end
  end
  Sys.L = [];
  Sys.gL = [];
end
Sys.nL = numel(Sys.L);


% Higher-order Zeeman terms (Sys.Ham*)
%-------------------------------------------------------------------------------
Sys.MO_present = false;
if any(strncmp(givenFields,'Ham',3))
  Hamstr = cell(9,9,17);
  for lB = 8:-1:0
    for lS = 8:-1:0
      lmin = abs(lB-lS);
      for l = (lB+lS):-1:lmin
        Hamstr{lB+1,lS+1,(l-lmin)+1} = sprintf('Ham%i%i%i',lB,lS,l);
      end
    end
    Bstr{lB+1} = ['B',num2str(lB)];
  end
  field = isfield(Sys,Hamstr);
  if any(field(:))
    Sys.MO_present = true;

    % Check for conflicts with D and Bk
    lB0 = field(1,:,:);
    if any(lB0(:))
      if D_present && field(1,3,1)
        err = 'Cannot use Sys.D and Sys.Ham022 simultaneously. Remove one of them.';
        return
      end
      if any(squeeze(field(1,:,1)).*isfield(Sys,Bstr))
        err = 'Cannot use higher order operators and corresponding general parameters simultaneously. Remove one of them.';
        return
      end
    end
    % Check for conflicts with g
    lB1 = field(2,2,:);
    if any(lB1(:)) && any(Sys.g(:))
      err = 'Cannot use Sys.g and Sys.Ham112 or Sys.Ham110 simultaneously. Remove one of them.';
      return
    end
    % Expand to 2l+1 columns
    idxHam = find(field);
    [rowsub, colsub, pagsub] = ind2sub([9,9,17], idxHam);
    l = pagsub - 1 + abs(rowsub-colsub);
    for n = 1:numel(idxHam)
      str = Hamstr{idxHam(n)};
      if issize(Sys.(str),[nElectrons,1])
        Sys.(str) = [zeros(nElectrons,l(n)), Sys.(str),zeros(nElectrons,l(n))];
      else
        if ~issize(Sys.(str),[nElectrons,2*l(n)+1])
          if ~issize(Sys.(str),[2*l(n)+1,1]) || nElectrons~=1
            err = sprintf('Sys.%s has wrong size!',str);
            return
          else
            Sys.(str) = Sys.(str).';
          end
        end
      end
    end
  end
end


% Nuclear spins (Sys.Nucs, Sys.n, Sys.gnscale)
%-------------------------------------------------------------------------------
if ~isfield(Sys,'Nucs')
  Sys.Nucs = '';
end

if isempty(Sys.Nucs)
  nucFields = {'A','A_','AFrame','Q','QFrame','sigma','sigmaFrame'};
  for f = 1:numel(nucFields)
    if isfield(Sys,nucFields{f}) && ~isempty(Sys.(nucFields{f}))
      err = sprintf('Sys.%s is given, but no nucleus is specified in Sys.Nucs.',nucFields{f});
      return
    end
  end
end

if ~isempty(Sys.Nucs)
  Sys.Nucs = nucstring2list(Sys.Nucs);
end

[I,gn] = nucdata(Sys.Nucs);

Sys.I = I;
Sys.gn = gn;
nNuclei = numel(I);
Sys.nNuclei = nNuclei;

if isfield(Sys,'n')
  if isempty(Sys.n), Sys.n = ones(1,nNuclei); end
  err = sizecheck(Sys,'n',[1 nNuclei]);
  if ~isempty(err), return; end
else
  Sys.n = ones(1,nNuclei);
end

if ~isfield(Sys,'gnscale') || isempty(Sys.gnscale)
  Sys.gnscale = ones(1,nNuclei);
elseif numel(Sys.gnscale)==nNuclei
  Sys.gnscale = Sys.gnscale(:).';
else
  err = sprintf('Sys.gnscale must contain one value per nucleus (%d nuclei given).',nNuclei);
  return
end


% Chemical shielding tensor (Sys.sigma, Sys.sigmaFrame)
%-------------------------------------------------------------------------------
if isfield(Sys,'sigma')

  Sys.fullsigma = nNuclei>0 && issize(Sys.sigma,[3*nNuclei 3]);
  if Sys.fullsigma
    % full tensors
  elseif numel(Sys.sigma)==nNuclei
    % isotropic tensors
    Sys.sigma = Sys.sigma(:)*[1 1 1];
  elseif issize(Sys.sigma,[nNuclei 2])
    % two principal values per tensor
    Sys.sigma = Sys.sigma(:,[1 1 2]);
  elseif issize(Sys.sigma,[nNuclei 3])
    % three principal values per tensor
  elseif issize(Sys.sigma,[nNuclei 6])
    % symmetric tensors [xx yy zz xy xz yz]
    Sys.sigma = sym2full(Sys.sigma);
    Sys.fullsigma = true;
  else
    err = 'Sys.sigma has wrong size.';
    return
  end

else

  % Supplement sigma (1 = no shielding)
  Sys.fullsigma = false;
  Sys.sigma = ones(nNuclei,3);

end

% Euler angles for sigma tensor(s)
if ~isfield(Sys,'sigmaFrame') || isempty(Sys.sigmaFrame)
  Sys.sigmaFrame = zeros(nNuclei,3);
else
  err = sizecheck(Sys,'sigmaFrame',[nNuclei 3]);
  if ~isempty(err), return; end
  if Sys.fullsigma
    err = fullframecheck(Sys,'sigma');
    if ~isempty(err), return; end
  end
end


% Hyperfine couplings (Sys.A, Sys.A_, Sys.AFrame)
%-------------------------------------------------------------------------------
Sys.fullA = false;
if nNuclei>0

  if ~isfield(Sys,'A') && ~isfield(Sys,'A_')
    err = sprintf('No hyperfine tensors A given for the %d electron spins and %d nuclei in the system!',nElectrons,nNuclei);
    return
  end
  if isfield(Sys,'A') && isfield(Sys,'A_')
    err = 'Both Sys.A and Sys.A_ are given. Remove one of them.';
    return
  end

  % Spherical representation  [aiso T rho]
  if isfield(Sys,'A_')

    if issize(Sys.A_,[1 nNuclei]) && nElectrons==1
      % Allow one-row syntax for one electron spin
      Sys.A_ = Sys.A_.';
    end
    if issize(Sys.A_,[nNuclei,nElectrons])
      % Expand aiso to [aiso 0 0]
      A_ = zeros(nNuclei,3*nElectrons);
      A_(:,1:3:end) = Sys.A_;
      Sys.A_ = A_;
    elseif issize(Sys.A_,[nNuclei,2*nElectrons])
      % Expand [aiso T] to [aiso T 0]
      A_ = zeros(nNuclei,3*nElectrons);
      A_(:,1:3:end) = Sys.A_(:,1:2:end);
      A_(:,2:3:end) = Sys.A_(:,2:2:end);
      Sys.A_ = A_;
    elseif ~issize(Sys.A_,[nNuclei,3*nElectrons])
      err = 'Sys.A_ has wrong size.';
      return
    end

    % Convert to cartesian
    idx = 1:3;
    for iElectron = 1:nElectrons
      for iNucleus = 1:nNuclei
        A_spherical = Sys.A_(iNucleus,idx);
        A_cartesian = A_spherical(1) + [-1 -1 2]*A_spherical(2) + [-1 +1 0]*A_spherical(3);
        Sys.A(iNucleus,idx) = A_cartesian;
      end
      idx = idx + 3;
    end
    Sys = rmfield(Sys,'A_');  % a spin system with both A and A_ is invalid

  else

    % Cartesian representation  [Ax Ay Az]
    if ~isnumeric(Sys.A)
      err = 'Sys.A must be a numeric array.';
      return
    end

    if issize(Sys.A,[3*nNuclei,3*nElectrons])
      % Full A matrices
      Sys.fullA = true;
    elseif issize(Sys.A,[1 nNuclei])
      % Allow one-row syntax for one electron spin
      if nElectrons==1
        Sys.A = Sys.A(:)*[1 1 1];
      else
        err = 'Size of Sys.A matrix is inconsistent with number of electrons and nuclei.';
        return
      end
    elseif issize(Sys.A,[nNuclei,nElectrons])
      % Expand isotropic A into 3 equal principal values
      Sys.A = kron(Sys.A,[1 1 1]);
    elseif issize(Sys.A,[nNuclei,2*nElectrons])
      % Expand axial A into 3 principal values
      idx = [1 1 2];
      for k = 2:nElectrons
        idx = [idx, 2*k-[1 1 0]];  %#ok
      end
      Sys.A = Sys.A(:,idx);
    elseif issize(Sys.A,[nNuclei,3*nElectrons])
      % Three principal values for each A tensor given
    elseif issize(Sys.A,[nNuclei,6*nElectrons])
      % Symmetric A matrices [xx yy zz xy xz yz]
      Sys.A = sym2full(Sys.A);
      Sys.fullA = true;
    else
      err = sprintf('Size of Sys.A (%dx%d) is inconsistent with number of nuclei (%d) and electrons (%d).',size(Sys.A,1),size(Sys.A,2),nNuclei,nElectrons);
      return
    end

  end

  % Euler angles for A tensor(s)
  if ~isfield(Sys,'AFrame') || isempty(Sys.AFrame)
    Sys.AFrame = zeros(nNuclei,3*nElectrons);
  else
    err = sizecheck(Sys,'AFrame',[nNuclei,3*nElectrons]);
    if ~isempty(err), return; end
    if Sys.fullA
      err = fullframecheck(Sys,'A');
      if ~isempty(err), return; end
    end
  end

end


% Nuclear quadrupole interaction (Sys.Q, Sys.QFrame)
%-------------------------------------------------------------------------------
Sys.fullQ = false;
if nNuclei>0

  if ~isfield(Sys,'Q')

    Sys.Q = zeros(nNuclei,3);

  else

    if issize(Sys.Q,[nNuclei 6])
      % Expand symmetric Q matrices [xx yy zz xy xz yz] to full matrices
      Sys.Q = sym2full(Sys.Q);
    end
    Sys.fullQ = issize(Sys.Q,[3*nNuclei 3]);
    if ~Sys.fullQ
      % Supplement eta=0 if not given
      if numel(Sys.Q)==nNuclei
        Sys.Q = Sys.Q(:);
        Sys.Q(:,2) = 0;
      end
      % Convert eeqQ,eta -> principal values
      if issize(Sys.Q,[nNuclei,2])
        for iN = 1:nNuclei
          I = Sys.I(iN);
          if I<1
            Sys.Q(iN,1:3) = 0;
          else
            eeqQh = Sys.Q(iN,1); % eeqQ/h, in MHz
            eta = Sys.Q(iN,2);
            Sys.Q(iN,1:3) = eeqQh/(4*I*(2*I-1)) * [-1+eta, -1-eta, 2];
          end
        end
      end

      err = sizecheck(Sys,'Q',[nNuclei,3]);
      if ~isempty(err), return; end
    end

  end

  % Full Q matrices must be symmetric
  if Sys.fullQ
    for iNuc = 1:nNuclei
      Q_ = Sys.Q(3*(iNuc-1)+(1:3),:);
      if norm(Q_-Q_.')/norm(Q_)>1e-5
        err = 'Sys.Q contains asymmetric full Q matrix. Only symmetric Q matrices are allowed.';
        return
      end
    end
  end

  % Euler angles for Q tensor(s)
  if ~isfield(Sys,'QFrame') || isempty(Sys.QFrame)
    Sys.QFrame = zeros(nNuclei,3);
  else
    err = sizecheck(Sys,'QFrame',[nNuclei 3]);
    if ~isempty(err), return; end
    if Sys.fullQ
      err = fullframecheck(Sys,'Q');
      if ~isempty(err), return; end
    end
  end

end


% Nuclear-nuclear couplings (Sys.nn, Sys.nnFrame)
%-------------------------------------------------------------------------------
Sys.fullnn = false;
if nNuclei<2

  if isfield(Sys,'nn') && ~isempty(Sys.nn) && any(Sys.nn(:))
    err = 'Nuclear-nuclear couplings specified in Sys.nn, but fewer than two nuclei given.';
    return
  end

else

  nNucPairs = nNuclei*(nNuclei-1)/2;

  if isfield(Sys,'nn') && ~isempty(Sys.nn) && any(Sys.nn(:))

    % Expand isotropic couplings into 3 equal principal values
    if numel(Sys.nn)==nNucPairs
      Sys.nn = Sys.nn(:)*[1 1 1];
    end

    % Expand symmetric matrices [xx yy zz xy xz yz] to full matrices
    if issize(Sys.nn,[nNucPairs 6])
      Sys.nn = sym2full(Sys.nn);
    end

    % Size checks for Sys.nn
    Sys.fullnn = issize(Sys.nn,[3*nNucPairs,3]);
    if ~Sys.fullnn
      err = sizecheck(Sys,'nn',[nNucPairs 3]);
      if ~isempty(err), return; end
    end

  else
    Sys.nn = zeros(nNucPairs,3);
    Sys.nnFrame = zeros(nNucPairs,3);
  end

  % Euler angles for nn tensor(s)
  if ~isfield(Sys,'nnFrame') || isempty(Sys.nnFrame)
    Sys.nnFrame = zeros(nNucPairs,3);
  else
    err = sizecheck(Sys,'nnFrame',[nNucPairs 3]);
    if ~isempty(err), return; end
    if Sys.fullnn
      err = fullframecheck(Sys,'nn');
      if ~isempty(err), return; end
    end
  end

end


% Remove spin-zero nuclei
%-------------------------------------------------------------------------------
rmv = Sys.I==0;

if any(rmv)

  Sys.Nucs(rmv) = [];
  Sys.I(rmv) = [];
  Sys.gn(rmv) = [];
  Sys.nNuclei = numel(Sys.gn);
  Sys.gnscale(rmv) = [];
  Sys.n(rmv) = [];
  if isfield(Sys,'NucsIdx') && numel(Sys.NucsIdx)==numel(rmv)
    Sys.NucsIdx(rmv) = [];
  end

  if Sys.fullA
    rmvfull = logical(kron(rmv(:),true(3,1)));
    Sys.A(rmvfull,:) = [];
  else
    Sys.A(rmv,:) = [];
  end
  Sys.AFrame(rmv,:) = [];

  if Sys.fullQ
    rmvfull = logical(kron(rmv(:),true(3,1)));
    Sys.Q(rmvfull,:) = [];
  else
    Sys.Q(rmv,:) = [];
  end
  Sys.QFrame(rmv,:) = [];

  if Sys.fullsigma
    rmvfull = logical(kron(rmv(:),true(3,1)));
    Sys.sigma(rmvfull,:) = [];
  else
    Sys.sigma(rmv,:) = [];
  end
  Sys.sigmaFrame(rmv,:) = [];

  % Remove all nucleus-nucleus couplings involving a removed nucleus
  % (pairs are ordered lexicographically, as given by nchoosek)
  if nNuclei>=2
    pairs = nchoosek(1:nNuclei,2);
    rmvPair = rmv(pairs(:,1)) | rmv(pairs(:,2));
    if Sys.fullnn
      rmvfull = logical(kron(rmvPair(:),true(3,1)));
      Sys.nn(rmvfull,:) = [];
    else
      Sys.nn(rmvPair,:) = [];
    end
    Sys.nnFrame(rmvPair,:) = [];
  end

  % Reset full-matrix flags if no tensors are left
  if Sys.nNuclei==0
    Sys.fullA = false;
    Sys.fullQ = false;
    Sys.fullsigma = false;
  end
  if Sys.nNuclei<2
    Sys.fullnn = false;
  end

end


% List of spins and state space dimension
%-------------------------------------------------------------------------------
Sys.Spins = [Sys.S(:); Sys.I(:); Sys.L(:)].';
Sys.nStates = prod(2*Sys.Spins+1);


% Convolution line widths (Sys.lw, Sys.lwpp, Sys.lwEndor)
%-------------------------------------------------------------------------------
lwFields = {'lw','lwpp','lwEndor'};
for k = 1:numel(lwFields)
  f = lwFields{k};
  if ~isfield(Sys,f) || isempty(Sys.(f)), Sys.(f) = [0 0]; end
  if isscalar(Sys.(f)), Sys.(f)(2) = 0; end
  if ~issize(Sys.(f),[1 2])
    err = sprintf('Sys.%s has wrong size.',f);
    return
  end
  if any(Sys.(f)<0)
    err = sprintf('Sys.%s cannot be negative.',f);
    return
  end
end

% Convert Sys.lwpp to Sys.lw (the latter is used internally)
if any(Sys.lwpp)
  if any(Sys.lw)
    err = 'Sys.lw and Sys.lwpp cannot be used simultaneously.';
    return
  end
  Sys.lw = Sys.lwpp .* [sqrt(2*log(2)), sqrt(3)];
  Sys.lwpp = [0 0];
end


% Anisotropic Gaussian line width (Sys.lwAnisoG, older name Sys.HStrain)
%-------------------------------------------------------------------------------
if isfield(Sys,'HStrain')
  if isfield(Sys,'lwAnisoG')
    err = 'Sys.lwAnisoG and Sys.HStrain cannot be used simultaneously. Use Sys.lwAnisoG only.';
    return
  end
  warning('EasySpin:HStrainRenamed',...
    ['Sys.HStrain has been renamed to Sys.lwAnisoG, and its value is used as Sys.lwAnisoG. ',...
     'Sys.HStrain will be removed in a future release. Use Sys.lwAnisoG instead.']);
  Sys.lwAnisoG = Sys.HStrain;
  Sys = rmfield(Sys,'HStrain');
end
if ~isfield(Sys,'lwAnisoG') || isempty(Sys.lwAnisoG)
  Sys.lwAnisoG = zeros(1,3);
end
p = Sys.lwAnisoG;
if ~isnumeric(p) || ~isreal(p) || ~isrow(p) || numel(p)>3
  err = 'Sys.lwAnisoG must be a scalar or a row vector with 2 or 3 elements.';
  return
end
if any(p<0)
  err = 'Sys.lwAnisoG must contain nonnegative values.';
  return
end
if isscalar(p), p = p([1 1 1]); end
if numel(p)==2, p = p([1 1 2]); end
Sys.lwAnisoG = p;


% Strains (Sys.StrainPars, Sys.StrainFWHM, Sys.StrainCorr, Sys.StrainModes)
%-------------------------------------------------------------------------------
% When reprocessing (after removal of nuclei), the strain data is kept.
if ~reprocessing || ~isfield(Sys,'StrainData')
  [Sys.StrainData,err] = strains_setup(SysIn,Sys);
  if ~isempty(err), return; end
end


% Non-equilibrium state (Sys.initState)
%-------------------------------------------------------------------------------
if ~isfield(Sys,'initState')
  Sys.initState = [];
end
if ~isempty(Sys.initState)

  if iscell(Sys.initState)
    % Cell input with format Sys.initState = {densitymatrix,'basis'} or {popvector,'basis'}
    if numel(Sys.initState)~=2
      err = 'Sys.initState must be a cell array with two elements, {state,basis}.';
      return
    end

    % Density matrix or population vector and basis input
    initState = Sys.initState{1};
    initStateBasis = Sys.initState{2};

    % Check validity of basis keyword
    if ~ischar(initStateBasis) || ...
        ~any(strcmp(initStateBasis,{'uncoupled','coupled','eigen','zerofield','xyz'}))
      err = 'The basis specified in Sys.initState must be either ''zerofield'', ''xyz'', ''eigen'', ''coupled'' or ''uncoupled''.';
      return
    end

    % Check if input is density matrix or population vector
    [sz1,sz2] = size(initState);
    if sz1~=sz2 && ~isvector(initState)
      err = 'A density matrix or a population vector must be specified within Sys.initState.';
      return
    end

    % Conversion between bases
    switch initStateBasis
      case 'coupled'

        % Conversion from coupled to uncoupled basis
        if Sys.nElectrons~=2
          err = 'Sys.initState in the coupled basis is only available for systems with two electron spins.';
          return
        end
        C2U = cgmatrix(Sys.S(1),Sys.S(2))';
        nElectronStates = size(C2U,1);
        validDims = unique([nElectronStates Sys.nStates]);
        if ~any(max([sz1 sz2])==validDims)
          validDimsStr = strjoin(arrayfun(@num2str,validDims,'UniformOutput',false),' or ');
          err = sprintf('Sys.initState in the coupled basis must have dimension %s.',validDimsStr);
          return
        end
        if max([sz1 sz2])~=nElectronStates
          C2U = kron(C2U,eye(Sys.nStates/nElectronStates));
        end
        if sz1==sz2
          % Transform density matrix from coupled to the uncoupled basis
          initState = C2U*initState*C2U';
        else
          % Get density matrix in uncoupled basis for population vector given in the coupled basis
          initState = C2U*diag(initState)*C2U';
        end
        initStateBasis = 'uncoupled';

      case 'xyz'

        % Conversion from xyz to uncoupled basis
        if ~isequal(Sys.S,1)
          err = 'Sys.initState population input with ''xyz'' basis only allowed for triplet states (Sys.S = 1).';
          return
        end
        if numel(initState)~=3
          err = 'Sys.initState population input with ''xyz'' basis requires three population values [px py pz].';
          return
        end

        % Tx, Ty and Tz in uncoupled basis
        Tx = (1/sqrt(2))*[1;0;-1];
        Ty = (1/sqrt(2))*[1;0;1];
        Tz = [0;1;0];
        ZFStates = [Tx Ty Tz];

        if any(Sys.DFrame)
          D = wignerd(1,Sys.DFrame(1),Sys.DFrame(2),Sys.DFrame(3));
          ZFStates = D*ZFStates;
        end

        initState = ZFStates*diag(initState)*ZFStates';
        initStateBasis = 'uncoupled';

      case 'eigen'

        % Convert population vector to density matrix for populations provided in eigenbasis
        if isvector(initState)
          initState = diag(initState);
        end

    end

  elseif isnumeric(Sys.initState)
    % Density matrix in uncoupled basis (default EasySpin basis)
    initState = Sys.initState;
    [sz1,sz2] = size(initState);
    if sz1~=sz2
      err = 'Sys.initState called with a population vector requires a basis specification in the format Sys.initState = {popvec,''basis''}.';
      return
    end
    initStateBasis = 'uncoupled';

  elseif ischar(Sys.initState)
    % Shorthand notation for common situations

    if strcmp(Sys.initState,'singlet')
      % Singlet state (e.g. singlet-born spin-correlated radical pair)
      if Sys.nElectrons~=2 || Sys.S(1)~=Sys.S(2)
        err = 'Sys.initState = ''singlet'' is only available for systems of two identical electron spins.';
        return
      end
      S = cgmatrix(Sys.S(1),Sys.S(2),0).';
      initState = S*S';
      initStateBasis = 'uncoupled';
    elseif strcmp(Sys.initState,'T0')
      % T0 populated triplet state
      if ~isequal(Sys.S,1)
        err = 'Sys.initState = ''T0'' is only available for triplet states (Sys.S = 1).';
        return
      end
      initState = diag([0 1 0]);
      initStateBasis = 'eigen';
    else
      err = 'String input for initial state not yet supported for selected spin system and initial state.';
      return
    end

  else

    err = 'Invalid input for Sys.initState. Check documentation for details.';
    return

  end

  Sys.initState = {initState,initStateBasis};

end


% Optical transition dipole moment (Sys.tdm)
%-------------------------------------------------------------------------------
if ~isfield(Sys,'tdm')
  Sys.tdm = [];
end
if ~isempty(Sys.tdm)
  if ischar(Sys.tdm)
    Sys.tdm = letter2vec(Sys.tdm);
  elseif numel(Sys.tdm)==3
    if ~any(Sys.tdm)
      err = 'Sys.tdm cannot be a zero vector.';
      return
    end
    Sys.tdm = Sys.tdm(:)/norm(Sys.tdm(:));
  elseif numel(Sys.tdm)==2
    Sys.tdm = ang2vec(Sys.tdm(1),Sys.tdm(2));
  else
    err = 'Sys.tdm must be a letter designating a direction, a 3-vector, or an array with two angles.';
    return
  end
end


% Diffusion tensor (Sys.tcorr, Sys.logtcorr, Sys.Diff, Sys.logDiff, Sys.DiffFrame)
%-------------------------------------------------------------------------------
% Rotational correlation time, rotational diffusion rate
fields = {'Diff','logDiff','tcorr','logtcorr'};
for k = 1:numel(fields)
  if isfield(Sys,fields{k})
    if numel(Sys.(fields{k}))>3
      err = sprintf('Sys.%s must have 1, 2, or 3 elements.',fields{k});
      return
    end
  end
end
% Euler angles for diffusion tensor
if isfield(Sys,'DiffFrame')
  err = sizecheck(Sys,'DiffFrame',[1 3]);
  if ~isempty(err), return; end
end


fullSys = Sys;
fullSys.processed = true;

end
%@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@


%-------------------------------------------------------------------------------
function ok = issize(A,siz)
ok = isequal(size(A),siz);
end

%-------------------------------------------------------------------------------
function err = sizecheck(Sys,FieldName,siz)
ok = isequal(size(Sys.(FieldName)),siz);
if ok
  err = '';
else
  err = sprintf('Spin system field %s has wrong size for the given spins.',FieldName);
end
end

%-------------------------------------------------------------------------------
% Full matrices are taken as given, so tilt angles are not allowed with them
function err = fullframecheck(Sys,Field)
FrameField = [Field 'Frame'];
if any(Sys.(FrameField)(:))
  err = sprintf('Sys.%s contains full matrices, which cannot be combined with nonzero Sys.%s. Either give principal values in Sys.%s, or remove Sys.%s.',Field,FrameField,Field,FrameField);
else
  err = '';
end
end

%-------------------------------------------------------------------------------
% Convert symmetric matrices given as [xx yy zz xy xz yz] to full 3x3 matrices.
% T is n x 6m, M is 3n x 3m: each 6-element block is expanded to a 3x3 block.
function M = sym2full(T)
nRows = size(T,1);
nBlocks = size(T,2)/6;
M = zeros(3*nRows,3*nBlocks);
for r = 1:nRows
  for b = 1:nBlocks
    v = T(r,6*(b-1)+(1:6));
    M(3*(r-1)+(1:3),3*(b-1)+(1:3)) = ...
      [v(1) v(4) v(5); v(4) v(2) v(6); v(5) v(6) v(3)];
  end
end
end

%-------------------------------------------------------------------------------
function err = frames_obsoletemsg(Sys)
oldFields = {'gpa', 'Dpa', 'eepa', 'Apa', 'Qpa'};
correctFields = {'gFrame','DFrame','eeFrame','AFrame','QFrame'};
err = '';
given = isfield(Sys,oldFields);
if any(given)
  k = find(given,1);
  err = sprintf('Sys.%s is no longer supported. To specify a tensor orientation, use Sys.%s instead.',...
    oldFields{k},correctFields{k});
end
end

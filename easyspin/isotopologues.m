% isotopologues   Generate list of isotopologues
%
%    isotopologues(NucList)
%    isotopologues(NucList,nEquiv)
%    isotopologues(NucList,nEquiv,Abundances)
%    isotopologues(NucList,nEquiv,Abundances,relThreshold)
%    isotopologues(Sys)
%    isotopologues(Sys,relThreshold)
%    out = ...
%
%    Computes all possible isotopologues of the given list of nuclei or
%    elements, including their abundances.
%
%    Input:
%      NucList       list of isotopes or elements
%                       e.g. 'Cu', '63Cu,N,N', 'H,H,C,C'
%      nEquiv        number of equivalent nuclei (default: 1 for each
%                       nucleus in NucList)
%                       e.g. [1 4] for 'Cu,N'
%      Abundances    cell array of nuclear abundances
%      relThreshold  isotopologue abundance threshold, relative to
%                       abundance of most abundant isotopologue
%                       (between 0 and 1, default 1e-4)
%
%    out                 structure array containing a list of all isotopologues
%       out(k).Nucs      string with list of isotopes
%       out(k).weight    overall absolute abundance
%       out(k).n         number of equivalent nuclei
%
%    If out is not requested, the list of isotopologues is displayed.

function varargout = isotopologues(varargin)

if nargin==0, help(mfilename); return; end

SysInput = isstruct(varargin{1});

% Internal settings
%------------------------------------------------------------------
%#ok<*AGROW>
%#ok<*UNRCH>
defaultAbundanceThreshold = 1e-4;
consolidateNonmagneticIsotopes = true;
Debug = false;


% Parameters
%------------------------------------------------------------------
if SysInput
  Sys = varargin{1};
  relAbundanceThreshold = defaultAbundanceThreshold;
  if nargin==2
    relAbundanceThreshold = varargin{2};
  elseif nargin>2
    error('At most two inputs possible when a spin system is given.');
  end
  
  NucList = '';
  if isfield(Sys,'Nucs')
    NucList = Sys.Nucs;
  end
  nEquiv = [];
  if isfield(Sys,'n')
    nEquiv = Sys.n;
  end
  Abundances = [];
  if isfield(Sys,'Abund')
    Abundances = Sys.Abund;
  end
  
else
  Sys = [];
  NucList = varargin{1};
  nEquiv = [];
  Abundances = [];
  relAbundanceThreshold = defaultAbundanceThreshold;
  if nargin>=2, nEquiv = varargin{2}; end
  if nargin>=3, Abundances = varargin{3}; end
  if nargin==4, relAbundanceThreshold = varargin{4}; end
  if nargin>4
    error('At most four inputs are possible.');
  end

end

if relAbundanceThreshold<0 || relAbundanceThreshold>1
  error('relThreshold must be between 0 and 1.');
end

if ~ischar(NucList) && ~isstring(NucList)
  if SysInput
    error('List of nuclei in Sys.Nucs must be a string (e.g. ''Cu,Cl,H,H'').');
  else
    error('List of nuclei must be a string (e.g. ''Cu,Cl,H,H'').');
  end
end


% Special case: no nuclei
%===============================================================================
if isempty(NucList)
  if nargout==0
    if SysInput && isfield(Sys,'weight') && ~isempty(Sys.weight)
      absWeight = Sys.weight;
    else
      absWeight = 1;
    end
    fprintf('Abs.Abund   Rel.Abund   Composition\n');
    fprintf('%0.3f       1.000       (no nuclei)\n',absWeight);
  else
    if SysInput
      if ~isfield(Sys,'weight'), Sys.weight = 1; end
      isotopologue(1) = Sys;
    else
      isotopologue(1).Nucs = '';
      isotopologue(1).weight = 1;
      isotopologue(1).n = [];
    end
    varargout = {isotopologue};
  end
  return
end

IsotopeList = nucdata;

NucList = nucstring2list(NucList,'m');
nNucs = numel(NucList);
customMixtures = any(startsWith(NucList,'('));

if customMixtures
  if isempty(Abundances)
    error('For custom isotope mixtures, abundances must be given!');
  end
end

if ~iscell(Abundances)
  if nNucs==1
    Abundances = {Abundances};
  end
  if isempty(Abundances)
    Abundances = cell(1,nNucs);
  end
else
  if numel(Abundances)~=nNucs
    error('Abundances must be a cell array with one entry (array) per nucleus.');
  end
end
if numel(Abundances)<nNucs
  error('%d nuclei, but only %d abundances given. Please specify all abundances!',...
    nNucs,numel(Abundances));
end

if isempty(nEquiv)
  nEquiv = ones(1,nNucs);
end
if numel(nEquiv)~=nNucs
  if SysInput
    error('%d nuclei given in Sys.Nucs, but %d numbers in Sys.n.',nNucs,numel(nEquiv));
  else
    error('%d nuclei given, but %d numbers in nEquiv.',nNucs,numel(nEquiv));
  end
end

Nucs = cell(1,nNucs);
Abund = cell(1,nNucs);

if Debug
  fprintf('Input:\n');
  fprintf('  NucList: ');
  for iNuc = 1:nNucs-1
    fprintf('%s,',NucList{iNuc});
  end
  fprintf('%s\n',NucList{end});
  fprintf('  nEquiv: %s\n',num2str(nEquiv));
end

% Determine format of hyperfine and quadrupole fields
if SysInput
  SysRaw = Sys; % as given by the user, for strain parameter references
  if isfield(Sys,'S')
    nElectrons = numel(Sys.S);
  else
    nElectrons = 1;
  end
  if isfield(Sys,'A')
    if nElectrons==1
      Aisotropic = numel(Sys.A)==nNucs;
    else
      Aisotropic = isequal(size(Sys.A),[nNucs nElectrons]);
    end
    if Aisotropic
      Sys.A = reshape(Sys.A,nNucs,nElectrons);
    end
    Aaxial = isequal(size(Sys.A),[nNucs 2*nElectrons]);
    Arhombic = isequal(size(Sys.A),[nNucs 3*nElectrons]);
    Asym = isequal(size(Sys.A),[nNucs 6*nElectrons]);
    Afull = isequal(size(Sys.A),[3*nNucs 3*nElectrons]);
    Aexchange = size(Sys.A,1)==nNucs; % for compatiblity with chem. exchange program
  end
  if isfield(Sys,'A_')
    if nElectrons==1
      A_isotropic = numel(Sys.A_)==nNucs;
    else
      A_isotropic = isequal(size(Sys.A_),[nNucs nElectrons]);
    end
    A_axial = isequal(size(Sys.A_),[nNucs 2*nElectrons]);
    A_rhombic = isequal(size(Sys.A_),[nNucs 3*nElectrons]);
  end
  if isfield(Sys,'Q')
    Qaxial = numel(Sys.Q)==nNucs;
    if Qaxial
      Sys.Q = Sys.Q(:);
    end
    Qrhombic = isequal(size(Sys.Q),[nNucs 2]);
    Qpvalues = isequal(size(Sys.Q),[nNucs 3]);
    Qsym = isequal(size(Sys.Q),[nNucs 6]);
    Qfull = isequal(size(Sys.Q),[3*nNucs 3]);
  end
  % Chemical shielding: one row (or one 3x3 block) per nucleus
  sigmaFull = false;
  nnFull = false;
  if isfield(Sys,'sigma') && ~isempty(Sys.sigma)
    sigmaFull = isequal(size(Sys.sigma),[3*nNucs 3]);
    if ~sigmaFull && numel(Sys.sigma)==nNucs
      Sys.sigma = Sys.sigma(:);
    end
  end
  % Nuclear-nuclear couplings: one row (or one 3x3 block) per nucleus pair
  nNucPairs = nNucs*(nNucs-1)/2;
  if isfield(Sys,'nn') && ~isempty(Sys.nn)
    if numel(Sys.nn)==nNucPairs
      Sys.nn = Sys.nn(:);
    end
    nnFull = ~isequal(size(Sys.nn),[nNucPairs 6]) && isequal(size(Sys.nn),[3*nNucPairs 3]);
  end
end


% Process nuclear isotope string list
%===============================================================================
for iNuc = 1:nNucs
  
  % Parse nuclear list entry
  %-----------------------------------------------------------------------------
  % Input: NucList{iNuc}
  % Output: Element{iNuc}, isoAbundances
  N = NucList{iNuc};
  if isempty(N)
    error('Missing nucleus in list.');
  end
  if N(1)=='('
    % Mass numbers given -> custom-abundance isotope mixture
    
    idx = strfind(N,')');
    Element{iNuc} = N(idx+1:end);
    MassNumbers = sscanf(N(2:idx-1),'%d,');
    isoAbundances = Abundances{iNuc};
    
  elseif isempty(sscanf(N,'%d'))
    % No mass numbers given -> natural-abundance isotope mixture
    
    % Locate element and compile list of natural isotopes
    Element{iNuc} = N;
    iidx = find(strcmp(Element{iNuc},IsotopeList.Element));
    if ~isempty(iidx)
      MassNumbers = IsotopeList.Nucleons(iidx);
      isoAbundances = IsotopeList.Abundances(iidx).';
    else
      error('Could not find element ''%s''',Element{iNuc});
    end
    if all(isoAbundances==0)
      error('Element ''%s'' has no naturally occurring isotopes. Specify one of %s.',...
        Element{iNuc},strjoin(IsotopeList.Symbols(iidx),', '));
    end
    idx = isoAbundances==0;
    MassNumbers(idx) = [];
    isoAbundances(idx) = [];

    if ~isempty(Abundances{iNuc})
      error('Nucleus %d is a natural-abundance mixture; provide [] in Abundances{%d}.',iNuc,iNuc);
    end
  else
    % Explicit single isotope
    
    MassNumbers = sscanf(N,'%d');
    Element{iNuc} = N(numel(sprintf('%d',MassNumbers))+1:end);
    isoAbundances = 1;
    
  end
  Groups(iNuc).Element = Element{iNuc};
  Groups(iNuc).n = nEquiv(iNuc);
  
  % Get names and nuclear data for all isotopes
  %-----------------------------------------------------------------------------
  nIsotopes = numel(isoAbundances);
  for iIso = 1:nIsotopes
    Groups(iNuc).Isotopes{iIso} = sprintf('%d%s',MassNumbers(iIso),Element{iNuc});
  end
  [Groups(iNuc).I,gn,qm] = nucdata(Groups(iNuc).Isotopes);
  
  % Combine nonmagnetic isotopes if wanted
  %-----------------------------------------------------------------------------
  if consolidateNonmagneticIsotopes
    idx = find(Groups(iNuc).I==0);
    if ~isempty(idx)
      isoAbundances(idx(1)) = sum(isoAbundances(idx));
      rmv = idx(2:end);
      isoAbundances(rmv) = [];
      Groups(iNuc).Isotopes(rmv) = [];
      Groups(iNuc).I(rmv) = [];
      if SysInput
        gn(rmv) = [];
        qm(rmv) = [];
      end
    end
  end
  Groups(iNuc).Abundances = isoAbundances;
  
  % Calculate A and Q tensors for all isotopes
  %-----------------------------------------------------------------------------
  if SysInput
    
    % Determine hyperfine and quadrupole reference isotopes
    %------------------------------------------------------------
    abundances_ = Groups(iNuc).Abundances;
    % (a) find most abundant isotope with I>=1/2 for gn reference
    abundances_(Groups(iNuc).I<1/2) = -1;
    [mx,idx] = max(abundances_);
    if mx>0
      gnref = gn(idx);
    else
      gnref = [];
    end    
    % (b) find most abundant isotope with I>=1 for Q reference
    abundances_(Groups(iNuc).I<1) = -1;
    [mx,idx] = max(abundances_);
    if mx>0
      qmref = qm(idx);
    else
      qmref = [];
    end
    
    % Calculate A and Q tensors
    %------------------------------------------------------------
    % A - isotropic; axial; rhombic; full
    if isempty(gnref) || gnref==0, gnref = 1; end
    Groups(iNuc).Ascale = gn/gnref; % used for scaling strains
    if isfield(Sys,'A')
      if Aisotropic || Aaxial || Arhombic || Asym || Aexchange
        for k = 1:numel(gn)
          Groups(iNuc).A{k} = Sys.A(iNuc,:)/gnref*gn(k);
        end
      elseif Afull
        for k = 1:numel(gn)
          Groups(iNuc).A{k} = Sys.A((iNuc-1)*3+(1:3),:)/gnref*gn(k);
        end
      else
        error('Sys.A size (%dx%d) is inconsistent with number of spins (%d electrons, %d nuclei).',...
          size(Sys.A,1),size(Sys.A,2),nElectrons,nNucs);
      end
    end
    
    % A_ - 1, 2, or 3 elements per nuclear spin
    if isfield(Sys,'A_')
      if A_isotropic
        for k = 1:numel(gn)
          Groups(iNuc).A_{k} = Sys.A_(iNuc)/gnref*gn(k);
        end
      elseif A_axial || A_rhombic
        for k = 1:numel(gn)
          Groups(iNuc).A_{k} = Sys.A_(iNuc,:)/gnref*gn(k);
        end
      else
        error('Sys.A_ size (%dx%d) is inconsistent with number of spins (%d electrons, %d nuclei).',...
          size(Sys.A_,1),size(Sys.A_,2),nElectrons,nNucs);
      end
    end
    
    % Q - Q alone; Q and eta; three principal values; full?
    if isempty(qmref) || qmref==0, qmref = 1; end
    Groups(iNuc).Qscale = qm/qmref; % used for scaling strains
    if isfield(Sys,'Q')
      if Qaxial
        for k = 1:numel(qm)
          Groups(iNuc).Q{k} = Sys.Q(iNuc)/qmref*qm(k);
        end
      elseif Qrhombic
        % scale only eeqQ/h, not eta
        for k = 1:numel(qm)
          Groups(iNuc).Q{k} = [Sys.Q(iNuc,1)/qmref*qm(k) Sys.Q(iNuc,2)];
        end
      elseif Qpvalues || Qsym
        for k = 1:numel(qm)
          Groups(iNuc).Q{k} = Sys.Q(iNuc,:)/qmref*qm(k);
        end
      elseif Qfull
        for k = 1:numel(qm)
          Groups(iNuc).Q{k} = Sys.Q((iNuc-1)*3+(1:3),:)/qmref*qm(k);
        end
      else
        error('Sys.Q size (%dx%d) is inconsistent with number of nuclear spins (%d).',...
          size(Sys.Q,1),size(Sys.Q,2),nNucs);
      end
    end
    
    % AFrame and QFrame
    if isfield(Sys,'AFrame')
      if isequal(size(Sys.AFrame),[nNucs,nElectrons*3])
        Groups(iNuc).AFrame = Sys.AFrame(iNuc,:);
      else
        error('Sys.AFrame has the wrong size.');
      end
    end
    if isfield(Sys,'QFrame')
      Groups(iNuc).QFrame = Sys.QFrame(iNuc,:);
    end
    
  end % if SysInput
  
end % for iNuc = 1:nNucs

if Debug
  disp('List of groups:')
  for k = 1:numel(Groups)
    fprintf('  Group %d\n',k);
    disp(Groups(k))
  end
end


% Generate all isotopologues within equivalent class
%===============================================================================
for iNuc = 1:nNucs
  nIsotopes = numel(Groups(iNuc).Isotopes);
  
  % Generate all isotopologues within equivalent class
  [kvec,multiplicity] = multisetlist(nEquiv(iNuc),nIsotopes);
  if any(isinf(multiplicity))
    error('Multiplicity overflow. - Cannot handle nEquiv=%d for nucleus #%d.',...
      nEquiv(iNuc),iNuc);
  end
  
  % Calculate symbol list, abundances, and #equivent nuclei
  for im = 1:numel(multiplicity)
    Nucs_ = {};
    abu_ = 1;
    equ_ = [];
    for iIso = 1:nIsotopes
      %if kvec(im,iIso)==0, continue; end
      abu_ = abu_*Groups(iNuc).Abundances(iIso)^kvec(im,iIso);
      Nucs_ = [Nucs_ Groups(iNuc).Isotopes(iIso)];
      equ_ = [equ_ kvec(im,iIso)];
    end
    if abu_==0
      error('Abundance underflow. - Cannot handle nEquiv=%d for nucleus #%d.',...
        nEquiv(iNuc),iNuc);
    end
    Nucs{iNuc}{im} = Nucs_;
    Abund{iNuc}(im) = abu_*multiplicity(im);
    nEquivList{iNuc}{im} = equ_;
  end
  if SysInput
    Groups(iNuc).kvec = kvec;
  end
end
maxAbundance = prod(cellfun(@max,Abund));
absAbundanceThreshold = relAbundanceThreshold*maxAbundance;
nIsotopes = cellfun(@numel,Nucs);


if Debug
  fprintf('Group isotopologues:\n');
  for iNuc = 1:numel(Nucs)
    fprintf('  Group %2d: %s\n',iNuc,Groups(iNuc).Element);
    for im = 1:numel(Nucs{iNuc})
      fprintf('    ');
      fprintf('%f  ',Abund{iNuc}(im));
      fprintf('%3d ',nEquivList{iNuc}{im});
      fprintf('\n');
    end
    fprintf('    sum of abundances: %f\n',sum(Abund{iNuc}));
  end
end


% Abundance tree traversal: calculate isotopologue abundances and isotope indices
%===============================================================================
[IsoListIdx,IsoListAbund] = abundancetreetraversal(nIsotopes,Abund,absAbundanceThreshold);
nIsotopologues = numel(IsoListAbund);


if Debug
  fprintf('List of isotopologues (abundances and indices)\n')
  for k = 1:nIsotopologues
    fprintf('  %f  ',IsoListAbund(k));
    for q = 1:size(IsoListIdx(k,:),2)
      fprintf('%2d ',IsoListIdx(k,q));
    end
    fprintf('\n');
  end
  fprintf('  %f   threshold\n',absAbundanceThreshold);
  fprintf('  sum of abundances: %f\n',sum(IsoListAbund));
end


% Compile isotopologue list
%===============================================================================
% make Nucs string with comma-separated isotope symbols
% Strains on nuclear parameters: converted to Sys.StrainPars/Sys.StrainModes
% and rewritten for each isotopologue below
nucStrains = false;
if SysInput && isfield(Sys,'StrainPars') && ~isempty(Sys.StrainPars)
  strainRefs = strains_parse(SysRaw.StrainPars,SysRaw,nElectrons,nNucs);
  nucStrains = any(ismember({strainRefs.FieldName},nuclearStrainFields));
  if nucStrains
    strainModes = strains_modes(SysRaw,numel(strainRefs)).';
    Sys = rmfield(Sys,intersect(fieldnames(Sys),{'StrainFWHM','StrainCorr'}));
    Sys.StrainModes = strainModes;
  end
end

if SysInput
  for k = nIsotopologues:-1:1
    isotopologue(k) = Sys;
  end
end

for k = 1:nIsotopologues
  Nucs_ = {};
  n = [];
  A = [];
  A_ = [];
  Q = [];
  AFrame = [];
  QFrame = [];
  rowInfo = zeros(0,3); % [group isotope nEquiv] for each nucleus in the isotopologue
  for iNuc = 1:nNucs
    idx = IsoListIdx(k,iNuc);
    nz = find(nEquivList{iNuc}{idx}~=0);
    gr = Groups(iNuc);
    for iIso = nz
      if gr.I(iIso)==0, continue; end
      Nucs_ = [Nucs_ Nucs{iNuc}{idx}(iIso)];
      n = [n nEquivList{iNuc}{idx}(iIso)];
      rowInfo(end+1,:) = [iNuc iIso nEquivList{iNuc}{idx}(iIso)];
      if SysInput
        if isfield(Sys,'A')
          if Aisotropic
            A = [A; gr.A{iIso}];
          elseif Aaxial || Arhombic || Asym || Aexchange || Afull
            A = [A; gr.A{iIso}];
          end
        end
        if isfield(Sys,'A_')
          if A_isotropic
            A_ = [A_ gr.A_{iIso}];
          elseif A_axial || A_rhombic
            A_ = [A_; gr.A_{iIso}];
          end
        end
        if isfield(Sys,'Q')
          if Qaxial || Qrhombic || Qpvalues || Qsym || Qfull
            Q = [Q; gr.Q{iIso}];
          end
        end
        if isfield(Sys,'AFrame')
          AFrame = [AFrame; gr.AFrame];
        end
        if isfield(Sys,'QFrame')
          QFrame = [QFrame; gr.QFrame];
        end
      end
    end
  end
  
  isotopologue(k).Nucs = nuclist2string(Nucs_);
  isotopologue(k).n = n;
  
  if isfield(isotopologue(k),'weight') && ~isempty(isotopologue(k).weight)
    isotopologue(k).weight = isotopologue(k).weight*IsoListAbund(k);
  else
    isotopologue(k).weight = IsoListAbund(k);
  end
  
  if ~isempty(A)
    isotopologue(k).A = A;
  end
  if ~isempty(A_)
    isotopologue(k).A_ = A_;
  end
  if ~isempty(Q)
    isotopologue(k).Q = Q;
  end
  if ~isempty(AFrame)
    isotopologue(k).AFrame = AFrame;
  end
  if ~isempty(QFrame)
    isotopologue(k).QFrame = QFrame;
  end
  
  if SysInput
    isotopologue(k) = rebuildsigmann(isotopologue(k),Sys,rowInfo,Groups,sigmaFull,nnFull);
  end

  if nucStrains
    [isotopologue(k).StrainPars,isotopologue(k).StrainModes] = ...
      isotopologuestrains(strainRefs,strainModes,Groups,rowInfo);
  end

  if isempty(isotopologue(k).Nucs)
    nucFields = {'A','A_','Q','AFrame','QFrame','sigma','sigmaFrame','nn','nnFrame'};
    for iF = 1:numel(nucFields)
      if isfield(isotopologue(k),nucFields{iF})
        isotopologue(k).(nucFields{iF}) = [];
      end
    end
  end
  
end


if Debug
  fprintf('List of isotopologues\n');
  for k = 1:nIsotopologues
    fprintf(' isotopologue %d:\n',k);
    disp(isotopologue(k))
  end
  fprintf('\n');
end



% Output
%===============================================================================
if nargout==0
  
  % Determine longest isotope string
  strlen = 0;
  for k = 1:nIsotopologues
    strlen = max(strlen,length(isotopologue(k).Nucs));
  end
  
  % Print table of isotopologues
  fprintf('Sys.Abund   Sys.Nucs%sSys.n\n',repmat(' ',1,strlen-4));
  for k = 1:nIsotopologues
    isot = isotopologue(k);
    N = isot.Nucs;
    fprintf('  %0.6f   %s%s    ',...
      isot.weight,N,repmat(' ',1,strlen-length(N)));
    fprintf('%2d ',isot.n);
    fprintf('\n');
  end
  
  fprintf('%d of %d isotopologues with abundance above threshold (%0.2e)\n',...
    nIsotopologues,prod(nIsotopes),relAbundanceThreshold);
else
  varargout = {isotopologue};
end

end

%-------------------------------------------------------------------------------
% Rebuild Sys.sigma, Sys.sigmaFrame, Sys.nn and Sys.nnFrame for the nuclei of one
% isotopologue. rowInfo(:,1:2) gives the group and isotope of each nucleus. nn
% couplings scale with the gn ratios of both nuclei. Couplings between nuclei of
% the same group of equivalent nuclei are not defined in Sys and are set to zero.
function Iso = rebuildsigmann(Iso,Sys,rowInfo,Groups,sigmaFull,nnFull)

grp = rowInfo(:,1);
nRows = numel(grp);

if isfield(Sys,'sigma') && ~isempty(Sys.sigma)
  if sigmaFull
    rows = reshape((3*(grp-1)+(1:3)).',[],1);
    Iso.sigma = Sys.sigma(rows,:);
  else
    Iso.sigma = Sys.sigma(grp,:);
  end
end
if isfield(Sys,'sigmaFrame') && ~isempty(Sys.sigmaFrame)
  Iso.sigmaFrame = Sys.sigmaFrame(grp,:);
end

hasnn = isfield(Sys,'nn') && ~isempty(Sys.nn);
hasnnFrame = isfield(Sys,'nnFrame') && ~isempty(Sys.nnFrame);
if ~hasnn && ~hasnnFrame, return; end
if nRows<2
  if hasnn, Iso.nn = []; end
  if hasnnFrame, Iso.nnFrame = []; end
  return
end

rawPairs = zeros(0,2);
if numel(Groups)>1, rawPairs = nchoosek(1:numel(Groups),2); end
pairs = nchoosek(1:nRows,2);
nn = [];
nnFrame = [];
for p = 1:size(pairs,1)
  r1 = pairs(p,1);
  r2 = pairs(p,2);
  sameGroup = grp(r1)==grp(r2);
  if ~sameGroup
    q = find(rawPairs(:,1)==grp(r1) & rawPairs(:,2)==grp(r2));
  end
  if hasnn
    if sameGroup
      if nnFull, blk = zeros(3); else, blk = zeros(1,size(Sys.nn,2)); end
    else
      if nnFull, blk = Sys.nn(3*(q-1)+(1:3),:); else, blk = Sys.nn(q,:); end
    end
    scale = Groups(grp(r1)).Ascale(rowInfo(r1,2))*Groups(grp(r2)).Ascale(rowInfo(r2,2));
    nn = [nn; scale*blk];
  end
  if hasnnFrame
    if sameGroup
      nnFrame = [nnFrame; 0 0 0];
    else
      nnFrame = [nnFrame; Sys.nnFrame(q,:)];
    end
  end
end
if hasnn, Iso.nn = nn; end
if hasnnFrame, Iso.nnFrame = nnFrame; end

end

%-------------------------------------------------------------------------------
% Rewrite strain parameters of one isotopologue: references to nuclear fields
% (A, Q, sigma, nn and their frames) are mapped to the rows of the
% isotopologue, and the mode vectors are scaled by the same factors as the
% parameter values.
% If no strain parameter is left, both outputs are empty, and the empty fields
% are removed by compisoloop.
function [names,V] = isotopologuestrains(refs,V,Groups,rowInfo)

keep = true(1,numel(refs));
names = {refs.Name};
for p = 1:numel(refs)
  ref = refs(p);
  if ~any(strcmp(ref.FieldName,nuclearStrainFields)), continue; end
  r = ref.Subscripts(1);
  c = ref.Subscripts(2);

  % Nucleus pairs (nn, nnFrame)
  if any(strcmp(ref.FieldName,{'nn','nnFrame'}))
    if strcmp(ref.Form,'iso'), rawPair = ref.Index; newCol = 1; else, rawPair = r; newCol = c; end
    rawPairs = nchoosek(1:numel(Groups),2);
    g = rawPairs(rawPair,:);
    row1 = find(rowInfo(:,1)==g(1));
    row2 = find(rowInfo(:,1)==g(2));
    if isempty(row1) || isempty(row2)
      keep(p) = false; % pair involves a spin-0 isotope
      continue
    end
    if numel(row1)>1 || numel(row2)>1 || rowInfo(row1,3)>1 || rowInfo(row2,3)>1
      error('Strains on nuclei with Sys.n>1 are not supported.');
    end
    if strcmp(ref.FieldName,'nn')
      scale = Groups(g(1)).Ascale(rowInfo(row1,2))*Groups(g(2)).Ascale(rowInfo(row2,2));
      V(:,p) = scale*V(:,p);
    end
    pairs = nchoosek(1:size(rowInfo,1),2);
    newPair = find(pairs(:,1)==row1 & pairs(:,2)==row2);
    names{p} = sprintf('%s(%d,%d)',ref.FieldName,newPair,newCol);
    continue
  end

  % Nucleus group referenced, and column in the isotopologue field
  if strcmp(ref.FieldName,'sigma') && strcmp(ref.Form,'iso')
    iNuc = ref.Index; newCol = 1;
  else
    switch ref.Form
      case 'iso1', iNuc = c; newCol = 1;
      case 'eeqQ', iNuc = ref.Index; newCol = 1;
      otherwise, iNuc = r; newCol = c;
    end
  end
  row = find(rowInfo(:,1)==iNuc);
  if isempty(row)
    keep(p) = false; % only spin-0 isotopes
    continue
  end
  if numel(row)>1 || rowInfo(row,3)>1
    error('Strains on nuclei with Sys.n>1 are not supported.');
  end
  iIso = rowInfo(row,2);

  % Scaling factor for this isotope (same as for the parameter value)
  scale = 1;
  switch ref.FieldName
    case 'A'
      scale = Groups(iNuc).Ascale(iIso);
    case {'Q','QFrame'}
      if Groups(iNuc).I(iIso)<1
        keep(p) = false; % no quadrupole interaction for I<1
        continue
      end
      isEta = strcmp(ref.Form,'eeqQeta') && c==2;
      if strcmp(ref.FieldName,'Q') && ~isEta
        scale = Groups(iNuc).Qscale(iIso);
      end
  end
  V(:,p) = scale*V(:,p);
  names{p} = sprintf('%s(%d,%d)',ref.FieldName,row,newCol);
end

V = V(:,keep);
V = V(any(V,2),:);
names = names(keep);
if isempty(names) || isempty(V)
  names = {};
  V = [];
end

end

%-------------------------------------------------------------------------------
%{
multisetlist   Generates list of isotopologue groups for a given number of
               of equivalent positions n and number of isotopes k.
 [kvec,multiplicity] = multisetlist(n,k)

 E.g. nIsotopes = k = 3 and nEquivPos = n = 4 yields kvec with 15 rows, one
 row for each group (multiset) of spectrally indistinguishable isotopologues.

 kvec =
     4     0     0
     3     1     0
     3     0     1
     2     2     0
     2     1     1
     2     0     2
     1     3     0
     1     2     1
     1     1     2
     1     0     3
     0     4     0
     0     3     1
     0     2     2
     0     1     3
     0     0     4

The meaning is the following. E.g., the second row states that this group of
isotopologues has the first isotope in 3 of the equivalent positions, the
second isotope in 1 position, and the third isotope in none.

multiplicity is a vector containing the multiplicities for each isotologue
group, i.e. the number of possible permutations among the positions that give
isotopologues that are indistinguishable. This number needs to be included in
the overall weight of a spectrum simulation.

For the example above,

multiplicity =
     1
     4
     4
     6
    12
     6
     4
    12
    12
     4
     1
     4
     6
     4
     1

The sum over all multiplicities equals k^n.
%}
%-------------------------------------------------------------------------------
function [kvec,multiplicity] = multisetlist(n,k)

% k = total number of different isotopes
% n = total number of equivalent positions

nMultiSets = nchoosek(n+k-1,k-1);
kvec = zeros(nMultiSets,k);
v = zeros(1,k);
v(1) = n;
idx = 1;
j = 1;
while j>0
  
  % store
  kvec(idx,:) = v;
  idx = idx + 1;
  
  % move right if possible
  if j<k && v(j)>0
    % push one right
    v(j) = v(j)-1;
    v(j+1) = v(j+1)+1;
    % step right
    j = j + 1;
  else
    % take value and step left as much as needed
    s = v(j);
    v(j) = 0;
    if s==n, break; end
    while v(j)==0
      j = j-1;
    end
    % push one right, and set number to the right
    v(j) = v(j)-1;
    v(j+1) = s+1;
    % step right
    j = j+1;
  end
  
end

multiplicity = zeros(nMultiSets,1);
for iSet = 1:nMultiSets
  % calculate multiplicity via multinomial coefficient
  k_ = [];
  for i = 1:k
    k_ = [k_ 1:kvec(iSet,i)];
  end
  multiplicity(iSet) = prod((1:n)./sort(k_));
end

end


%-------------------------------------------------------------------------------
% Abundance tree traversal: Compute list of isotopologues with their abundances
%-------------------------------------------------------------------------------
function [IsoListIdx,IsoListAbund] = abundancetreetraversal(nIsotopes,Abund,absAbundanceThreshold)

if absAbundanceThreshold<0
  error('Abundance threshold cannot be negative.');
end

nNucs = numel(Abund);
iIso = zeros(1,nNucs);
abundance = zeros(nNucs,1);

IsoListIdx = [];
IsoListAbund = [];

nIsotopologues = 0;
iNuc = 1;
while iNuc>=1
  
  % if last nucleus done, add to list (if above threshold), and go back to
  % previous nucleus
  if iNuc>nNucs
    if abundance(nNucs)>absAbundanceThreshold
      nIsotopologues = nIsotopologues + 1;
      IsoListIdx(nIsotopologues,:) = iIso;
      IsoListAbund(nIsotopologues) = abundance(nNucs);
    end
    iNuc = iNuc - 1;
  else
    % if not last nucleus, update abundance and proceed to next group
    if iIso(iNuc)<nIsotopes(iNuc)
      iIso(iNuc) = iIso(iNuc) + 1;
      if iNuc>1
        abund_ = abundance(iNuc-1);
      else
        abund_ = 1;
      end
      abundance(iNuc) = abund_*Abund{iNuc}(iIso(iNuc));
      iNuc = iNuc + 1;
    else % reset isotope index and go back to previous nucleus
      iIso(iNuc) = 0;
      iNuc = iNuc - 1;
    end
  end
end
IsoListAbund = IsoListAbund.';

end

%-------------------------------------------------------------------------------
% Spin system fields with strain parameters that refer to nuclei
function f = nuclearStrainFields()
f = {'A','AFrame','Q','QFrame','sigma','sigmaFrame','nn','nnFrame'};
end

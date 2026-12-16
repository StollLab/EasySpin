% nucdata  Nuclear spin data 
%
%   Spin = nucdata(Isotopes)
%   [Spin,gn] = nucdata(Isotopes)
%   [Spin,gn,qm] = nucdata(Isotopes)
%   [Spin,gn,qm,abund] = nucdata(Isotopes)
%   IsotopeList = nucdata()
%
%   Returns nuclear spin, nuclear g factor,
%   quadrupole moment (in barn) and natural
%   abundance (between 0 and 1) of one or
%   several nuclei. Without output arguments,
%   the values are printed as a table.
%
%   Isotopes is a string specifying the
%   nucleus, e.g. '1H', '13C', '63Cu', '191Ir'.
%   If Isotopes is a comma-separated list of nuclei
%   like '14N,14N,14N,1H,63Cu', or a cell array
%   like {'14N','1H'}, vectors are returned.
%   Attention, case-sensitive!
%
%   IsotopeList is a structure with the data of
%   all isotopes in the database, with one column
%   vector or cell array per field.

% Reads data from external file:
%   private/isotopedata.txt

function varargout = nucdata(Isotopes)

if nargin==0 && nargout==0, help(mfilename); return; end

%--------------------------------------------------------------
persistent IsotopeList
% Read isotope data file only once per MATLAB session!
if isempty(IsotopeList)
  % Determine data file name
  esPath = fileparts(mfilename('fullpath'));
  dataFileName = fullfile(esPath,'private','isotopedata.txt');
  if ~exist(dataFileName,'file')
    error('Could not open nuclear data file %s',dataFileName);
  end
  
  % Load data from file
  fh = fopen(dataFileName);
  C = textscan(fh,'%f %f %s %s %s %f %f %f %f','commentstyle','%');
  fclose(fh);
  [IsotopeList.Protons,IsotopeList.Nucleons,IsotopeList.Radioactive,...
   IsotopeList.Element,IsotopeList.Name,IsotopeList.Spins,...
   magmom,abundPercent,IsotopeList.qms] = C{:};

  % Nuclear g factors: the data file lists magnetic moments gn*I, so divide
  % out I (spin-0 nuclei have zero moment and keep gn = 0)
  IsotopeList.gns = magmom;
  nzidx = IsotopeList.Spins~=0;
  IsotopeList.gns(nzidx) = magmom(nzidx)./IsotopeList.Spins(nzidx);

  % Natural abundances: percent in the data file -> fraction between 0 and 1
  IsotopeList.Abundances = abundPercent/100;

  % Isotope symbols such as '63Cu'
  nIsotopes = numel(IsotopeList.Spins);
  IsotopeList.Symbols = cell(nIsotopes,1);
  for k = 1:nIsotopes
    IsotopeList.Symbols{k} = sprintf('%d%s',IsotopeList.Nucleons(k),IsotopeList.Element{k});
  end

end
%--------------------------------------------------------------

if nargin==0
  varargout = {IsotopeList};
  return
end

% Convert input (char, string, or cell array of these) to a list of isotopes
Nucs = nucstring2list(Isotopes);

if isempty(Nucs)
  varargout = {[],[],[],[]};
  varargout = varargout(1:nargout);
  return
end

% Look up isotopes in the database
[found,idx] = ismember(Nucs,IsotopeList.Symbols);
if ~all(found)
  k = find(~found,1);
  % check if element without #nucleons is given
  RequestedElement = Nucs{k};
  RequestedElement(~isletter(RequestedElement)) = [];
  iidx = strcmp(RequestedElement,IsotopeList.Element);
  if any(iidx)
    error('Problem in isotopes list, entry %d (''%s''): Please specify one of %s.',...
      k,Nucs{k},strjoin(IsotopeList.Symbols(iidx),', '));
  else
    error('Problem in isotopes list, entry %d (''%s''): Unknown element ''%s''.',...
      k,Nucs{k},RequestedElement);
  end
end

% Get spin, gn, quadrupole moment, abundance (as row vectors)
Spin = IsotopeList.Spins(idx).';
gn = IsotopeList.gns(idx).';
qm = IsotopeList.qms(idx).';
Abund = IsotopeList.Abundances(idx).';

if nargout==0
  fprintf('Isotope   Spin   gn          qm/barn     abundance\n');
  for k = 1:numel(Nucs)
    fprintf('%-8s  %-5g  %-10.6g  %-10.6g  %g\n',Nucs{k},Spin(k),gn(k),qm(k),Abund(k));
  end
  return
end

varargout = {Spin,gn,qm,Abund};
varargout = varargout(1:nargout);

end

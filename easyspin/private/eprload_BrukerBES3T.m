%-------------------------------------------------------------------------------
function [Data, Abscissa, Parameters] = eprload_BrukerBES3T(FullBaseName,FileExtension,Scaling)
%-------------------------------------------------------------------------------
% BES3T file processing
% (Bruker EPR Standard for Spectrum Storage and Transfer)
%    .DSC: descriptor file
%    .DTA: data file
% used on Bruker ELEXSYS and EMX machines
% Code based on BES3T version 1.2 (Xepr 2.1)
%-------------------------------------------------------------------------------

if ismember(FileExtension,{'.DSC','.DTA'})
  ParExtension = '.DSC';
  SpcExtension = '.DTA';
else
  ParExtension = '.dsc';
  SpcExtension = '.dta';
end

% Read descriptor file (contains key-value pairs)
[Parameters,err] = readDSCfile([FullBaseName ParExtension]);
error(err);

% IKKF: Complex-data Flag
% CPLX indicates complex data, REAL indicates real data.
if isfield(Parameters,'IKKF')
  parts = regexp(Parameters.IKKF,',','split');
  nDataValues = numel(parts); % number of data values per parameter point
  for k = nDataValues:-1:1
    switch parts{k}
      case 'CPLX', isComplex(k) = 1;
      case 'REAL', isComplex(k) = 0;
      otherwise, error('Unknown value for keyword IKKF in .DSC file!');
    end
  end
else
  warning('Keyword IKKF not found in .DSC file! Assuming IKKF=REAL.');
  isComplex = 0;
  nDataValues = 1;
end

% XPTS: X Points   YPTS: Y Points   ZPTS: Z Points
% XPTS, YPTS, ZPTS specify the number of data points in
%  x, y and z dimension.
if isfield(Parameters,'XPTS'), nx = sscanf(Parameters.XPTS,'%f'); else, error('No XPTS in DSC file.'); end
if isfield(Parameters,'YPTS'), ny = sscanf(Parameters.YPTS,'%f'); else, ny = 1; end
if isfield(Parameters,'ZPTS'), nz = sscanf(Parameters.ZPTS,'%f'); else, nz = 1; end
Dimensions = [nx,ny,nz];

% BSEQ: Byte Sequence
% BSEQ describes the byte order of the data. BIG means big-endian,
% LIT means little-endian. Sun and Motorola-based systems are
% big-endian (MSB first), Intel-based system little-endian (LSB first).
if isfield(Parameters,'BSEQ')
  switch Parameters.BSEQ
    case 'BIG', ByteOrder = 'ieee-be';
    case 'LIT', ByteOrder = 'ieee-le';
    otherwise, error('Unknown value for keyword BSEQ in .DSC file!');
  end
else
  warning('Keyword BSEQ not found in .DSC file! Assuming BSEQ=BIG.');
  ByteOrder = 'ieee-be';
end

% IRFMT: Item Real Format
% IIFMT: Item Imaginary Format
% Data format tag of BES3T is IRFMT for the real part and IIFMT
% for the imaginary part.
if isfield(Parameters,'IRFMT')
  parts = regexp(Parameters.IRFMT,',','split');
  if numel(parts)~=nDataValues
    error('Problem in BES3T DSC file: inconsistent IKKF and IRFMT fields.');
  end
  if ~all(strcmpi(parts,parts{1}))
    error('Cannot read BES3T data with mixed number formats (IRFMT=%s).',Parameters.IRFMT);
  end
  for k = 1:nDataValues
    switch upper(parts{k})
      case 'C', NumberFormat = 'int8';
      case 'S', NumberFormat = 'int16';
      case 'I', NumberFormat = 'int32';
      case 'F', NumberFormat = 'float32';
      case 'D', NumberFormat = 'float64';
      case 'A', error('Cannot read BES3T data in ASCII format!');
      case {'0','N'}, error('No BES3T data!');
      otherwise
        error('Unknown value for keyword IRFMT in .DSC file!');
    end
  end
else
  error('Keyword IRFMT not found in .DSC file!');
end

% We enforce IRFMT and IIFMT to be identical.
if isfield(Parameters,'IIFMT')
  if any(upper(Parameters.IIFMT)~=upper(Parameters.IRFMT))
    error('IRFMT and IIFMT in DSC file must be identical.');
  end
end

% Construct abscissa vectors
AxisNames = {'X','Y','Z'};
for a = 3:-1:1
  if Dimensions(a)<=1, continue; end
  AxisType = Parameters.([AxisNames{a} 'TYP']);
  if strcmp(AxisType,'IGD')
    % Nonlinear axis -> Try to read companion file (.XGF, .YGF, .ZGF)
    companionFileName = [FullBaseName '.' AxisNames{a} 'GF'];
    % Determine data format form XFMT/YFMT/ZFMT
    DataFormat = Parameters.([AxisNames{a} 'FMT']);
    switch DataFormat
      case 'D', sourceFormat = 'float64';
      case 'F', sourceFormat = 'float32';
      case 'I', sourceFormat = 'int32';
      case 'S', sourceFormat = 'int16';
      otherwise
        error('Cannot read data format %s for companion file %s',DataFormat,companionFileName);
    end
    % Open and read companion file
    fg = fopen(companionFileName,'r',ByteOrder);
    if fg>0
      Abscissa{a} = fread(fg,Dimensions(a),sourceFormat,ByteOrder);
      fclose(fg);
      if numel(Abscissa{a})~=Dimensions(a)
        error('Could not read the expected %d values from companion file %s.',Dimensions(a),companionFileName);
      end
    else
      warning('Could not read companion file %s for nonlinear axis. Assuming linear axis.',companionFileName);
      AxisType = 'IDX';
    end
  end
  if strcmp(AxisType,'IDX')
    Minimum(a) = readNumber(Parameters,[AxisNames{a} 'MIN']);
    Width(a) = readNumber(Parameters,[AxisNames{a} 'WID']);
    if Width(a)==0
      fprintf('Warning: %s range has zero width.\n',AxisNames{a});
      Minimum(a) = 1;
      Width(a) = Dimensions(a)-1;
    end
    Abscissa{a} = Minimum(a) + linspace(0,Width(a),Dimensions(a));
  end
  if strcmp(AxisType,'NTUP')
    error('Cannot read data with NTUP axes.');
  end
end
if isscalar(Abscissa)
  Abscissa = Abscissa{1}(:);
end

% Read data matrix.
Data = getmatrix([FullBaseName,SpcExtension],Dimensions,NumberFormat,ByteOrder,isComplex);

% Make sure data are in a cell array, with one cell per data value
if ~iscell(Data), Data = {Data}; end

% IRTOF, IRTSP, IITOF, IITSP: offset and slope for real and imaginary part
% Intensity = offset + slope*(stored value), see BES3T 2.0 manual, p. 32
transformKeys = {'IRTOF','IRTSP','IITOF','IITSP'};
if any(isfield(Parameters,transformKeys))
  transform = repmat([0;1;0;1],1,nDataValues);
  for t = find(isfield(Parameters,transformKeys))
    values = readNumber(Parameters,transformKeys{t});
    if numel(values)~=nDataValues
      error('%s in the .DSC file must have one number for each data value.',transformKeys{t});
    end
    transform(t,:) = values;
  end
  for k = 1:nDataValues
    c = transform(:,k);
    if isComplex(k)
      Data{k} = complex(c(1)+c(2)*real(Data{k}),c(3)+c(4)*imag(Data{k}));
    else
      Data{k} = c(1)+c(2)*Data{k};
    end
  end
end

% Scale spectrum/spectra
if ~isempty(Scaling)
  
  scaleFactor = 1;
  
  % #SPL/EXPT: type of experiment
  cwExperiment = strcmp(Parameters.EXPT,'CW');
  
  % #DSL/signalChannel/SctNorm: indicates whether CW data are already scaled
  if ~isfield(Parameters,'SctNorm')
    %error('Missing SctNorm field in the DSC file. Cannot determine whether data is already scaled')
    DataPreScaled = 0;
  else
    DataPreScaled = strcmpi(Parameters.SctNorm,'true');
  end
  
  % Number of scans
  if any(Scaling=='n')
    % #SPL/AVGS: number of averages
    if ~isfield(Parameters,'AVGS')
      error('Missing AVGS field in the DSC file.')
    end
    nAverages = sscanf(Parameters.AVGS,'%d');
    if DataPreScaled
      error('Scaling by number of scans not possible,\nsince data in DSC/DTA are already averaged\nover %d scans.',nAverages);
    else
      % AVGS is 0 for a single scan without averaging
      scaleFactor = scaleFactor/max(nAverages,1);
    end
  end
  
  % Receiver gain
  if any(Scaling=='G')
    if ~cwExperiment
      error('Cannot scale by receiver gain, since these are not CW-EPR data.');
    end
    % #SPL/RCAG: receiver gain in decibels
    if ~isfield(Parameters,'RCAG')
      error('Cannot scale by receiver gain, since RCAG in the DSC file is missing.');
    end
    ReceiverGaindB = readNumber(Parameters,'RCAG');
    ReceiverGain = 10^(ReceiverGaindB/20);
    % Xenon (according to Feb 2011 manual) uses 20*10^(RCAG/20)
    scaleFactor = scaleFactor/ReceiverGain;
  end
  
  % Conversion/sampling time
  if any(Scaling=='c')
    if ~cwExperiment
      error('Cannot scale by conversion time, since these are not CW-EPR data.');
    end
    %if ~DataPreScaled
    % #SPL/SPTP: sampling time in seconds
    if ~isfield(Parameters,'SPTP')
      error('Cannot scale by sampling time, since SPTP in the DSC file is missing.');
    end
    % Xenon (according to Feb 2011 manual) already scaled data by ConvTime if
    % normalization is specified (SctNorm=True). Question: which units are used?
    % Xepr (2.6b.2) scales by conversion time even if data normalization is
    % switched off!
    ConversionTime = readNumber(Parameters,'SPTP'); % in seconds
    ConversionTime = ConversionTime*1000; % s -> ms
    scaleFactor = scaleFactor/ConversionTime;
    %else
    %error('Scaling by conversion time not possible,\nsince data in DSC/DTA are already scaled.');
    %end
  end
  
  % Microwave power
  if any(Scaling=='P')
    if ~cwExperiment
      error('Cannot scale by microwave power, since these are not CW-EPR data.');
    end
    % #SPL/MWPW: microwave power in watt
    if ~isfield(Parameters,'MWPW')
      error('Cannot scale by power, since MWPW is absent in parameter file.');
    end
    mwPower = readNumber(Parameters,'MWPW')*1000; % in milliwatt
    scaleFactor = scaleFactor/sqrt(mwPower);
  end
  
  % Temperature
  if any(Scaling=='T')
    % #SPL/STMP: temperature in kelvin
    if ~isfield(Parameters,'STMP')
      error('Cannot scale by temperature, since STMP in the DSC file is missing.');
    end
    Temperature = readNumber(Parameters,'STMP');
    scaleFactor = scaleFactor*Temperature;
  end
  
  for k = 1:nDataValues
    Data{k} = Data{k}*scaleFactor;
  end
  
end

if nDataValues==1, Data = Data{1}; end

% Convert parameters from text to numbers (slow, so only if requested)
if nargout>=3
  Parameters = parsefieldparams(Parameters);
end

end
%-------------------------------------------------------------------------------


%-------------------------------------------------------------------------------
% Get number, or comma-separated list of numbers, from descriptor file entry.
% Text after the numbers (unit, comment) is ignored. Units in square brackets
% can have a prefix that changes the number (4 [mW]) and are not supported.
function value = readNumber(Parameters,key)
text = Parameters.(key);
if contains(strtok(text,'*'),'[')
  error('Cannot read %s = %s in the .DSC file, since units in brackets are not supported.',key,text);
end
value = sscanf(text,'%f,');
end
%-------------------------------------------------------------------------------


%-------------------------------------------------------------------------------
function [Parameters,err] = readDSCfile(DSCFileName)

Parameters = [];
err = [];

fh = fopen(DSCFileName);
if fh<0
  err = sprintf('Cannot find the file %s.',DSCFileName);
  return
end
contents = fread(fh,[1 inf],'*char');
fclose(fh);

% A line that ends with \ is continued on the next line. Mark these line ends,
% split into lines, then remove the marks and replace all \n in continued lines
% with newline characters.
mark = char(0);
contents = regexprep(contents,'\\(\r\n|\n|\r|$)',mark);
allLines = regexp(contents,'\r\n|\n|\r','split');
isContinued = contains(allLines,mark);
allLines(isContinued) = strrep(strrep(allLines(isContinued),mark,''),'\n',newline);

% Key and value are separated by whitespace. Find the end of the key in all
% lines at once (faster than getting key and value with a single regexp).
allLines = strtrim(allLines);
keyEnd = regexp(allLines,'\s','once');

for k = 1:numel(allLines)
  
  line = allLines{k};
  
  % Go to next if line is empty
  if isempty(line); continue; end
  
  if isempty(keyEnd{k})
    Key = line;
    Value = '';
  else
    Key = line(1:keyEnd{k}-1);
    Value = strtrim(line(keyEnd{k}:end));
  end
  
  % If key is not valid, go to next line.
  if ~isletter(Key(1))
    % Stop reading when Manipulation History Layer is reached.
    if strcmpi(Key,'#MHL'); break; end
    continue;
  end
  
  if ~isempty(Value)
    if Value([1 end])==''''
      Value([1 end]) = [];
    end
  end
  if ~isvarname(Key)
    Key = genvarname(Key);
  end
  % Set field in output structure.
  Parameters.(Key) = Value;
  
end

end

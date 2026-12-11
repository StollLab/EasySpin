% md_readdcd  Read MD trajectory file in CHARMM/NAMD .dcd format
%
%   Traj = md_readdcd(FileName)
%   Traj = md_readdcd(FileName,idx)
%
% Input:
%   FileName    name of trajectory file, including .dcd extension
%   idx         indices (or logical mask) of the atoms to read; all if omitted
%
% Output:
%   Traj        structure containing trajectory data
%    .nAtoms    number of atoms in the file
%    .nFrames   number of frames
%    .xyz       coordinates of the selected atoms, size (nFrames,3,numel(idx))
%    .dt        time step between frames, in seconds
%
% An incomplete last frame, for example from a simulation that is still
% running, is ignored with a warning. Files with fixed atoms are not
% supported.
%
% The file consists of Fortran unformatted records, each enclosed by its
% length in bytes, in little- or big-endian byte order. The header records
% are: 'CORD' and 20 control integers, the title lines, and the number of
% atoms. Each frame consists of an optional unit-cell record (6 doubles),
% the x, y and z coordinates (single precision), and an optional record with
% a fourth coordinate. The layout follows the DCD reader of VMD,
% https://www.ks.uiuc.edu/Research/vmd/plugins/molfile/dcdplugin.html

function Traj = md_readdcd(FileName,idx)

% Byte order, from the length of the first record (84 bytes)
for byteOrder = {'ieee-le','ieee-be'}
  fid = fopen(FileName,'r',byteOrder{1});
  if fid<0
    error('Could not open file ''%s''.',FileName);
  end
  if isequal(fread(fid,1,'int32'),84), break; end
  fclose(fid);
  fid = -1;
end
if fid<0
  error('File ''%s'' is not a DCD file.',FileName);
end
closeFile = onCleanup(@()fclose(fid));
fseek(fid,0,'eof');
fileSize = ftell(fid);

% Header record 1: 'CORD' and 20 control integers
fseek(fid,4,'bof');
if ~strcmp(fread(fid,[1 4],'*char'),'CORD')
  error('File ''%s'' does not contain coordinates.',FileName);
end
control = fread(fid,20,'int32');
nSavc = control(3);  % number of MD steps between frames
nFixedAtoms = control(9);
isCHARMM = control(20)~=0;  % CHARMM and NAMD files have a version number
hasUnitCell = isCHARMM && control(11)~=0;
has4D = isCHARMM && control(12)~=0;
% MD time step, in AKMA time units, single precision (CHARMM) or double
% precision (X-PLOR)
fseek(fid,44,'bof');
if isCHARMM
  delta = fread(fid,1,'float32');
else
  delta = fread(fid,1,'float64');
end
if nFixedAtoms>0
  error('File ''%s'' contains fixed atoms, which are not supported.',FileName);
end

% Header record 2: title lines; header record 3: number of atoms. The length
% at the end of each header record must match the one at its start.
fseek(fid,88,'bof');
validHeader = isequal(fread(fid,1,'int32'),84);  % end of record 1
titleSize = fread(fid,1,'int32');
validHeader = validHeader && isscalar(titleSize) && titleSize>=0 && ...
  fseek(fid,titleSize,'cof')==0 && isequal(fread(fid,2,'int32'),[titleSize;4]);
nAtoms = fread(fid,1,'int32');
validHeader = validHeader && isscalar(nAtoms) && nAtoms>0 && ...
  isequal(fread(fid,1,'int32'),4);
if ~validHeader
  error('The header of file ''%s'' is corrupted.',FileName);
end
headerSize = ftell(fid);

if nargin<2 || isempty(idx)
  idx = 1:nAtoms;
elseif islogical(idx)
  idx = find(idx);
end
if any(idx<1 | idx>nAtoms | idx~=round(idx))
  error('Atom indices must be integers between 1 and %d.',nAtoms);
end

% Frames, read one at a time as 4-byte words. Each coordinate record has
% nAtoms words, preceded and followed by its length.
nUnitCellWords = 14*hasUnitCell;  % 6 doubles and two record lengths
nCoordRecords = 3 + has4D;
frameSize = 4*nUnitCellWords + nCoordRecords*(4*nAtoms+8);
nFrames = floor((fileSize-headerSize)/frameSize);
if nFrames<1
  error('File ''%s'' contains no complete frame.',FileName);
end
if headerSize+nFrames*frameSize<fileSize
  warning('EasySpin:IncompleteFrame',...
    'The last frame in file ''%s'' is incomplete and is ignored.',FileName);
end
recordStart = nUnitCellWords + (0:nCoordRecords-1).'*(nAtoms+2);
coordWords = recordStart(1:3) + 1 + idx(:).';  % x, y, z; size (3,numel(idx))
% Positions and values of the record lengths
lengthWords = [recordStart+1; recordStart+nAtoms+2];
recordLength = repmat(4*nAtoms,size(lengthWords));
if hasUnitCell
  lengthWords = [1; 14; lengthWords];
  recordLength = [48; 48; recordLength];
end

Traj.xyz = zeros(nFrames,3,numel(idx));
fseek(fid,headerSize,'bof');
for iFrame = 1:nFrames
  words = fread(fid,frameSize/4,'*single');
  if any(typecast(words(lengthWords),'int32')~=recordLength)
    error('Frame %d in file ''%s'' is corrupted.',iFrame,FileName);
  end
  Traj.xyz(iFrame,:,:) = words(coordWords);
end

Traj.nAtoms = nAtoms;
Traj.nFrames = nFrames;
akma = 48.88821;  % AKMA time unit, fs
Traj.dt = nSavc*delta*akma*1e-15;  % fs -> s

end

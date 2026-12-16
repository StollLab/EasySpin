% md_readtrr  Read MD trajectory file in GROMACS .trr format
%
%   Traj = md_readtrr(FileName);
%
% Input:
%   FileName    name of trajectory file, including .trr extension
%
% Output:
%   Traj        structure containing trajectory data
%    .nAtoms    number of atoms
%    .nFrames   number of frames
%    .xyz       coordinates, 3D-array, size (nFrames,3,nAtoms)
%    .dt        time step, in seconds
%
% Only frames that contain coordinates are read. Velocities, forces, box,
% virial and pressure are skipped. An incomplete last frame, for example from
% a simulation that is still running, is ignored with a warning.
%
% The file format is described in the GROMACS source code,
%   src/gromacs/fileio/trrio.cpp (functions do_trr_frame_header and
%   do_trr_frame_data), https://github.com/gromacs/gromacs
% Each frame consists of a header and data blocks. All numbers are big-endian
% (XDR format), and the floating-point numbers are single or double precision.

function Traj = md_readtrr(FileName)

fid = fopen(FileName,'r','ieee-be');
if fid<0
  error('Could not open file ''%s''.',FileName);
end
closeFile = onCleanup(@()fclose(fid));
fseek(fid,0,'eof');
fileSize = ftell(fid);
frewind(fid);

xyz = [];  % coordinates, one column per frame
time = [];  % time of each frame, ps
nFrames = 0;
while ftell(fid)<fileSize
  frameStart = ftell(fid);

  % Frame header: magic number, version string, sizes and numbers, time and
  % lambda. Each read is checked, because the last frame can be incomplete.
  magic = fread(fid,1,'int32');
  if ~isequal(magic,1993)
    error('File ''%s'' is not a GROMACS .trr file, or it is corrupted.',FileName);
  end
  % Version string 'GMX_trn_file': length including the terminating null,
  % length, and the characters, padded to a multiple of 4 bytes
  strLength = fread(fid,2,'int32');
  complete = numel(strLength)==2 && fseek(fid,4*ceil(strLength(2)/4),'cof')==0;
  if complete
    % Sizes (bytes) of the data blocks ir, e, box, vir, pres, top, sym, x, v,
    % f, then the number of atoms, step number and number of energies
    h = fread(fid,13,'int32');
    complete = numel(h)==13;
  end
  if complete
    blockSize = h(1:10);
    nAtomsFrame = h(11);
    % Floating-point precision, from the size of the box or of a vector block
    nBytes = max(blockSize([3 8 9 10])./[9; 3*nAtomsFrame*[1;1;1]]);
    switch nBytes
      case 4, precision = 'single';
      case 8, precision = 'double';
      otherwise
        error('Could not determine the floating-point precision in file ''%s''.',FileName);
    end
    tLambda = fread(fid,2,precision);  % time (ps) and lambda
    complete = numel(tLambda)==2 && ...
      ftell(fid)+sum(blockSize([3:5 8:10]))<=fileSize;
  end
  if ~complete
    warning('EasySpin:IncompleteFrame',...
      'The last frame in file ''%s'' is incomplete and is ignored.',FileName);
    break
  end

  % Frame data: box, virial, pressure, coordinates, velocities, forces
  fseek(fid,sum(blockSize(3:5)),'cof');
  if blockSize(8)>0
    if nFrames==0
      nAtoms = nAtomsFrame;
    elseif nAtomsFrame~=nAtoms
      error('The number of atoms changes in file ''%s''.',FileName);
    end
    nFrames = nFrames + 1;
    if nFrames>size(xyz,2)
      % Allocate for as many frames as fit into the rest of the file
      frameSize = ftell(fid) - frameStart + sum(blockSize(8:10));
      nMore = floor((fileSize-frameStart)/frameSize);
      xyz(3*nAtoms,nFrames-1+nMore) = 0;  %#ok<AGROW>
      time(nFrames-1+nMore) = 0;  %#ok<AGROW>
    end
    xyz(:,nFrames) = fread(fid,3*nAtoms,precision);  %#ok<AGROW>
    time(nFrames) = tLambda(1);  %#ok<AGROW>
  end
  fseek(fid,sum(blockSize(9:10)),'cof');
end

if nFrames<2
  error('File ''%s'' contains fewer than two complete frames with coordinates.',FileName);
end

% Remove unused preallocated frames. This copies the array, so it is done only
% if needed, which is when the frames are of different size.
if nFrames<size(xyz,2)
  xyz = xyz(:,1:nFrames);
end
Traj.xyz = permute(reshape(xyz,3,nAtoms,nFrames),[3 1 2]);  % (nFrames,3,nAtoms)
Traj.nAtoms = nAtoms;
Traj.nFrames = nFrames;
% Time step, averaged over the trajectory, since the times are often stored in
% single precision
Traj.dt = (time(nFrames)-time(1))/(nFrames-1)*1e-12;

end

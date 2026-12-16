function ok = test() %#ok<FNDEF>

% Read synthetic GROMACS .trr files: single and double precision, frames with
% velocities and forces, with virial and pressure, frames without coordinates,
% an incomplete last frame, and a time step from times in single precision

rng(1)
nAtoms = 7;
nFrames = 5;
X = randn(3,nAtoms,nFrames);
time = 0.5 + 2*(0:nFrames-1);  % ps
allFrames = true(1,nFrames);

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@()rmdir(folder,'s'));
FileName = fullfile(folder,'traj.trr');
ok = false(1,0);

% Single and double precision, all frames with box, coordinates, velocities
% and forces
for precision = {'single','double'}
  writetrr(FileName,precision{1},X,time,allFrames,false);
  Traj = runprivate('md_readtrr',FileName);
  ref = permute(double(cast(X,precision{1})),[3 1 2]);
  ok(end+1) = isequal(Traj.xyz,ref) && Traj.nFrames==nFrames && ...
    Traj.nAtoms==nAtoms && abs(Traj.dt-2e-12)<1e-24; %#ok<AGROW>
end

% Virial and pressure, and frames 2 and 4 without coordinates
hasX = logical([1 0 1 0 1]);
writetrr(FileName,'double',X,time,hasX,true);
Traj = runprivate('md_readtrr',FileName);
ok(end+1) = isequal(Traj.xyz,permute(X(:,:,hasX),[3 1 2])) && ...
  Traj.nFrames==3 && abs(Traj.dt-4e-12)<1e-24;

% Last frame cut off in the velocity block: warning, and the complete frames
% are returned
writetrr(FileName,'double',X,time,allFrames,false);
fid = fopen(FileName,'r'); bytes = fread(fid,Inf,'*uint8'); fclose(fid);
fid = fopen(FileName,'w');
fwrite(fid,bytes(1:end-250));  % the last 168 bytes are the forces
fclose(fid);
lastwarn('');
warnState = warning('off','EasySpin:IncompleteFrame');
Traj = runprivate('md_readtrr',FileName);
warning(warnState);
[~,warnId] = lastwarn;
ok(end+1) = strcmp(warnId,'EasySpin:IncompleteFrame') && Traj.nFrames==nFrames-1 && ...
  isequal(Traj.xyz,permute(X(:,:,1:end-1),[3 1 2]));

% Time step 0.1 ps at times around 1000 ps, stored in single precision: the
% average over the frames is much more accurate than a single difference
nFrames = 1001;
time = 1000 + 0.1*(0:nFrames-1);
writetrr(FileName,'single',zeros(3,1,nFrames),time,true(1,nFrames),false);
Traj = runprivate('md_readtrr',FileName);
ok(end+1) = abs(Traj.dt/1e-13-1)<1e-6;

end

%-------------------------------------------------------------------------------
% Write a .trr file with box, coordinates (in the frames with hasX), velocities
% and forces, and optionally virial and pressure
function writetrr(FileName,precision,X,time,hasX,hasVirPres)
fid = fopen(FileName,'w','ieee-be');
[~,nAtoms,nFrames] = size(X);
nBytes = 4 + 4*strcmp(precision,'double');
vecSize = 3*nAtoms*nBytes;
for k = 1:nFrames
  fwrite(fid,[1993 13 12],'int32');
  fwrite(fid,'GMX_trn_file','char');
  fwrite(fid,[0 0 9*nBytes [9 9]*nBytes*hasVirPres 0 0 vecSize*hasX(k) vecSize vecSize ...
    nAtoms 10*k 0],'int32');
  fwrite(fid,[time(k) 0.3],precision);
  fwrite(fid,diag([5 6 7]),precision);
  if hasVirPres
    fwrite(fid,[1:9 11:19],precision);
  end
  if hasX(k)
    fwrite(fid,X(:,:,k),precision);
  end
  fwrite(fid,-3*X(:,:,k),precision);  % velocities
  fwrite(fid,100*X(:,:,k),precision);  % forces
end
fclose(fid);
end

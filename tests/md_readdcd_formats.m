function ok = test() %#ok<FNDEF>

% Read synthetic DCD files: little- and big-endian, with and without unit
% cell, with a fourth coordinate, X-PLOR format, atom selection, an
% incomplete last frame, and files that are not supported

rng(1)
nAtoms = 6;
nFrames = 4;
X = 10*randn(3,nAtoms,nFrames);
ref = permute(double(single(X)),[3 1 2]);
delta = 0.040910;  % MD time step, AKMA units
nSavc = 50;
dt = nSavc*delta*48.88821e-15;  % s

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@()rmdir(folder,'s'));
FileName = fullfile(folder,'traj.dcd');
ok = false(1,0);

% CHARMM/NAMD format with and without unit cell, with fourth coordinate,
% little- and big-endian; X-PLOR format
formats = {
  'ieee-le', true,  false, false
  'ieee-be', false, false, false
  'ieee-le', false, true,  false
  'ieee-be', true,  true,  false
  'ieee-le', false, false, true
  };
for k = 1:size(formats,1)
  writedcd(FileName,formats{k,:},X,delta,nSavc,0);
  Traj = runprivate('md_readdcd',FileName);
  % time step is stored in double (X-PLOR) or single precision (CHARMM)
  if formats{k,4}
    dtRef = dt;
  else
    dtRef = nSavc*double(single(delta))*48.88821e-15;
  end
  ok(end+1) = isequal(Traj.xyz,ref) && Traj.nAtoms==nAtoms && ...
    Traj.nFrames==nFrames && abs(Traj.dt/dtRef-1)<1e-12; %#ok<AGROW>
end

% Atom selection, by indices and by logical mask
writedcd(FileName,'ieee-le',true,false,false,X,delta,nSavc,0);
idx = [5 2 3];
Traj = runprivate('md_readdcd',FileName,idx);
ok(end+1) = isequal(Traj.xyz,ref(:,:,idx));
Traj = runprivate('md_readdcd',FileName,ismember(1:nAtoms,idx));
ok(end+1) = isequal(Traj.xyz,ref(:,:,sort(idx)));

% Incomplete last frame: warning, and the complete frames are returned
fid = fopen(FileName,'r'); bytes = fread(fid,Inf,'*uint8'); fclose(fid);
fid = fopen(FileName,'w');
fwrite(fid,bytes(1:end-10));
fclose(fid);
lastwarn('');
warnState = warning('off','EasySpin:IncompleteFrame');
Traj = runprivate('md_readdcd',FileName);
warning(warnState);
[~,warnId] = lastwarn;
ok(end+1) = strcmp(warnId,'EasySpin:IncompleteFrame') && ...
  isequal(Traj.xyz,ref(1:end-1,:,:));

% Fixed atoms are not supported
writedcd(FileName,'ieee-le',true,false,false,X,delta,nSavc,2);
try
  runprivate('md_readdcd',FileName);
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'fixed atoms');
end

end

%-------------------------------------------------------------------------------
% Write a DCD file as Fortran unformatted records
function writedcd(FileName,byteOrder,hasUnitCell,has4D,isXPLOR,X,delta,nSavc,nFixed)
[~,nAtoms,nFrames] = size(X);
fid = fopen(FileName,'w',byteOrder);
% Header record 1: 'CORD' and 20 control integers, with the time step in
% control(10) (CHARMM, single precision) or control(10:11) (X-PLOR, double)
fwrite(fid,84,'int32');
fwrite(fid,'CORD','char');
fwrite(fid,[nFrames 0 nSavc nFrames*nSavc 0 0 0 0 nFixed],'int32');
if isXPLOR
  fwrite(fid,delta,'float64');
  fwrite(fid,zeros(1,9),'int32');  % control(12:20), version 0
else
  fwrite(fid,delta,'float32');
  fwrite(fid,[hasUnitCell has4D zeros(1,7) 24],'int32');  % control(11:20)
end
fwrite(fid,84,'int32');
% Header record 2: two title lines
title = char(repmat(' ',2,80));
fwrite(fid,[4+numel(title) 2],'int32');
fwrite(fid,title.','char');
fwrite(fid,4+numel(title),'int32');
% Header record 3: number of atoms
fwrite(fid,[4 nAtoms 4],'int32');
% Frames
for k = 1:nFrames
  if hasUnitCell
    fwrite(fid,48,'int32');
    fwrite(fid,[30 0 30 0 0 30],'float64');
    fwrite(fid,48,'int32');
  end
  for c = 1:3+has4D
    fwrite(fid,4*nAtoms,'int32');
    if c<=3
      fwrite(fid,X(c,:,k),'float32');
    else
      fwrite(fid,zeros(1,nAtoms),'float32');
    end
    fwrite(fid,4*nAtoms,'int32');
  end
end
fclose(fid);
end

function ok = test() %#ok<FNDEF>

% Scaling by microwave power for 2D power sweeps. MP in the .par file is the
% power of the first slice.

files = {'EMX_2Dpowersweep.par','EMX_Acquisit_power2d.par'};
attenuation = {23:-2:-1, 44:-3:8}; % dB
maxPower = 200; % power at 0 dB attenuation, mW

for k = numel(files):-1:1
  file = ['eprfiles/' files{k}];
  [~,y] = eprload(file);
  [~,yP] = eprload(file,'P');
  mwPower = maxPower*10.^(-attenuation{k}/10);
  ok(k) = areequal(yP.*sqrt(mwPower),y,5e-3,'rel'); % MP has limited precision
end

end

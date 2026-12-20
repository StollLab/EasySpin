function ok = test(opt) %#ok<FNDEF>

% Test scaling functionality for BES3T files (.DTA/.DSC)

file = 'eprfiles/E580_Xepr26b6_cwX_WillMyers.DTA';

% Load data, scaled and unscaled
yG = eprload(file,'G'); % receiver gain
yP = eprload(file,'P'); % microwave power
yc = eprload(file,'c'); % conversion/sampling time
yT = eprload(file,'T'); % temperature
%yn = eprload(file,'n'); % number of scans
[x,y,p] = eprload(file);

% Undo the scaling
yG = yG*(10.^(p.RCAG/20));
yP = yP*sqrt(p.MWPW*1000);
yc = yc*(p.SPTP*1000);
yT = yT/p.STMP;

% All spectra must be identical
thr = 1e-8;
ok = [areequal(y,yc,thr,'rel') areequal(y,yG,thr,'rel') areequal(y,yP,thr,'rel') areequal(y,yT,thr,'rel')];

% Data with two values per point: scaling is applied to each of them
file = 'eprfiles/calib_10dB_RT_9370-9440mT_lin_1G.DTA';
[~,y2,p2] = eprload(file);
factor = [1/p2.AVGS 10^(-p2.RCAG/20) 1/sqrt(p2.MWPW*1000) 1/(p2.SPTP*1000)];
codes = 'nGPc';
for c = 1:numel(codes)
  y2s = eprload(file,codes(c));
  ok(end+1) = iscell(y2s) && numel(y2s)==2 && ...
    areequal(y2s{1},y2{1}*factor(c),thr,'rel') && areequal(y2s{2},y2{2}*factor(c),thr,'rel'); %#ok<AGROW>
end

% Pulse data with AVGS = 0 (single scan): scaling by number of scans has no effect
file = 'eprfiles/010_cutpp_10kfs.DTA';
[~,y3] = eprload(file);
ok(end+1) = areequal(eprload(file,'n'),y3,thr,'rel');

% Pulse data cannot be scaled by gain, conversion time, or power
for code = 'GcP'
  try
    eprload(file,code);
    ok(end+1) = false; %#ok<AGROW>
  catch err
    ok(end+1) = contains(err.message,'not CW-EPR data'); %#ok<AGROW>
  end
end

if opt.Display
  plot(x,y,x,yc,x,yG,x,yP);
  legend('data','conversion time','gain','power');
  legend boxoff
end

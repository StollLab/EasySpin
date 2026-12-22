function ok = test(opt)  %#ok<FNDEF>

BaseDir = 'eprfiles/';

%-------------------------------------------------
% Test: Read several formats
%-------------------------------------------------

% Bruker files; match extensions case-insensitively, so that each file is
% read once both on case-insensitive (Windows, macOS) and case-sensitive
% (Linux) file systems
Extensions = {'.dsc','.dta','.par','.spc'};
Files = dir(BaseDir);
[~,~,FileExt] = cellfun(@fileparts,{Files.name},'UniformOutput',false);
Files = Files(ismember(lower(FileExt),Extensions));

for iFile = 1:numel(Files)
  if (opt.Display)
    disp(Files(iFile).name);
  end
  clear data pars;
  data = eprload([BaseDir Files(iFile).name]);
  [x,data] = eprload([BaseDir Files(iFile).name]);
  [x,data,pars] = eprload([BaseDir Files(iFile).name]);
  readerr(iFile) = false;
  if ~iscell(data)
    if any(isnan(data(:)))
      readerr(iFile) = true;
      disp([  '   ' Files(iFile).name]);
    end
  end
  if (opt.Display)
    subplot(2,1,1);
    plot(real(data));
    subplot(2,1,2);
    plot(imag(data+0i));
    pause
  end
end

ok = ~readerr;

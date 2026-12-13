% p_rotdiffusion  Rotational diffusion rates from Sys.tcorr, logtcorr, Diff, logDiff
%
%   Diff = p_rotdiffusion(Sys,required)
%
%   Input:
%     Sys       spin system structure, uses tcorr, logtcorr, Diff, logDiff
%     required  true if the calculation needs finite diffusion rates, false
%               if the rates can be absent or infinite (isotropic limit)
%
%   Output:
%     Diff      principal values of the rotational diffusion tensor, in s^-1
%               (1x3 array), or [] if none of the fields is given
%
%   Only one of the four fields can be given. Empty fields count as not
%   given. Each field can have 1 (isotropic), 2 (axial, [xy z]) or 3
%   (rhombic) elements. A correlation time of zero gives an infinite rate.

function Diff = p_rotdiffusion(Sys,required)

% Find the given field
fields = {'tcorr','logtcorr','Diff','logDiff'};
isGiven = false(1,numel(fields));
for k = 1:numel(fields)
  isGiven(k) = isfield(Sys,fields{k}) && ~isempty(Sys.(fields{k}));
end
if sum(isGiven)>1
  error('Only one of Sys.tcorr, Sys.logtcorr, Sys.Diff, and Sys.logDiff is allowed.');
end
if ~any(isGiven)
  if required
    error('One of Sys.tcorr, Sys.logtcorr, Sys.Diff, and Sys.logDiff is required.');
  end
  Diff = [];
  return
end
field = fields{isGiven};
value = Sys.(field);

% Check the value
if ~isnumeric(value) || ~isreal(value) || any(isnan(value(:))) || numel(value)>3
  error('Sys.%s must contain 1, 2 or 3 real numbers (isotropic, axial, rhombic).',field);
end
if any(strcmp(field,{'tcorr','Diff'})) && any(value(:)<0)
  error('Sys.%s cannot be negative.',field);
end
if strcmp(field,'logtcorr') && any(value(:)>=0)
  error('Sys.logtcorr must be negative.');
end

% Convert to diffusion rate, using tcorr = 1/(6*Diff)
switch field
  case 'tcorr',    Diff = 1/6./value;
  case 'logtcorr', Diff = 1/6./10.^value;
  case 'Diff',     Diff = value;
  case 'logDiff',  Diff = 10.^value;
end

% Expand to three principal values
switch numel(Diff)
  case 1, Diff = Diff([1 1 1]);
  case 2, Diff = Diff([1 1 2]);
end
Diff = reshape(Diff,1,3);

if required
  if any(isinf(Diff))
    error('Sys.%s gives an infinite rotational diffusion rate. The rate must be finite.',field);
  elseif any(Diff>1e12)
    fprintf('Diffusion rate very fast. Simulation might not converge.\n');
  elseif any(Diff<1e3)
    fprintf('Diffusion rate very slow. Simulation might not converge.\n');
  end
end

end

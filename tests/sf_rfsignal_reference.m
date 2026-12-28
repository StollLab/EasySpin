function ok = test() %#ok<FNDEF>

% sf_rfsignal gives the sum of trace(D*U*G*U') over terms and units, with an
% explicit average over the phase of the RF pulse. The RF phase phi turns
% the propagator U of the whole nuclear space into d.*U.*d' with
% d = exp(-1i*phi*f), where f are the labels of the RF frame.
% - random complex matrices without symmetry, so that every element must
%   enter with the right indices
% - one factor with 2, 3 and 4 levels, and products of 2 and 3 factors
% - labels that change with the RF frequency and the unit
% - one term, one RF frequency, one unit
% - real (not complex) matrices
% - invalid inputs are rejected

rng(1);

% levels of the factors, numbers of terms, RF frequencies and units
cases = {2,3,5,4; 3,3,5,4; 4,2,6,3; [2 2],3,5,4; [3 2],3,5,2; [2 3],3,5,2; ...
  [3 2 2],2,4,2; 3,1,5,2; [2 2],3,1,2; [2 2],3,5,1; 2,1,1,1};
nCases = size(cases,1);
ok = false(1,nCases);
for c = 1:nCases
  [G,D,U,f] = randomInput(cases{c,:});
  y = runprivate('sf_rfsignal',G,D,U,f);
  ok(c) = areequal(y,phaseAverage(G,D,U,f),1e-12,'rel');
end

% real matrices, as with mixed real and complex inputs
[G,D,U,f] = randomInput([3 2],2,4,2);
G = real(G);
U{2} = real(U{2});
y = runprivate('sf_rfsignal',G,D,U,f);
ok(end+1) = areequal(y,phaseAverage(G,D,U,f),1e-12,'rel');

% invalid inputs
[G,D,U,f] = randomInput([3 2],2,4,2);
fHalf = f; fHalf{1}(1) = 0.5;
fLarge = f; fLarge{1}(1) = 3;
fNaN = f; fNaN{2}(1) = NaN;
invalid = {{G,D(:,:,1,:),U,f}, {G,D,U(1),f}, {G,D,U(1),f(1)}, {G,D,{U{1},U{2}(:,:,1:3,:)},f}, ...
  {G,D,U,{f{1},f{2}(:,1:3,:)}}, {G,D,U,fHalf}, {G,D,U,fLarge}, {G,D,U,fNaN}, {G,D,U{1},f{1}}, {G,D,U}};
messages = {'matching size','one cell per factor','product of the numbers','matching size', ...
  'nk x nFreqs x nUnits','integers','integers','integers','cell arrays','4 input arguments'};
for k = 1:numel(invalid)
  try
    runprivate('sf_rfsignal',invalid{k}{:});
    ok(end+1) = false; %#ok<AGROW>
  catch err
    ok(end+1) = contains(err.message,messages{k}); %#ok<AGROW>
  end
end

end

%-------------------------------------------------------------------------------
% randomInput: random matrices and labels, nk = numbers of levels of the
% factors
function [G,D,U,f] = randomInput(nk,nTerms,nFreqs,nUnits)
n = prod(nk);
G = complexRandom([n n nTerms nUnits]);
D = complexRandom([n n nTerms nUnits]);
U = cell(1,numel(nk));
f = cell(1,numel(nk));
for k = 1:numel(nk)
  U{k} = complexRandom([nk(k) nk(k) nFreqs nUnits]);
  f{k} = randi([-(nk(k)-1) nk(k)-1],[nk(k) nFreqs nUnits]);
end
end

function X = complexRandom(siz)
X = complex(randn(siz),randn(siz));
end

%-------------------------------------------------------------------------------
% phaseAverage: signal from the explicit average over RF phases. The phase
% dependence contains harmonics up to twice the largest difference of two
% labels, so the average over more than that number of equally spaced
% phases is exact.
function y = phaseAverage(G,D,U,f)
[~,~,nTerms,nUnits] = size(G);
nFreqs = size(f{1},2);
y = zeros(1,nFreqs);
for iUnit = 1:nUnits
  for iF = 1:nFreqs
    U0 = 1;
    f0 = 0;
    for k = 1:numel(U)
      U0 = kron(U0,U{k}(:,:,iF,iUnit));
      f0 = reshape(f{k}(:,iF,iUnit) + f0.',[],1);  % last factor fastest
    end
    nPhases = 2*(max(f0)-min(f0)) + 1;
    for phi = (0:nPhases-1)*2*pi/nPhases
      d = exp(-1i*phi*f0);
      Uphi = d.*U0.*d';
      for t = 1:nTerms
        y(iF) = y(iF) + trace(D(:,:,t,iUnit)*Uphi*G(:,:,t,iUnit)*Uphi')/nPhases;
      end
    end
  end
end
end

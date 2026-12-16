function ok = test(opt) %#ok<FNDEF>

% Check that supplying a pseudopotential energy function to stochtraj_diffusion 
% generates a proper distribution of orientations.

rng(1)

% generate Euler angle grids
N = 70;

na = N+1;
nb = N/2+1;
ng = N+1;

alphaGrid = linspace(0, 2*pi, na);
betaGrid = linspace(0, pi, nb);
gammaGrid = linspace(0, 2*pi, ng);

pdf = orientationpdf(alphaGrid,betaGrid,gammaGrid);
pdf = pdf/sum(pdf(:));
PDF = pdf;
PDF(PDF<1e-10) = 1e-10;
U = -log(PDF);

Sys.tcorr = 10e-9;
Sys.Potential = U;

Par.dt = Sys.tcorr/20;
Par.nSteps = ceil(400*Sys.tcorr/Par.dt);
Par.nTraj = 400;

nTraj = Par.nTraj;
nSteps = Par.nSteps;

% Generate quaternion trajectories
[~,~,qTraj] = stochtraj_diffusion(Sys,Par);
reverse = repmat(qTraj(1,:,:)<0,[4,1,1]);
qTraj(reverse) = -qTraj(reverse);

alphaBins = linspace(0, 2*pi, na);
betaBins = linspace(0, pi, nb);
gammaBins = linspace(0, 2*pi, ng);
binCenters = @(edges) (edges(1:end-1)+edges(2:end))/2;
alphaCenters = binCenters(alphaBins);
betaCenters = binCenters(betaBins);
gammaCenters = binCenters(gammaBins);

% accumulate 3D histogram over all trajectories
Hist3D = zeros(na-1,nb-1,ng-1);
N = round(nSteps/2);
for iTraj = 1:nTraj
  % discard first half of each trajectory
  [alpha, beta, gamma] = quat2euler(qTraj(:,N:end,iTraj),'active');

  % calculate 3D histogram
  Hist3D = Hist3D + histcnd([alpha;beta;gamma].',...
                            {alphaBins,betaBins,gammaBins});
end

Hist3D = Hist3D/sum(Hist3D(:));  % normalize

% expected distribution at the bin centers, including the sin(beta) volume element
pdf = orientationpdf(alphaCenters,betaCenters,gammaCenters).*sin(betaCenters);
pdf = pdf/sum(pdf(:));

rmsd = calc_rmsd(pdf, Hist3D);

ok = rmsd<0.05 && all(~isnan(Hist3D(:)));
% error if numerical result does not match analytical result

if opt.Display
  subplot(1,2,1)
  slice(alphaCenters, ...
        betaCenters, ...
        gammaCenters, ...
        permute(Hist3D, [2 1 3]), ...
        alphaCenters(1), pi/2, gammaCenters(1))
  xlabel('alpha')
  ylabel('beta')
  zlabel('gamma')
  title('Histogram')
  colormap hsv

  subplot(1,2,2)
  slice(alphaCenters, ...
        betaCenters, ...
        gammaCenters, ...
        permute(pdf, [2 1 3]), ...
        alphaCenters(1), pi/2, gammaCenters(1))
  xlabel('alpha')
  ylabel('beta')
  zlabel('gamma')
  title('PDF from potential')
  colormap hsv
end


% Helper function to compare numerical result with analytic expression
% -------------------------------------------------------------------------

function rmsd = calc_rmsd(PotFun, Hist3D)

residuals = Hist3D - PotFun;
rmsd = sqrt(mean(residuals(:).^2))/max(PotFun(:));

end

end

% Orientational distribution (unnormalized) on the grid defined by the Euler
% angle vectors a, b, g: sum of two products of wrapped Gaussians
% -------------------------------------------------------------------------

function pdf = orientationpdf(a,b,g)

fwhm = 80/180*pi;
wg = @(x,x0,range) runprivate('wrappedgaussian',x,x0,fwhm,range);

[pdfa,pdfb,pdfg] = ndgrid(wg(a,pi/2,[0,2*pi]),wg(b,0,[0,pi]),wg(g,0,[0,2*pi]));
pdf1 = pdfa.*pdfb.*pdfg;

[pdfa,pdfb,pdfg] = ndgrid(wg(a,pi/4,[0,2*pi]),wg(b,pi/2,[0,pi]),wg(g,3*pi/4,[0,2*pi]));
pdf2 = pdfa.*pdfb.*pdfg;

pdf = pdf1 + pdf2;

end

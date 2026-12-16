% mdhmm_kmeans  Perform k-means clustering on input data using random
%                  initialization
%
%   [idxBest,centroidsBest] = mdhmm_kmeans(data,nClusters,nRepeats)
%
%
%     data           numeric matrix, size = (nPoints,nDims)
%                    input data
%
%     nClusters      integer
%                    number of clusters to assign
%
%     nRepeats       integer
%                    number of times to repeat the clustering, where the
%                    final result is chosen as the one the gave the least
%                    sum of distances
%
%     centroids0     numeric matrix, size = (nClusters,nDims)
%                    (optional) initial cluster centroids
%
%     verbosity      0 or 1
%                    if set to 1, display information regarding the
%                    progress
%    
%   Output:
%
%     idxBest        numeric matrix, size = (nPoints,1)
%                    cluster assignments using integers in range
%                    (1,nClusters)
%
%     centroidsBest  numeric matrix, size = (nClusters,nDims)
%                    coordinates of centroids

function [idxBest, centroidsBest] = mdhmm_kmeans(data,nClusters,nRepeats,centroids0,verbosity)

if ~exist('nRepeats','var'), nRepeats = 1; end
if ~exist('centroids0','var'), centroids0 = []; end
if ~exist('verbosity','var'), verbosity = 0; end

maxIterations = 500;
centroidsChangeThreshold = 1e-4; % radians

[nPoints, nDims] = size(data);
if nPoints < nClusters
  error('The number of data points (%d) must be at least the number of clusters (%d).',nPoints,nClusters)
end

if ~isempty(centroids0)
  if size(centroids0,2) ~= nDims
    error('centroids0 must have exactly %d columns.',nDims)
  end
  if size(centroids0,1) > nClusters
    error('centroids0 must have at most %d rows.',nClusters)
  end
  nRepeats = 1;
end

% center and scale data
% data = data - mean(data,1);
% data = data./max(data,[],1);

idxClustersAll = {1,nRepeats};
centroidsAll = {1,nRepeats};
sumdist2 = zeros(1,nRepeats);

for iRepeat = 1:nRepeats
  
  centroids = zeros(nClusters,nDims);

  % Initialize centroids and cluster indices
  if ~isempty(centroids0)
    nClusters0 = size(centroids0,1);
    centroids(1:nClusters0,:) = centroids0;
    if nClusters0 < nClusters
      % generate additional clusters using random samples from data
      randidx = randperm(nPoints,nClusters-nClusters0);
      centroids(nClusters0+1:nClusters,:) = data(randidx,:);
    end
  else
%     randidx = randperm(nPoints,nClusters);
%     centroids = data(randidx,:);
    centroids = kppseed(data, nClusters);
  end

  for iIter = 1:maxIterations

    centroidsLast = centroids;

    % Assignment step
    distances2 = calcdistances(data, centroids);
    [minDistances2, idxClusters] = min(distances2,[],2);

    % Clusters without data points take over the data point that is farthest
    % from its centroid, from a cluster that keeps at least one point
    nMembers = accumarray(idxClusters,1,[nClusters 1]);
    for iCluster = find(nMembers==0).'
      dist2 = minDistances2;
      dist2(nMembers(idxClusters)<2) = -1;
      [~,iPoint] = max(dist2);
      nMembers(idxClusters(iPoint)) = nMembers(idxClusters(iPoint)) - 1;
      nMembers(iCluster) = 1;
      idxClusters(iPoint) = iCluster;
      minDistances2(iPoint) = 0;
    end

    % Update step
    for iCluster = 1:nClusters
      centroids(iCluster,:) = calc_centroids_pbc(data(idxClusters==iCluster,:));
    end

    centroidsChange = dist_pbc(centroids,centroidsLast);
    if iIter > 1
      if max(abs(centroidsChange(:))) < centroidsChangeThreshold, break, end
    end

  end

  if iIter == maxIterations
    warning('Centroid changes did not converge within %d iterations.', maxIterations)
  end
  
  centroids = centroidsLast;
  
  sumdist2(1,iRepeat) = sum(minDistances2);
  
  if verbosity
    fprintf('    repeat %d: best sum of squared distances is %0.3f after %d iterations\n',iRepeat,sumdist2(1,iRepeat),iIter);
  end
  
  idxClustersAll{iRepeat} = idxClusters;
  centroidsAll{iRepeat} = centroids;
  
end

[~,iBest] = min(sumdist2,[],2);
idxBest = idxClustersAll{iBest};
centroidsBest = centroidsAll{iBest};

end

% Helper functions
% -------------------------------------------------------------------------

function centroids = kppseed(data,nClusters)
% Initial centroids for k-means clustering, using k-means++: the first
% centroid is a random data point, and each further centroid is a data point
% chosen with probability proportional to the squared distance to the nearest
% centroid chosen so far.
% Arthur, Vassilvitskii, Proc. 18th ACM-SIAM Symposium on Discrete Algorithms,
% 1027 (2007), https://dl.acm.org/doi/10.5555/1283383.1283494

nPoints = size(data,1);
centroids = zeros(nClusters,size(data,2));
centroids(1,:) = data(randi(nPoints),:);
minDist2 = Inf(nPoints,1);  % squared distance to the nearest centroid
for k = 2:nClusters
  minDist2 = min(minDist2,sum(dist_pbc(data,centroids(k-1,:)).^2,2));
  cumDist2 = cumsum(minDist2);
  iPoint = find(rand*cumDist2(end)<cumDist2,1);
  if isempty(iPoint)  % all data points coincide with centroids
    iPoint = randi(nPoints);
  end
  centroids(k,:) = data(iPoint,:);
end

end

function distances2 = calcdistances(data, centroids)

nPoints = size(data, 1);
nClusters = size(centroids, 1);

distances2 = zeros(nPoints,nClusters);
for k = 1:nClusters
  differences = pi - abs(pi - abs(data-centroids(k,:)));
  distances2(:,k) = sum(differences.^2, 2);

end

end

function dist = dist_pbc(x1,x2)
% Distance between two angles x1 and x2, taking circular nature into account
dist = pi - abs(pi - abs(x1-x2));
end

function centroids = calc_centroids_pbc(x)
% Calculate centroid coordinates while accounting for periodic boundary
% conditions

refPoint = x(1,:);

% Unwrap points with respect to the reference point
distances = x - refPoint;
distances(distances>pi) = distances(distances>pi) - 2*pi;
distances(distances<-pi) = distances(distances<-pi) + 2*pi;
xUnwrapped = refPoint + distances;

% Wrap centroids as needed
centroids = mean(xUnwrapped,1);
centroids(centroids>pi) = mean(centroids(centroids>pi) - 2*pi,1);
centroids(centroids<-pi) = mean(centroids(centroids<-pi) + 2*pi,1);

end
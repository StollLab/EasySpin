function ok = test() %#ok<FNDEF>

% Clusters without data points, from a duplicated and a distant initial
% centroid, take over data points from other clusters

x = [0 0.1 0.2 2 2.1 2.2].';
centroids0 = [0.1; 0.1; 2.1; -3];
nClusters = size(centroids0,1);
idx = runprivate('mdhmm_kmeans',x,nClusters,1,centroids0);

nMembers = accumarray(idx,1,[nClusters 1]);
ok(1) = all(nMembers>=1);
% points of the two groups are never in the same cluster
ok(2) = isempty(intersect(idx(1:3),idx(4:6)));

% Cluster 1 has two points initially and loses both in the second iteration
x = [-0.5 -0.4 0.8 0.5 0.3 0.5].';
centroids0 = [0.05; -0.9; 0.7];
idx = runprivate('mdhmm_kmeans',x,3,1,centroids0);
ok(3) = all(accumarray(idx,1,[3 1])>=1);

% fewer data points than clusters
try
  runprivate('mdhmm_kmeans',x(1:2),3,1);
  ok(4) = false;
catch
  ok(4) = true;
end

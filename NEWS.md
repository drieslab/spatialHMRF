# spatialHMRF 0.1.2

* Fits with many features use the data again: densities, domain
  probabilities and the likelihood stay on the log scale. Before, beyond a
  few hundred features every density fell below the `exp()` clip and the
  domains came from the spatial prior alone. Fits with fewer features give
  the same domains.
* Faster with many features: Mahalanobis distances through one triangular
  solve, log determinants for the damping, and each block's network rows
  taken once per fit.

# spatialHMRF 0.1.1

* `zscore = "feature"` scales each feature across cells, for a few features
  on different scales such as module scores.
* Fits survive degenerate domains: one-cell start clusters, emptied domains,
  and covariances that lose positive definiteness (the damping grows).

# spatialHMRF 0.1.0

* First version: `hmrf()`, `hmrf_init()`, `hmrf_adjacency()`, `hmrf_blocks()`.
* k-means start: `nstart` restarts on a `subsample` of cells, the best 10
  refined on all cells.
* EM stops when fewer than `label_tol` of the cells change domain;
  densities through Cholesky factors.

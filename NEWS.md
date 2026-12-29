# spdeST 0.0.1.9088

* The package compiles with RcppEigen 0.5 (Eigen 5), which removed
  `MappedSparseMatrix`, and with the earlier versions.
* New calculation kernels, compiled for AVX-512, for AVX2 and FMA, and for any
  other processor; the copy is chosen at run time. A supernodal sparse Cholesky
  factorization serves `spdeST.estimate()` and the curvature matrices, and the
  eigenvalues of the pairs are computed for eight pairs at once. The model, the
  tests and their approximations are unchanged; the estimates agree with the
  earlier ones within the tolerance of the optimizer.

# spdeST 0.0.1.9087

* `spdeST.wgcna()`: a gene without any discovered pair in its block is
  unassigned (grey), and a module that keeps fewer than `minClusterSize` genes
  is dropped. The tree cut alone put genes whose similarity is 0 with every
  other gene into modules when a block had almost no discovered pair.

# spdeST 0.0.1.9086

* `spdeST.wgcna()` follows the WGCNA guidance: power 12 for the signed network,
  `deepSplit = 2`, minimum module size 20, and modules with close eigengenes
  are merged (`mergeCutHeight = 0.15`). The correlation of two eigengenes is
  computed from the similarity matrix, which gives the value of
  `WGCNA::mergeCloseModules()` when the similarity is a sample correlation.

# spdeST 0.0.1.9085

* New `spdeST.clustertest()` tests clusters of features against single
  features. The score vectors of the members of a cluster are summed,
  `a_S = sum_g a_g`, and the score of the cluster with a feature `c` is
  `U = a_S' a_c`. Given `a_S`, the score of a feature whose field is unrelated
  to those of the members is a linear form of `a_c` with variance
  `a_S' M_c a_S`, whatever the dependence among the members, so its p-value
  is the normal tail of `U / sqrt(a_S' M_c a_S)` (the saddlepoint
  approximation of a linear form of a Gaussian vector). The test holds for
  clusters chosen from other features, such as RNA modules of
  `spdeST.wgcna()` tested against proteins or chromatin features. Each row
  also gives the pooled estimate `rho = U / tr(M_S M_c)`, the within-cluster
  estimate `rho_cluster` and `k = rho / sqrt(rho_cluster)`, the correlation of
  the feature with the common factor of the cluster. `exclude` leaves chosen
  members out of a cluster for a feature (for example the RNA of the gene of
  a chromatin window), and `groups` combines sets of features against every
  cluster: pooled estimates and the Cauchy combination of their p-values.
  The products run in two compiled kernels.

# spdeST 0.0.1.9084

* `spdeST.wgcna()` builds the network from the discoveries of
  `spdeST.test()`: the similarity of a discovered pair is `U / t1`, that of
  every other pair is 0. The ratio of a score and an information that are
  both near zero estimates nothing, and it was the source of the estimates
  far outside `[-1, 1]`. The requirement that every pair of a block be held
  by the test is removed (`keep = "discoveries"` is enough); the network
  returns `pairs`, the number of discovered pairs of the block.

# spdeST 0.0.1.9083

* Removed the compiled entries that only the deleted tests called
  (`mgcvst_spa_quadform_cpp`, `mgcvst_spa_cpp`, `mgcvst_pair_trace_powers_cpp`)
  and `.mgcvst_pair_input_hash()`, which nothing calls.

# spdeST 0.0.1.9082

* Removed what the package no longer uses: the testthat suite with `testthat`
  and `CompQuadForm` in Suggests, the estimation signature stored in the fit
  of `spdeST.estimate()` (nothing read it), `.mgcvst_store_has()`, the figure
  `man/figures/inla3d-snap25.png`, and the ignore rules of directories that no
  longer exist. The entries of earlier development versions are removed from
  this file; they described mechanisms that have been deleted.
* No function of the package writes a checkpoint. `spdeST.test()` keeps its
  score states and pair shards in `tempdir()` (which follows `TMPDIR`) and
  removes them when the call returns or fails.
* All p-values are computed by saddlepoint approximation.

# Number the modules 1..K by decreasing size; 0 stays unassigned.
.mgcvst_wgcna_number <- function(labels) {
  size <- table(labels[labels > 0L])
  level <- as.integer(names(size))[order(-as.integer(size), as.integer(names(size)))]
  out <- match(labels, level, nomatch = 0L)
  names(out) <- names(labels)
  out
}

# Merge the modules whose eigengenes are close, as WGCNA::mergeCloseModules()
# does: average linkage of 1 - cor(eigengenes), cut at `height`, repeated until
# no modules merge. The eigengene correlations, and the correlation of every
# feature with the eigengene of its module (kME), come from the similarity.
.mgcvst_wgcna_merge <- function(similarity, labels, height) {
  labels <- .mgcvst_wgcna_number(labels)
  repeat {
    k <- max(labels)
    if (k < 1L) {
      return(list(labels = labels, eigengene_correlation = matrix(0, 0L, 0L),
                  kME = rep(NA_real_, length(labels))))
    }
    E <- mgcvst_module_eigengenes_cpp(similarity, labels, k)
    if (k < 2L) break
    H <- fastcluster::hclust(stats::as.dist(1 - E$correlation), method = "average")
    branch <- stats::cutree(H, h = height)
    if (max(branch) == k) break
    merged <- c(0L, branch)[labels + 1L]
    names(merged) <- names(labels)
    labels <- .mgcvst_wgcna_number(merged)
  }
  list(labels = labels, eigengene_correlation = E$correlation, kME = E$kME)
}

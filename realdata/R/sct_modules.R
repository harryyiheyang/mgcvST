# One data set: gene modules of the standard route, the Pearson correlation of SCTransform residuals, next to the
# modules of the NB route (out/<data>_<branch>/module-genes.csv).
#   residuals  sctransform::vst() on the counts of all input genes (log10 total UMI), Pearson residuals clipped at
#              sqrt(n), the cell type removed by regression on the factor (its group means), standardized by gene;
#              with `coordinates` the regression also holds the coordinates (x, y; in 3D x, y, z), linear
#   genes      same: the fitted genes of the NB route; hvg: the N_VAR genes of largest residual variance
#   modules    the steps and the defaults of spdeST.wgcna(), with the Pearson correlation of every pair as similarity
# Writes <root>/out/<data>_<branch>_sct_<same|hvg>/, with `coordinates` _sctxyz_ for _sct_ (overwriting): module-genes.csv; prints the modules and the
# overlap of the modules of the two routes. Usage: Rscript --vanilla R/sct_modules.R <root> <magic3d|visium_b> [coordinates]
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE)
data <- match.arg(args[2L], c("magic3d", "visium_b"))
xyz <- length(args) > 2L; if (xyz) match.arg(args[3L], "coordinates")
source(file.path(root, "R", "common.R")); rd_load()
N_VAR <- 3000L; N_FIT <- 2000L; MIN_CELLS <- 5L; SEED <- 20261123L; BLOCK <- 500L; DETECT <- 0.995
branch <- c(magic3d = "with_celltype", visium_b = "celltype")[[data]]
ours <- file.path(root, "out", paste0(data, "_", branch))
options(width = 250)

# ---- inputs --------------------------------------------------------------------------------------------------
if (data == "magic3d") {
  dir <- normalizePath(Sys.getenv("MAGIC_DATA"), mustWork = TRUE)
  genes <- read.csv(file.path(dir, "genes.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  geo <- readRDS(file.path(dir, "geometry.rds")); point <- as.character(geo$data$point_id)
  celltype <- factor(geo$data$celltype, levels = geo$celltype_levels)
  P <- as.matrix(geo$data[, c("x_mm", "y_mm", "z_mm")]); rm(geo)
  C <- methods::as(Matrix::readMM(gzfile(file.path(dir, "counts.mtx.gz"))), "CsparseMatrix")
  id <- as.character(genes[[1L]]); symbol <- if ("symbol" %in% names(genes)) genes$symbol else id
} else {
  x <- readRDS(file.path(root, "input", "visium_b_inputs.rds"))
  C <- methods::as(methods::as(as.matrix(x$Y), "sparseMatrix"), "CsparseMatrix")
  id <- as.character(x$feature_id); symbol <- as.character(x$gene)
  celltype <- factor(x$D$cell_type); point <- as.character(seq_len(ncol(C)))
  P <- as.matrix(x$D[, c("x", "y")]); rm(x)
}
if (!identical(dim(C), c(length(id), length(point))) || length(celltype) != ncol(C) || anyNA(celltype))
  stop("The counts, genes and observations do not match.")
dimnames(C) <- list(id, point); celltype <- droplevels(celltype); n <- ncol(C)
G0 <- read.csv(file.path(ours, "module-genes.csv"), stringsAsFactors = FALSE)
feat <- read.csv(file.path(ours, "features.csv"), stringsAsFactors = FALSE)
same <- feat$feature_id[feat$spatial_available]
own <- G0[[if ("feature_id" %in% names(G0)) "feature_id" else "ensembl"]]
if (!setequal(same, own)) stop("module-genes.csv does not hold the fitted genes.")

# ---- residuals -----------------------------------------------------------------------------------------------
set.seed(SEED)
vst <- sctransform::vst(C, n_genes = N_FIT, min_cells = MIN_CELLS, residual_type = "pearson", verbosity = 1)
if (!all(same %in% rownames(vst$y))) stop(sum(!same %in% rownames(vst$y)), " fitted genes are not in the SCTransform output.")
rv <- vst$gene_attr[rownames(vst$y), "residual_variance"]
sets <- list(same = same, hvg = rownames(vst$y)[utils::head(order(-rv), N_VAR)])
used <- union(sets$same, sets$hvg); Y <- vst$y; rm(vst, C); invisible(gc())
Z <- matrix(0, n, length(used)); size <- as.numeric(table(celltype)); g <- as.integer(celltype); b <- sqrt(n)
centre <- function(E) E - (rowsum(E, g, reorder = TRUE) / size)[g, , drop = FALSE]
if (nrow(P) != n || anyNA(P)) stop("The coordinates do not match the observations.")
W <- qr.Q(qr(scale(centre(unname(P)))))   # the coordinates given the cell type
for (k in split(seq_along(used), (seq_along(used) - 1L) %/% BLOCK)) {
  E <- t(Y[used[k], , drop = FALSE]); E[E > b] <- b; E[E < -b] <- -b
  E <- centre(E); if (xyz) E <- E - W %*% crossprod(W, E)
  Z[, k] <- sweep(E, 2L, sqrt(colSums(E^2)), "/")
}
rm(Y, E); invisible(gc())
if (any(!is.finite(Z[1L, ]))) stop("A gene has no variance.")
R <- crossprod(Z); rm(Z); invisible(gc()); R[R > 1] <- 1; R[R < -1] <- -1; diag(R) <- 1
dimnames(R) <- list(used, used)
log_msg(data, ": residuals without the cell type", if (xyz) paste(" and", paste(colnames(P), collapse = ", ")), "; ", n, " observations; ", length(sets$same), " genes of the NB route, ", length(sets$hvg), " of largest residual variance, ",
        length(intersect(sets$same, sets$hvg)), " in common.")

# ---- modules -------------------------------------------------------------------------------------------------
para <- spdeST:::.mgcvst_wgcna_parameters(NULL)
network <- function(S) {
  adj <- WGCNA::adjacency.fromSimilarity(S, type = para$networkType, power = para$power)
  TOM <- WGCNA::TOMsimilarity(adj, TOMType = para$TOMType, verbose = 0)
  H <- fastcluster::hclust(stats::as.dist(1 - TOM), method = para$hclustMethod)
  l <- as.integer(dynamicTreeCut::cutreeDynamic(H, distM = 1 - TOM, minClusterSize = para$minClusterSize,
                                                deepSplit = para$deepSplit, verbose = 0))
  names(l) <- rownames(S); m <- spdeST:::.mgcvst_wgcna_merge(S, l, para$mergeCutHeight)
  h <- as.integer(dynamicTreeCut::cutreeDynamic(H, distM = 1 - TOM, minClusterSize = para$minClusterSize, cutHeight = DETECT,
                                                deepSplit = para$deepSplit, verbose = 0))
  names(h) <- rownames(S); h <- spdeST:::.mgcvst_wgcna_merge(S, h, para$mergeCutHeight)$labels
  cat(sprintf("\nWith the tree cut at %.3f (the default of blockwiseModules): %d modules, %d grey, adjusted Rand index with the modules below %.3f\n",
              DETECT, max(h), sum(h == 0L), WGCNA::randIndex(table(h, m$labels))))
  list(unmerged = l, labels = m$labels, kME = m$kME, kWithin = WGCNA::intramodularConnectivity(adj, colors = unname(m$labels))$kWithin)
}
nb <- stats::setNames(G0$module, own); sym <- stats::setNames(symbol, id)
for (s in names(sets)) {
  i <- sets[[s]]; S <- R[i, i]; N <- network(S); l <- unname(N$labels)
  out <- file.path(root, "out", paste0(data, "_", branch, if (xyz) "_sctxyz_" else "_sct_", s)); unlink(out, recursive = TRUE); dir.create(out)
  T <- data.frame(feature_id = i, ensembl = sub("\\.[0-9]+$", "", i), symbol = unname(sym[i]), module = l, kWithin = N$kWithin,
                  kME = N$kME, module_unmerged = unname(N$unmerged), nb_module = unname(nb[i]), stringsAsFactors = FALSE)
  write.csv(T[order(T$module, -T$kWithin), ], file.path(out, "module-genes.csv"), row.names = FALSE)
  r <- S[upper.tri(S)]
  cat(sprintf("\n==== %s, genes: %s. %d genes, %d modules (%d before merging), %d grey\ncorrelation of all pairs, quantiles 1 5 25 50 75 95 99%%: %s\n",
    data, s, length(i), max(l), max(N$unmerged), sum(l == 0L), paste(sprintf("%.3f", stats::quantile(r, RD_PROBS)), collapse = " ")))
  rm(r)
  for (m in seq_len(max(l))) { z <- T[T$module == m, ]; z <- z[order(-z$kWithin), ]; w <- S[l == m, l == m]
    a <- sort(table(z$nb_module[!is.na(z$nb_module)]), decreasing = TRUE)
    cat(sprintf("S%02d %5d genes, median r %.3f, median kME %.2f | %s | NB modules: %s\n", m, nrow(z), stats::median(w[upper.tri(w)]), stats::median(z$kME),
      paste(utils::head(z$symbol, 10L), collapse = " "), paste(sprintf("M%02d:%d", as.integer(names(a)), a)[seq_len(min(6L, length(a)))], collapse = " "))) }
  if (s == "same") {
    cat("\nNB modules in the modules of this route: genes, median r, grey here, largest shares, best Jaccard\n")
    o <- unname(nb[i])
    for (m in seq_len(max(o))) { k <- o == m; a <- sort(table(l[k]), decreasing = TRUE); w <- S[k, k]
      J <- vapply(seq_len(max(l)), function(q) sum(k & l == q) / sum(k | l == q), 0)
      cat(sprintf("M%02d %5d, r %.3f, grey %.0f%% | %s | S%02d %.2f\n", m, sum(k), stats::median(w[upper.tri(w)]), 100 * mean(l[k] == 0L),
        paste(sprintf("S%02d:%d", as.integer(names(a)), a)[seq_len(min(5L, length(a)))], collapse = " "), which.max(J), max(J))) }
    cat(sprintf("Adjusted Rand index, all genes: %.3f\n", WGCNA::randIndex(table(l, o))))
  } else cat(sprintf("Genes without a field in the NB route: %d of %d\n", sum(is.na(T$nb_module)), nrow(T)))
}
log_msg("Done.")

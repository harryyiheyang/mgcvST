# Visium-B: do the modules of the standard route (R/sct_modules.R, genes of the NB route) stand?
#   covariates  modules rebuilt with the cell type ignored, removed from the residuals by regression (as in
#               sct_modules.R), inside the SCTransform model, and on the spots of one cell type alone
#   halves      counts thinned at random in two halves with separate SCTransforms: correlation of gene a in one half
#               with gene b in the other (counting noise is independent between the halves)
#   shuffled    residuals permuted over the spots of a cell type, gene by gene: the modules without any correlation
#   space       Moran's I of the mean residual of a module (6 nearest spots), its permutation p within cell types,
#               and the largest share of one spot in the sum of squares
#   NB route    discovered pairs among and between the genes of the modules
# Prints only. Usage: Rscript --vanilla R/sct_check.R <root>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE)
source(file.path(root, "R", "common.R")); rd_load()
N_FIT <- 2000L; MIN_CELLS <- 5L; SEED <- 20261225L; N_SHUFFLE <- 5L; N_PERM <- 999L; K <- 6L
options(width = 250)
x <- readRDS(file.path(root, "input", "visium_b_inputs.rds"))
C <- methods::as(methods::as(as.matrix(x$Y), "sparseMatrix"), "CsparseMatrix"); id <- as.character(x$feature_id)
sym <- stats::setNames(as.character(x$gene), id); D <- x$D; rm(x); ct <- droplevels(factor(D$cell_type)); n <- ncol(C)
dimnames(C) <- list(id, paste0("s", seq_len(n)))
B0 <- read.csv(file.path(root, "out", "visium_b_celltype_sct_same", "module-genes.csv"), stringsAsFactors = FALSE)
sets <- split(B0$feature_id, B0$module); sets <- sets[names(sets) != "0"]; names(sets) <- sprintf("S%02d", as.integer(names(sets)))
genes <- B0$feature_id; para <- spdeST:::.mgcvst_wgcna_parameters(NULL)

residuals_sct <- function(M, type = NULL, keep = genes) {   # spots x genes, clipped; `type` enters the model
  set.seed(SEED); a <- data.frame(log_umi = log10(Matrix::colSums(M)), row.names = colnames(M)); if (!is.null(type)) a$type <- type
  v <- suppressWarnings(sctransform::vst(M, cell_attr = a, latent_var = "log_umi", latent_var_nonreg = if (!is.null(type)) "type",
    n_genes = N_FIT, min_cells = MIN_CELLS, residual_type = "pearson", verbosity = 0))
  E <- t(v$y[intersect(keep, rownames(v$y)), , drop = FALSE]); b <- sqrt(ncol(M)); E[E > b] <- b; E[E < -b] <- -b; E
}
centre <- function(E, g) { g <- as.integer(droplevels(g)); E - (rowsum(E, g, reorder = TRUE) / tabulate(g))[g, , drop = FALSE] }
network <- function(R) {
  T <- WGCNA::TOMsimilarity(WGCNA::adjacency.fromSimilarity(R, type = para$networkType, power = para$power), TOMType = para$TOMType, verbose = 0)
  H <- fastcluster::hclust(stats::as.dist(1 - T), method = para$hclustMethod)
  l <- as.integer(dynamicTreeCut::cutreeDynamic(H, distM = 1 - T, minClusterSize = para$minClusterSize, deepSplit = para$deepSplit, verbose = 0))
  names(l) <- rownames(R); spdeST:::.mgcvst_wgcna_merge(R, l, para$mergeCutHeight)$labels
}
mid <- function(R, a, b = NULL) if (is.null(b)) { z <- R[a, a]; stats::median(z[upper.tri(z)]) } else stats::median(R[a, b])
report <- function(name, E) {
  E <- E[, apply(E, 2L, stats::var) > 0, drop = FALSE]; R <- stats::cor(E); l <- network(R)
  cat(sprintf("\n== %s: %d spots, %d genes, %d modules (sizes %s), %d grey\n", name, nrow(E), ncol(E), max(l), paste(tabulate(l), collapse = " "), sum(l == 0L)))
  for (s in names(sets)) { g <- intersect(sets[[s]], colnames(R)); a <- sort(table(l[g]), decreasing = TRUE); J <- vapply(seq_len(max(l)), function(m)
      length(intersect(g, names(l)[l == m])) / length(union(g, names(l)[l == m])), 0)
    cat(sprintf("%s %4d genes: median r %.3f, with S02 %.3f, with S03 %.3f | in modules %s | best Jaccard %s\n", s, length(g), mid(R, g),
      mid(R, g, setdiff(intersect(sets$S02, colnames(R)), g)), mid(R, g, setdiff(intersect(sets$S03, colnames(R)), g)),
      paste(sprintf("%s:%d", names(a), a)[seq_len(min(4L, length(a)))], collapse = " "), if (length(J)) sprintf("%d: %.2f", which.max(J), max(J)) else "none")) }
  invisible(l)
}
raw <- residuals_sct(C); E <- centre(raw, ct)
report("cell type ignored", raw)
report("cell type removed from the residuals", E)
report("cell type inside the SCTransform model", residuals_sct(C, ct))
for (k in levels(ct)[table(ct) >= 200L]) report(paste("spots of", k, "alone"), residuals_sct(C[, ct == k]))

set.seed(SEED); H1 <- C; H1@x <- as.numeric(stats::rbinom(length(C@x), as.integer(C@x), 0.5)); H2 <- Matrix::drop0(C - H1); H1 <- Matrix::drop0(H1)
h1 <- centre(residuals_sct(H1), ct); h2 <- centre(residuals_sct(H2), ct); g <- intersect(colnames(h1), colnames(h2)); X <- stats::cor(h1[, g], h2[, g])
cat(sprintf("\n== halves: %d genes; median of all pairs between the halves %.4f\n", length(g), stats::median(X[row(X) != col(X)])))
for (s in names(sets)) { a <- intersect(sets[[s]], g); z <- X[a, a]; z <- z[row(z) != col(z)]
  cat(sprintf("%s median r between the halves %.3f, positive pairs %.0f%%\n", s, stats::median(z), 100 * mean(z > 0))) }

cat("\n== shuffled within cell types: modules, their sizes, grey, largest median r of a module\n")
for (r in seq_len(N_SHUFFLE)) { P <- E; for (w in split(seq_len(n), ct)) for (j in seq_len(ncol(P))) P[w, j] <- E[w[sample.int(length(w))], j]
  R <- stats::cor(P); l <- network(R); cat(sprintf("%d: %d modules (%s), grey %d, %.4f\n", r, max(l), paste(tabulate(l), collapse = " "), sum(l == 0L),
    if (max(l)) max(vapply(seq_len(max(l)), function(m) mid(R, names(l)[l == m]), 0)) else NA)) }

xy <- as.matrix(D[, c("x", "y")]); d <- as.matrix(stats::dist(xy)); diag(d) <- Inf; nn <- t(apply(d, 1L, function(z) order(z)[seq_len(K)])); rm(d)
moran <- function(z) { z <- z - mean(z); sum(z * rowMeans(matrix(z[nn], n))) / sum(z^2) }
cat("\n== space: mean residual of the module\n"); W <- split(seq_len(n), ct)
for (s in names(sets)) { z <- rowMeans(scale(E[, sets[[s]]])); m <- moran(z)
  q <- replicate(N_PERM, { y <- z; for (w in W) y[w] <- z[w[sample.int(length(w))]]; moran(y) })
  top <- order(-z)[seq_len(round(n / 20))]
  cat(sprintf("%s Moran's I %.3f (shuffled at most %.3f, p %.3f), largest spot %.1f%% | highest 5%% of the spots: %s; I within: %s\n", s, m, max(q), (1 + sum(q >= m)) / (N_PERM + 1),
    100 * max((z - mean(z))^2) / sum((z - mean(z))^2), paste(names(table(ct[top])), table(ct[top]), collapse = " "),
    paste(vapply(names(W)[lengths(W) >= 200L], function(k) { y <- z; y[-W[[k]]] <- 0; sprintf("%s %.3f", k, moran(y)) }, ""), collapse = " "))) }

d <- as.data.frame(arrow::read_parquet(file.path(root, "out", "visium_b_celltype", "discoveries.parquet")))
feat <- read.csv(file.path(root, "out", "visium_b_celltype", "features.csv"), stringsAsFactors = FALSE)
of <- rep(names(sets), lengths(sets))[match(feat$feature_id, unlist(sets))]; a <- of[d$i]; b <- of[d$j]
cat("\n== NB route: discovered pairs (positive/negative) among and between the modules\n")
T <- expand.grid(a = names(sets), b = names(sets), stringsAsFactors = FALSE); T <- T[T$a <= T$b, ]
for (i in seq_len(nrow(T))) { k <- which((a == T$a[i] & b == T$b[i]) | (a == T$b[i] & b == T$a[i])); if (length(k))
  cat(sprintf("%s-%s %d/%d, median rho %.2f\n", T$a[i], T$b[i], sum(d$rho[k] > 0), sum(d$rho[k] < 0), stats::median(d$rho[k]))) }
for (s in intersect(c("S04", "S06"), names(sets))) { z <- B0[match(sets[[s]], B0$feature_id), ]; z <- z[order(-z$kWithin), ]
  cat("\n", s, " genes (NB module): ", paste(sprintf("%s(%d)", z$symbol, z$nb_module), collapse = " "), "\n", sep = "") }
log_msg("Done.")

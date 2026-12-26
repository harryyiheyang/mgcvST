# Visium-B, real data: the modules of both routes under the same questions. Prints only.
#   own scale   correlation of the SCTransform residuals (cell type removed) within each module of both routes, and
#               within and between the parts of the SCT module that the NB route separates
#   evidence    NB pair test of every pair within a module: estimate, share with p < 0.05, accepted by BY of the full
#               run; the same for random pairs of genes
#   spots       share of the variance of the module score carried by its top 20 and 50 spots, median correlation
#               without the top 50
# Usage: Rscript --vanilla R/module_check.R <root> <threads>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE); threads <- as.integer(args[2L])
source(file.path(root, "R", "common.R")); rd_load(); options(width = 220)
ours <- file.path(root, "out", "visium_b_celltype"); feat <- read.csv(file.path(ours, "features.csv"), stringsAsFactors = FALSE); id <- feat$feature_id
S <- read.csv(paste0(ours, "_sct_same/module-genes.csv"), stringsAsFactors = FALSE); g <- S$feature_id
x <- readRDS(file.path(root, "input", "visium_b_inputs.rds")); C <- methods::as(methods::as(as.matrix(x$Y), "sparseMatrix"), "CsparseMatrix")
n <- ncol(C); dimnames(C) <- list(as.character(x$feature_id), paste0("s", seq_len(n))); f <- as.integer(droplevels(factor(x$D$cell_type)))
set.seed(20261123L); v <- sctransform::vst(C, n_genes = 2000L, min_cells = 5L, residual_type = "pearson", verbosity = 0)
Z <- t(v$y[g, ]); b <- sqrt(n); Z[Z > b] <- b; Z[Z < -b] <- -b; Z <- scale(Z - (rowsum(Z, f, reorder = TRUE) / as.numeric(table(f)))[f, , drop = FALSE]); rm(v)
med <- function(a, b = a, k = seq_len(n)) { r <- stats::cor(Z[k, a, drop = FALSE], Z[k, b, drop = FALSE]); stats::median(if (identical(a, b)) r[upper.tri(r)] else r, na.rm = TRUE) }
sets <- c(lapply(split(g, S$nb_module), identity), lapply(split(g, S$module), identity)); names(sets) <- c(sprintf("NB%02d", sort(unique(S$nb_module))), sprintf("SCT%02d", sort(unique(S$module))))
sets <- sets[!names(sets) %in% c("NB00", "SCT00")]
sets$SCT02slow <- g[S$module == 2L & S$nb_module == 5L]; sets$SCT02oxphos <- g[S$module == 2L & S$nb_module == 2L]; sets$SCT01only <- g[S$module == 1L & S$nb_module == 0L]; sets$SCT01NB <- g[S$module == 1L & S$nb_module == 1L]
P <- do.call(rbind, lapply(names(sets), function(s) { i <- sort(match(sets[[s]], id)); data.frame(set = s, t(utils::combn(i, 2L))) })); names(P)[2:3] <- c("i", "j")
set.seed(1L); a <- matrix(sample(match(g, id), 60000L, TRUE), ncol = 2L); a <- a[a[, 1L] != a[, 2L], ]; P <- rbind(P, data.frame(set = "random", i = pmin(a[, 1L], a[, 2L]), j = pmax(a[, 1L], a[, 2L])))
cr <- expand.grid(match(sets$SCT02slow, id), match(sets$SCT02oxphos, id)); P <- rbind(P, data.frame(set = "slow-oxphos", i = pmin(cr[, 1L], cr[, 2L]), j = pmax(cr[, 1L], cr[, 2L])))
fit <- readRDS(file.path(ours, "stage2-fit.rds")); stopifnot(identical(fit$feature_id, id)); u <- unique(P[, c("i", "j")])
r <- spdeST.test(fit, pairs = as.matrix(u), q.value = RD_Q, adjust = "none", threads = threads, moments = "exact", keep = "all")$results
cut <- max(as.data.frame(arrow::read_parquet(file.path(ours, "discoveries.parquet"), col_select = "log10_p"))$log10_p) + 1e-9
k <- match(paste(P$i, P$j), paste(r$i, r$j)); if (anyNA(k)) stop("A pair is missing."); P$rho <- (r$score / r$t1)[k]; P$lp <- r$log_p_two_sided[k] / log(10)
cat(sprintf("%-12s %5s %9s %7s %7s %7s %7s %8s %7s %7s %8s\n", "set", "genes", "pairs", "SCT r", "rho", "rho>0", "p<0.05", "BY", "top20", "top50", "r w/o 50"))
for (s in unique(P$set)) { z <- P[P$set == s, ]; q <- sets[[s]]; w <- c(NA, NA, NA); r0 <- NA_real_
  if (!is.null(q)) { r0 <- med(q); sv <- svd(Z[, q], nu = 1L, nv = 0L)$u[, 1L]; o <- order(-sv^2); w <- c(sum(sv[o[1:20]]^2), sum(sv[o[1:50]]^2), med(q, k = o[-(1:50)])) } else if (s == "slow-oxphos") r0 <- med(sets$SCT02slow, sets$SCT02oxphos)
  cat(sprintf("%-12s %5d %9d %7.3f %7.2f %7.2f %7.2f %8.4f %7.2f %7.2f %8.3f\n", s, length(q), nrow(z), r0, stats::median(z$rho), mean(z$rho > 0), mean(z$lp < log10(0.05)), mean(z$lp <= cut), w[1L], w[2L], w[3L])) }
cat("\nThe largest genes by connectivity of the SCT modules 7 and 8, with NB module, mean count and share of spots with a count\n")
for (m in 7:8) { q <- S[S$module == m, ]; q <- utils::head(q[order(-q$kWithin), ], 12L); i <- match(q$feature_id, id); print(data.frame(module = m, symbol = q$symbol, nb = q$nb_module, mean = round(feat$mean_count[i], 3), nonzero = round(feat$nonzero[i], 3)), row.names = FALSE) }
log_msg("Done.")

# Visium-B: does each route find modules that exist, and only those? Counts are simulated on the real spots from the
# negative-binomial fit of the real genes (mean count, cell type effects, size, field variance), so every gene keeps a
# spatial pattern of its own; the fields are drawn new, with a known correlation between genes.
#   null      the fields of all genes are independent: no module exists
#   modules   SIZES genes in 8 modules (correlation W of the fields within a module; RHO between modules 1-2 and 3-4,
#             0 between the others) on genes drawn at random, all other genes independent
#   expressed the same modules on genes with a mean count of at least EXPRESSED, as the ribosomal, mitochondrial and
#             muscle genes of the real data; the other genes at random
# FIELD (environment, default 1) multiplies the SD of every field. At 1 the correlations of the SCT residuals spread
# wider than in the real data (1% and 99% quantiles printed; real -0.086 and 0.099); a smaller value is a milder case.
# Both routes use the same genes (stage 1, BH) and the steps and defaults of spdeST.wgcna().
#   NB    spdeST.scan, estimate, test over all pairs (BY), similarity U / t1 of a discovered pair
#   SCT   sctransform::vst with the depth of the real spots, Pearson residuals, cell type means removed, correlation
# Writes one line per route to <root>/sim/modules_<scenario>_<rep>_<genes>_<FIELD>.csv.
# Usage: Rscript --vanilla R/sim_modules.R <root> <null|modules|expressed> <rep> <genes> <threads>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE); scenario <- match.arg(args[2L], c("null", "modules", "expressed"))
rep <- as.integer(args[3L]); p <- as.integer(args[4L]); threads <- as.integer(args[5L])
source(file.path(root, "R", "common.R")); source(file.path(root, "R", "data.R")); rd_load(); options(width = 220)
SIZES <- c(100L, 80L, 60L, 60L, 40L, 40L, 30L, 30L); W <- 0.85; RHO <- 0.5; MAX_COEF <- 5; SEED <- 20261226L; EXPRESSED <- 1
FIELD <- as.numeric(Sys.getenv("FIELD", "1")); stopifnot(is.finite(FIELD), FIELD > 0)

# ---- real genes and geometry -----------------------------------------------------------------------------------
I <- load_visium_b(root, "celltype", 0L); model <- I$model; depth <- log10(colSums(I$Y))
celltype <- droplevels(factor(readRDS(file.path(root, "input", "visium_b_inputs.rds"))$D$cell_type))
fit <- readRDS(file.path(root, "out", "visium_b_celltype", "stage2-fit.rds"))
feat <- read.csv(file.path(root, "out", "visium_b_celltype", "features.csv"), stringsAsFactors = FALSE)
s <- model$spde_spec; X <- s$fixed$X; A <- s$random[[1L]]$A; Q <- s$random[[1L]]$Q; g <- s$random[[1L]]$constraint
n <- nrow(X); m <- ncol(A); V <- as.matrix(solve(Q)); h <- V %*% g; V <- V - tcrossprod(h) / sum(g * h)
e <- eigen((V + t(V)) / 2, symmetric = TRUE)
AH <- as.matrix(A %*% (e$vectors[, seq_len(m - 1L)] %*% diag(sqrt(pmax(e$values[seq_len(m - 1L)], 0)))))
v0 <- mean(rowSums(AH^2)); AH <- AH / sqrt(v0)
C <- fit$nuisance_coefficients; size <- fit$diagnostics$spatial_size; sdv <- FIELD * sqrt(feat$variance * v0); rm(fit)
if (nrow(C) != ncol(X) || nrow(feat) != ncol(C)) stop("The fit does not match the model.")
use <- which(feat$spatial_available & is.finite(sdv) & colSums(!is.finite(C)) == 0L & !is.na(size))
set.seed(SEED + 1000L * rep + match(scenario, c("null", "modules", "expressed")) - 1L); real <- sample(use, p)
sizes <- if (p >= 2000L) SIZES else pmax(3L, SIZES * p %/% 2000L)
if (scenario == "expressed") { top <- sample(use[feat$mean_count[use] >= EXPRESSED], sum(sizes)); real <- c(top, sample(setdiff(use, top), p - length(top))) }
 id <- sprintf("g%05d", seq_len(p))
cat(sprintf("%s, field x %g, replicate %d: %d of %d usable genes; SD of the fields 5/50/95%%: %s\n", scenario, FIELD, rep, p, length(use), paste(round(stats::quantile(sdv[real], c(.05, .5, .95)), 2), collapse = " ")))

# ---- fields and counts -------------------------------------------------------------------------------------------
truth <- integer(p); E <- matrix(stats::rnorm((m - 1L) * p), m - 1L, p)
if (scenario != "null") {
  truth[seq_len(sum(sizes))] <- base::rep(seq_along(sizes), sizes)
  M <- matrix(stats::rnorm((m - 1L) * length(sizes)), m - 1L); for (k in c(2L, 4L)) M[, k] <- RHO * M[, k - 1L] + sqrt(1 - RHO^2) * M[, k]
  k <- which(truth > 0L); E[, k] <- sqrt(W) * M[, truth[k]] + sqrt(1 - W) * E[, k]
}
B <- pmin(pmax(as.matrix(C[-1L, real, drop = FALSE]), -MAX_COEF), MAX_COEF)
eta <- model$offset + as.matrix(X[, -1L, drop = FALSE] %*% B) + sweep(AH %*% E, 2L, sdv[real], "*")
eta <- sweep(eta, 2L, log(feat$mean_count[real]) - log(colMeans(exp(eta))), "+")
Y <- t(matrix(stats::rnbinom(n * p, mu = exp(eta), size = base::rep(size[real], each = n)), n, p)); storage.mode(Y) <- "double"
if (anyNA(Y)) stop("A count is missing."); rownames(Y) <- id; colnames(Y) <- paste0("s", seq_len(n)); rm(eta, E)

# ---- NB route ------------------------------------------------------------------------------------------------------
bp <- rd_bpparam(threads)
scan <- spdeST.scan(Y, model, feature_id = id, adjust = "BH", q.value = RD_Q, BPPARAM = bp, chunk_size = RD_CHUNK_SIZE)
q <- scan$diagnostics$marginal_q_value; gene <- id[!is.na(q) & q <= RD_Q & rowSums(Y > 0) >= 5]
fit <- spdeST.estimate(scan, Y, features = gene, BPPARAM = bp, chunk_size = RD_CHUNK_SIZE)
gene <- id[spdeST:::.mgcvst_feature_available(fit) & id %in% gene]
test <- spdeST.test(fit, q.value = RD_Q, adjust = "BY", threads = threads, moments = "exact", keep = "discoveries")
nb <- unname(spdeST.wgcna(test, indices = gene)$networks$selected$labels); tr <- truth[match(gene, id)]; d <- test$results
# the rule of spdeST 0.0.1.9087: a gene without a discovered pair, or a module below the minimum size without them, is grey
nb[!gene %in% id[c(d$i, d$j)]] <- 0L; k <- table(nb[nb > 0L]); nb[nb %in% as.integer(names(k)[k < 20L])] <- 0L; nb <- match(nb, sort(unique(nb[nb > 0L])), nomatch = 0L)
false <- { a <- truth[d$i]; b <- truth[d$j]; near <- (pmin(a, b) == 1L & pmax(a, b) == 2L) | (pmin(a, b) == 3L & pmax(a, b) == 4L); !((a == b & a > 0L) | near) }

# ---- SCT route ------------------------------------------------------------------------------------------------------
attr <- data.frame(umi = 10^depth, log_umi = depth, row.names = colnames(Y)); set.seed(20261123L)
v <- sctransform::vst(methods::as(Y, "CsparseMatrix"), cell_attr = attr, n_genes = 2000L, min_cells = 5L, residual_type = "pearson", verbosity = 0)
Z <- t(v$y[gene, , drop = FALSE]); b <- sqrt(n); Z[Z > b] <- b; Z[Z < -b] <- -b; f <- as.integer(celltype)
Z <- Z - (rowsum(Z, f, reorder = TRUE) / as.numeric(table(celltype)))[f, , drop = FALSE]; R <- stats::cor(Z); dimnames(R) <- list(gene, gene)
para <- spdeST:::.mgcvst_wgcna_parameters(NULL)
D <- 1 - WGCNA::TOMsimilarity(WGCNA::adjacency.fromSimilarity(R, type = para$networkType, power = para$power), TOMType = para$TOMType, verbose = 0)
l <- as.integer(dynamicTreeCut::cutreeDynamic(fastcluster::hclust(stats::as.dist(D), method = para$hclustMethod), distM = D,
  minClusterSize = para$minClusterSize, deepSplit = para$deepSplit, verbose = 0)); names(l) <- gene
sct <- unname(spdeST:::.mgcvst_wgcna_merge(R, l, para$mergeCutHeight)$labels)

# ---- result -----------------------------------------------------------------------------------------------------------
two <- function(k) k * (k - 1) / 2
line <- function(route, l) { t <- table(factor(tr, 0:8), l); on <- t[, colnames(t) != "0", drop = FALSE]; pairs <- sum(two(colSums(on))); right <- sum(two(on[-1L, , drop = FALSE]))
  data.frame(scenario, field = FIELD, rep, route, genes = length(l), modules = max(l), in_modules = sum(l > 0L), lone_genes = sum(tr == 0L), lone_in_modules = sum(l > 0L & tr == 0L),
    module_genes = sum(tr > 0L), module_genes_found = sum(l > 0L & tr > 0L), pairs_right = right / pairs, pairs_found = right / sum(two(table(tr[tr > 0L]))), ari = WGCNA::randIndex(table(tr, l))) }
O <- rbind(line("NB", nb), line("SCT", sct)); print(O, row.names = FALSE)
cat(sprintf("NB pairs discovered by BY: %d, between genes without a correlation: %d\n", nrow(d), sum(false)))
r <- R[upper.tri(R)]; cat(sprintf("SCT correlation of all pairs 1/50/99%%: %s; largest %.2f\n", paste(round(stats::quantile(r, c(.01, .5, .99)), 3), collapse = " "), max(r)))
cat("Modules found (columns) against the true modules (rows, 0 = no module)\nNB\n"); print(table(tr, nb)); cat("SCT\n"); print(table(tr, sct))
dir.create(file.path(root, "sim"), showWarnings = FALSE); write.csv(O, file.path(root, "sim", sprintf("modules_%s_%d_%d_%g.csv", scenario, rep, p, FIELD)), row.names = FALSE)
log_msg("Done.")

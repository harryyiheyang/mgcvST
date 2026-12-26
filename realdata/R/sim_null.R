# Visium-B: how many modules does each route report when there is none? Counts are simulated on the real spots from the
# negative-binomial fit of the real genes (mean count, cell type effects, size, field variance), so every gene keeps a
# spatial pattern of its own; the fields are drawn new and independent between genes.
# FIELD (environment, default 1) multiplies the SD of every field. At 1 the correlations of the SCT residuals spread
# wider than in the real data (1% and 99% quantiles printed; real -0.086 and 0.099); a smaller value is a milder case.
# Both routes use the same genes (stage 1, BH) and the steps and defaults of spdeST.wgcna().
#   NB    spdeST.scan, estimate, test over all pairs (BY), similarity U / t1 of a discovered pair
#   SCT   sctransform::vst with the depth of the real spots, Pearson residuals, cell type means removed, correlation
#   SCT_XY        the same, with the coordinates x and y (linear) removed together with the cell type
#   SCT_shuffled  the residuals of SCT with the spots of every gene permuted within the cell type: the same values without
#                 the spatial pattern, so what is left of the spread of the correlations does not come from space
# Writes one line per route to <root>/sim/null_<rep>_<genes>_<FIELD>.csv.
# Usage: Rscript --vanilla R/sim_null.R <root> <rep> <genes> <threads>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE)
rep <- as.integer(args[2L]); p <- as.integer(args[3L]); threads <- as.integer(args[4L])
source(file.path(root, "R", "common.R")); source(file.path(root, "R", "data.R")); rd_load(); options(width = 220)
MAX_COEF <- 5; SEED <- 20261226L
FIELD <- as.numeric(Sys.getenv("FIELD", "1")); stopifnot(is.finite(FIELD), FIELD > 0)

# ---- real genes and geometry -----------------------------------------------------------------------------------
I <- load_visium_b(root, "celltype", 0L); model <- I$model; depth <- log10(colSums(I$Y))
D0 <- readRDS(file.path(root, "input", "visium_b_inputs.rds"))$D; celltype <- droplevels(factor(D0$cell_type)); P <- as.matrix(D0[, c("x", "y")]); rm(D0)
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
set.seed(SEED + 1000L * rep); real <- sample(use, p)
id <- sprintf("g%05d", seq_len(p))
cat(sprintf("field x %g, replicate %d: %d of %d usable genes; SD of the fields 5/50/95%%: %s\n", FIELD, rep, p, length(use), paste(round(stats::quantile(sdv[real], c(.05, .5, .95)), 2), collapse = " ")))

# ---- fields and counts -------------------------------------------------------------------------------------------
E <- matrix(stats::rnorm((m - 1L) * p), m - 1L, p)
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
nb <- unname(spdeST.wgcna(test, indices = gene)$networks$selected$labels); d <- test$results
# the rule of spdeST 0.0.1.9087: a gene without a discovered pair, or a module below the minimum size without them, is grey
nb[!gene %in% id[c(d$i, d$j)]] <- 0L; k <- table(nb[nb > 0L]); nb[nb %in% as.integer(names(k)[k < 20L])] <- 0L; nb <- match(nb, sort(unique(nb[nb > 0L])), nomatch = 0L)

# ---- SCT route ------------------------------------------------------------------------------------------------------
attr <- data.frame(umi = 10^depth, log_umi = depth, row.names = colnames(Y)); set.seed(20261123L)
v <- sctransform::vst(methods::as(Y, "CsparseMatrix"), cell_attr = attr, n_genes = 2000L, min_cells = 5L, residual_type = "pearson", verbosity = 0)
Z <- t(v$y[gene, , drop = FALSE]); b <- sqrt(n); Z[Z > b] <- b; Z[Z < -b] <- -b; f <- as.integer(celltype)
centre <- function(E) E - (rowsum(E, f, reorder = TRUE) / as.numeric(table(celltype)))[f, , drop = FALSE]
Z <- centre(Z); W <- qr.Q(qr(scale(centre(unname(P))))); para <- spdeST:::.mgcvst_wgcna_parameters(NULL)
modules <- function(Z) {
  R <- stats::cor(Z); dimnames(R) <- list(gene, gene)
  D <- 1 - WGCNA::TOMsimilarity(WGCNA::adjacency.fromSimilarity(R, type = para$networkType, power = para$power), TOMType = para$TOMType, verbose = 0)
  l <- as.integer(dynamicTreeCut::cutreeDynamic(fastcluster::hclust(stats::as.dist(D), method = para$hclustMethod), distM = D,
    minClusterSize = para$minClusterSize, deepSplit = para$deepSplit, verbose = 0)); names(l) <- gene
  r <- R[upper.tri(R)]
  list(labels = unname(spdeST:::.mgcvst_wgcna_merge(R, l, para$mergeCutHeight)$labels), r = c(stats::quantile(r, c(.01, .5, .99)), max(r)))
}
shuffle <- function(Z) { for (k in split(seq_len(n), f)) Z[k, ] <- apply(Z[k, , drop = FALSE], 2L, function(z) z[sample.int(length(z))]); Z }
sct <- list(SCT = modules(Z), SCT_XY = modules(Z - W %*% crossprod(W, Z)), SCT_shuffled = modules(shuffle(Z)))

# ---- result -----------------------------------------------------------------------------------------------------------
line <- function(route, l, r = base::rep(NA_real_, 4L)) data.frame(field = FIELD, rep, route, genes = length(l), modules = max(l), in_modules = sum(l > 0L), largest = max(0L, tabulate(l)),
  r01 = r[1L], r50 = r[2L], r99 = r[3L], r_max = r[4L], row.names = NULL)
O <- rbind(line("NB", nb), do.call(rbind, lapply(names(sct), function(k) line(k, sct[[k]]$labels, sct[[k]]$r))))
print(O, row.names = FALSE, digits = 3)
cat(sprintf("NB pairs discovered by BY: %d\n", nrow(d)))
dir.create(file.path(root, "sim"), showWarnings = FALSE); write.csv(O, file.path(root, "sim", sprintf("null_%d_%d_%g.csv", rep, p, FIELD)), row.names = FALSE)
log_msg("Done.")

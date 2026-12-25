# Visium-B: the modules of the NB route with the pairs discovered by BH instead of BY (both at RD_Q, over every pair
# of the fitted genes), next to the modules of the standard route (R/sct_modules.R, genes of the NB route).
# The same pair table adjusted by BY must give the stored discoveries and modules; the run stops otherwise.
# Writes <root>/out/visium_b_celltype_bh/ (overwriting): discoveries.parquet, module-genes.csv.
# Usage: Rscript --vanilla R/nb_bh.R <root> <threads>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE); threads <- as.integer(args[2L])
source(file.path(root, "R", "common.R")); rd_load(); options(width = 250); CORE <- 0.6
ours <- file.path(root, "out", "visium_b_celltype"); out <- paste0(ours, "_bh")
feat <- read.csv(file.path(ours, "features.csv"), stringsAsFactors = FALSE); id <- feat$feature_id; ids <- id[feat$spatial_available]
G <- read.csv(file.path(ours, "module-genes.csv"), stringsAsFactors = FALSE); G <- G[match(ids, G$feature_id), ]
S <- read.csv(paste0(ours, "_sct_same/module-genes.csv"), stringsAsFactors = FALSE); S <- S[match(ids, S$feature_id), ]
if (anyNA(G$module) || anyNA(S$module)) stop("The module tables do not hold the fitted genes.")
old <- as.data.frame(arrow::read_parquet(file.path(ours, "discoveries.parquet")))
fit <- readRDS(file.path(ours, "stage2-fit.rds")); stopifnot(identical(fit$feature_id, id))
test <- spdeST.test(fit, q.value = RD_Q, adjust = "BH", threads = threads, moments = "exact", keep = "all", verbose = TRUE)
rm(fit); if (is.null(test$results)) stop("The pair table was not kept in memory.")

# ---- the same table with BY: the stored run --------------------------------------------------------------------
by <- test; by$results$log_q <- spdeST:::.mgcvst_log_adjust(test$results$log_p_two_sided, "BY")$log_q
k <- which(by$results$log_q <= log(RD_Q)); key <- function(d) paste(d$i, d$j)
W <- spdeST.wgcna(by, indices = ids)$networks$selected
if (!setequal(key(by$results[k, ]), key(old)) || !identical(as.integer(W$labels), as.integer(G$module)))
  stop("BY does not give the stored discoveries and modules: ", length(k), " pairs against ", nrow(old), ".")
log_msg("BY reproduces the stored run: ", length(k), " pairs, ", max(W$labels), " modules."); rm(by, W)

# ---- BH --------------------------------------------------------------------------------------------------------
d <- test$results[which(test$results$log_q <= log(RD_Q)), ]
N <- spdeST.wgcna(test, indices = ids)$networks$selected; l <- unname(N$labels); stopifnot(identical(N$feature_id, ids))
unlink(out, recursive = TRUE); dir.create(out); arrow::write_parquet(d, file.path(out, "discoveries.parquet"))
G$by <- G$module; G$module <- l; G$module_unmerged <- unname(N$unmerged); G$kME <- unname(N$kME); G$sct_module <- S$module
G$kWithin <- WGCNA::intramodularConnectivity(N$adjacency, colors = l)$kWithin; at <- match(ids, id)
G$degree <- tabulate(c(d$i, d$j), length(id))[at]; u <- d$score > 0; G$degree_pos <- tabulate(c(d$i[u], d$j[u]), length(id))[at]; G$degree_neg <- G$degree - G$degree_pos
keep <- c("feature_id", "ensembl", "symbol", "module", "kWithin", "kME", "degree", "degree_pos", "degree_neg", "module_unmerged", "by", "sct_module")
write.csv(G[order(G$module, -G$kWithin), keep], file.path(out, "module-genes.csv"), row.names = FALSE)
cat(sprintf("\nBH: %d of %d pairs (%.0f%% positive), largest p accepted %.2e; BY: %d pairs\n%d modules (%d before merging), %d grey (%d without a discovered pair); %d pairs limited to [-1, 1]\n",
  nrow(d), nrow(test$results), 100 * mean(u), exp(max(d$log_p_two_sided)), nrow(old), max(l), max(N$unmerged), sum(l == 0L), sum(l == 0L & G$degree == 0L), N$limited))

# ---- overlap ---------------------------------------------------------------------------------------------------
shares <- function(x, tag) { a <- sort(table(x), decreasing = TRUE); paste(sprintf("%s%02d:%d", tag, as.integer(names(a)), a), collapse = " ") }
cat(sprintf("Adjusted Rand index: BH with SCT %.3f, BY with SCT %.3f, BH with BY %.3f; grey in both BH and SCT %d, only BH %d, only SCT %d\n",
  WGCNA::randIndex(table(l, G$sct_module)), WGCNA::randIndex(table(G$by, G$sct_module)), WGCNA::randIndex(table(l, G$by)),
  sum(l == 0L & G$sct_module == 0L), sum(l == 0L & G$sct_module > 0L), sum(l > 0L & G$sct_module == 0L)))
z <- l > 0L & G$sct_module > 0L; cat(sprintf("Genes in a module of both: %d, adjusted Rand index %.3f\n\n", sum(z), WGCNA::randIndex(table(l[z], G$sct_module[z]))))
for (m in seq_len(max(l))) { z <- G[l == m, ]; z <- z[order(-z$kWithin), ]
  cat(sprintf("B%02d %4d genes, median kME %.2f | %s | BY %s | SCT %s\n", m, nrow(z), stats::median(z$kME), paste(utils::head(z$symbol, 12L), collapse = " "), shares(z$by, "M"), shares(z$sct_module, "S"))) }
cat("\n"); for (m in seq_len(max(G$sct_module))) { z <- G$sct_module == m; cat(sprintf("S%02d %4d genes | BH %s\n", m, sum(z), shares(l[z], "B"))) }

# ---- the slow-muscle genes ---------------------------------------------------------------------------------------
cat("\nSlow-muscle genes: BH modules; pairs within the set, discovered by BH\n"); kme <- S$kME
sets <- list(S04core = S$module == 4L & kme > CORE, S04 = S$module == 4L, S06core = S$module == 6L & kme > CORE, S06 = S$module == 6L)
for (s in names(sets)) { p <- match(ids[sets[[s]]], id); w <- d$i %in% p & d$j %in% p
  cat(sprintf("%-8s %3d genes | %s | %d of %d pairs\n", s, length(p), shares(l[sets[[s]]], "B"), sum(w), choose(length(p), 2))) }
print(G[sets$S04core | sets$S06core, c("symbol", "sct_module", "by", "module", "kME", "degree")], row.names = FALSE)
log_msg("Done.")

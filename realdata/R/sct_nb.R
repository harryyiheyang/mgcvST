# Visium-B: the slow-muscle modules of the standard route (S04, S06 of R/sct_modules.R, genes of the NB route) inside
# the stored NB fit. For the genes of largest kME of each module and for the NB modules M01 and M03: expression,
# field variance and information; every pair within and between the sets (estimate, standard error, p against the
# largest p that the BY adjustment of the full run accepted); and every slow gene against its set and against the
# others tested as a cluster, the gene itself left out (spdeST.clustertest).
# Prints only. Usage: Rscript --vanilla R/sct_nb.R <root> <threads>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE); threads <- as.integer(args[2L])
source(file.path(root, "R", "common.R")); rd_load(); options(width = 250); CORE <- 0.6
out <- file.path(root, "out", "visium_b_celltype")
feat <- read.csv(file.path(out, "features.csv"), stringsAsFactors = FALSE); id <- feat$feature_id
S <- read.csv(file.path(root, "out", "visium_b_celltype_sct_same", "module-genes.csv"), stringsAsFactors = FALSE)
s4 <- S[S$module == 4L, ]; s6 <- S[S$module == 6L, ]
sets <- list(S04core = s4$feature_id[s4$kME > CORE], S04rest = s4$feature_id[s4$kME <= CORE],
             S06core = s6$feature_id[s6$kME > CORE], S06rest = s6$feature_id[s6$kME <= CORE])
slow <- unlist(sets); sets$M01other <- setdiff(S$feature_id[S$nb_module == 1L], slow); sets$M03 <- setdiff(S$feature_id[S$nb_module == 3L], slow)
of <- stats::setNames(rep(names(sets), lengths(sets)), unlist(sets)); d <- as.data.frame(arrow::read_parquet(file.path(out, "discoveries.parquet")))
cut <- max(d$log10_p); cat(sprintf("Largest p accepted by BY over all pairs: %.2e\n", 10^cut))
fit <- readRDS(file.path(out, "stage2-fit.rds")); stopifnot(identical(fit$feature_id, id))
use <- match(unlist(sets), id); P <- t(utils::combn(sort(use), 2L))
r <- spdeST.test(fit, pairs = P, q.value = RD_Q, adjust = "BY", threads = threads, moments = "exact", keep = "all")$results
r$rho <- r$score / r$t1; r$p <- r$log_p_two_sided / log(10); r$a <- of[id[r$i]]; r$b <- of[id[r$j]]
k <- match(paste(r$i, r$j), paste(d$i, d$j)); cat(sprintf("Pairs also in the stored discoveries: %d; largest difference of rho %.1e, of log10 p %.1e\n",
  sum(!is.na(k)), max(abs(r$rho - d$rho[k]), na.rm = TRUE), max(abs(r$p - d$log10_p[k]), na.rm = TRUE)))
cat("\nSets: genes, medians of the mean count, share of spots with a count, field variance, reliability; NB modules\n")
for (s in names(sets)) { i <- match(sets[[s]], id); m <- table(S$nb_module[match(sets[[s]], S$feature_id)])
  cat(sprintf("%-9s %3d  %.2f  %.2f  %.3f  %.2f  %s\n", s, length(i), stats::median(feat$mean_count[i]), stats::median(feat$nonzero[i]), stats::median(feat$variance[i]),
              stats::median(feat$reliability[i]), paste(sprintf("M%02d:%d", as.integer(names(m)), m), collapse = " "))) }
cat("\nPairs: number, rho 25/50/75%, median standard error, log10 p 25/50/75%, share p < 0.05, accepted by BY\n")
for (i in seq_along(sets)) for (j in i:length(sets)) { x <- names(sets)[i]; y <- names(sets)[j]; z <- r[(r$a == x & r$b == y) | (r$a == y & r$b == x), ]; if (!nrow(z)) next
  cat(sprintf("%-9s %-9s %5d  %s  %.2f  %s  %.2f  %d\n", x, y, nrow(z), paste(sprintf("%.2f", stats::quantile(z$rho, c(.25, .5, .75), na.rm = TRUE)), collapse = " "),
    stats::median(1 / sqrt(z$t1)), paste(sprintf("%.1f", stats::quantile(z$p, c(.25, .5, .75), na.rm = TRUE)), collapse = " "), mean(z$p < log10(0.05), na.rm = TRUE), sum(z$p <= cut, na.rm = TRUE))) }
ct <- spdeST.clustertest(fit, clusters = sets[lengths(sets) >= 2L], features = slow, threads = threads)
print(ct$clusters, row.names = FALSE); q <- ct$results; q$set <- of[as.character(q$feature)]
if (anyNA(q$set)) q$set <- of[id[as.integer(q$feature)]]
cat("\nSlow genes against a cluster (the gene left out): genes, median k, median log10 p, BY 0.05\n")
for (x in unique(q$set)) for (y in unique(q$cluster)) { z <- q[q$set == x & q$cluster == y, ]
  cat(sprintf("%-9s against %-9s %3d  k %.2f  log10 p %.1f  BY %d\n", x, y, nrow(z), stats::median(z$k, na.rm = TRUE), stats::median(z$log_p_two_sided, na.rm = TRUE) / log(10), sum(z$log_q <= log(RD_Q), na.rm = TRUE))) }
g <- c(sets$S04core, sets$S06core); print(cbind(set = of[g], symbol = S$symbol[match(g, S$feature_id)], nb = S$nb_module[match(g, S$feature_id)],
  round(feat[match(g, id), c("mean_count", "nonzero", "variance", "reliability")], 3)), row.names = FALSE)
log_msg("Done.")

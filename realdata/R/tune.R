# One data set: the soft-thresholding power by the scale-free topology criterion of the WGCNA guidance, and how the
# modules change with each setting, from the stored discoveries (similarity U / t1 of a discovered pair, 0 otherwise).
#   power      WGCNA::pickSoftThreshold.fromSimilarity(), signed network, over the genes with a discovered pair: the
#              smallest power with a fit R^2 of at least FIT and a negative slope. No such power: the 12 of the guidance.
#   settings   from the chosen power and the defaults, one setting at a time; every power of GRID$power as well
# Writes <root>/tune/<data>_<branch>/ (overwriting): module-genes.csv (the modules at the chosen power), power.csv,
# settings.csv. A power given as the third argument is used in place of the criterion; the folder is then <data>_<branch>_power<power>.
# Usage: Rscript --vanilla R/tune.R <root> <magic3d|visium_b> [power]
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE); data <- match.arg(args[2L], c("magic3d", "visium_b"))
source(file.path(root, "R", "common.R")); rd_load(); options(width = 250)
FIT <- 0.8; POWERS <- c(1:10, seq(12L, 30L, 2L))
GRID <- list(power = c(6, 8, 10, 12, 14, 16, 18, 20, 24, 30), deepSplit = 0:4, minClusterSize = c(10L, 15L, 20L, 30L, 50L), mergeCutHeight = c(0, 0.1, 0.15, 0.2, 0.25))
name <- paste0(data, "_", c(magic3d = "with_celltype", visium_b = "celltype")[[data]])
ours <- file.path(root, "out", name); out <- file.path(root, "tune", paste0(name, if (length(args) > 2L) paste0("_power", args[3L])))
feat <- read.csv(file.path(ours, "features.csv"), stringsAsFactors = FALSE)
disc <- as.data.frame(arrow::read_parquet(file.path(ours, "discoveries.parquet"), col_select = c("i", "j", "score", "t1")))
G <- read.csv(file.path(ours, "module-genes.csv"), stringsAsFactors = FALSE)
block <- which(feat$spatial_available); ids <- feat$feature_id[block]; n <- length(ids)
G <- G[match(ids, G[[if ("feature_id" %in% names(G)) "feature_id" else "ensembl"]]), ]; old <- as.integer(G$module)
if (anyNA(old)) stop("module-genes.csv does not hold the fitted genes.")
S <- diag(n); a <- match(disc$i, block); b <- match(disc$j, block); r <- pmax(-1, pmin(1, disc$score / disc$t1))
S[cbind(a, b)] <- r; S[cbind(b, a)] <- r; dimnames(S) <- list(ids, ids); linked <- tabulate(c(a, b), n) > 0L
log_msg(data, ": ", n, " genes, ", nrow(disc), " discovered pairs, ", sum(linked), " genes with one."); rm(disc, a, b, r); invisible(gc())

# ---- power -----------------------------------------------------------------------------------------------------
fit <- function(k) { sink(nullfile()); on.exit(sink())
  z <- WGCNA::pickSoftThreshold.fromSimilarity((1 + S[k, k]) / 2, RsquaredCut = FIT, powerVector = POWERS)$fitIndices
  data.frame(power = z$Power, fit = z$SFT.R.sq, slope = z$slope, truncated = z$truncated.R.sq, k_mean = z$mean.k., k_median = z$median.k., k_max = z$max.k.) }
P <- fit(linked); ok <- which(P$fit >= FIT & P$slope < 0)
chosen <- if (length(ok)) P$power[ok[1L]] else 12; given <- length(args) > 2L; if (given) chosen <- as.numeric(args[3L])
cat("\nScale-free fit, genes with a discovered pair\n"); print(round(P, 3), row.names = FALSE)
if (!all(linked)) { A <- fit(rep(TRUE, n)); cat("\nScale-free fit, all genes\n"); print(round(A, 3), row.names = FALSE) }
cat(sprintf("\nChosen power: %g (%s)\n", chosen, if (given) "given" else if (length(ok)) sprintf("the smallest with R^2 >= %.1f and a negative slope", FIT) else "no power reaches the criterion"))

# ---- modules ---------------------------------------------------------------------------------------------------
para <- spdeST:::.mgcvst_wgcna_parameters(NULL)
tree <- function(power) { adj <- WGCNA::adjacency.fromSimilarity(S, type = para$networkType, power = power)
  D <- 1 - WGCNA::TOMsimilarity(adj, TOMType = para$TOMType, verbose = 0)
  list(D = D, H = fastcluster::hclust(stats::as.dist(D), method = para$hclustMethod), power = power) }
cut <- function(T, p) { l <- as.integer(dynamicTreeCut::cutreeDynamic(T$H, distM = T$D, minClusterSize = p$minClusterSize, deepSplit = p$deepSplit, verbose = 0))
  names(l) <- ids; m <- spdeST:::.mgcvst_wgcna_merge(S, l, p$mergeCutHeight); list(labels = as.integer(m$labels), kME = unname(m$kME)) }
ari <- function(x, y) WGCNA::randIndex(table(x, y))
row <- function(setting, value, l, ref) { s <- sort(table(l[l > 0L]), decreasing = TRUE); both <- l > 0L & ref > 0L
  data.frame(setting = setting, value = value, modules = length(s), grey = sum(l == 0L), largest = if (length(s)) s[[1L]] else 0L, median_size = if (length(s)) stats::median(s) else 0,
    ari = ari(l, ref), ari_linked = ari(l[linked], ref[linked]), ari_in_both = if (any(both)) ari(l[both], ref[both]) else NA_real_) }
T <- tree(12); l <- cut(T, para)$labels
if (!identical(l, old)) stop("The default settings do not give the stored modules.")
log_msg("The default settings reproduce the stored modules: ", max(old), ".")
if (chosen != 12) T <- tree(chosen)
best <- cut(T, para); new <- best$labels; Q <- list(row("chosen against stored", chosen, new, old))
for (s in c("deepSplit", "minClusterSize", "mergeCutHeight")) for (v in GRID[[s]]) { p <- para; p[[s]] <- v; Q[[length(Q) + 1L]] <- row(s, v, cut(T, p)$labels, new) }
rm(T); invisible(gc())
for (v in GRID$power) { T <- tree(v); Q[[length(Q) + 1L]] <- row("power", v, cut(T, para)$labels, new); rm(T); invisible(gc()); log_msg("power ", v) }
Q <- do.call(rbind, Q); cat("\nSettings, one at a time; agreement with the modules at the chosen power and the defaults\n"); Z <- Q; Z[7:9] <- round(Z[7:9], 3); print(Z, row.names = FALSE)

# ---- the modules at the chosen power -----------------------------------------------------------------------------
unlink(out, recursive = TRUE); dir.create(out, recursive = TRUE)
write.csv(P, file.path(out, "power.csv"), row.names = FALSE); write.csv(Q, file.path(out, "settings.csv"), row.names = FALSE)
k <- WGCNA::intramodularConnectivity(WGCNA::adjacency.fromSimilarity(S, type = para$networkType, power = chosen), colors = new)$kWithin
G$stored <- old; G$module <- new; G$kWithin <- k; G$kME <- best$kME
write.csv(G[order(G$module, -G$kWithin), c(intersect(c("feature_id", "ensembl", "symbol"), names(G)), "module", "kWithin", "kME", "degree", "stored")], file.path(out, "module-genes.csv"), row.names = FALSE)
shares <- function(x) { a <- sort(table(x), decreasing = TRUE); paste(sprintf("M%02d:%d", as.integer(names(a)), a)[seq_len(min(6L, length(a)))], collapse = " ") }
cat("\n"); for (m in seq_len(max(new))) { z <- G[G$module == m, ]; z <- z[order(-z$kWithin), ]
  cat(sprintf("P%02d %5d genes | %s | stored %s\n", m, nrow(z), paste(utils::head(z$symbol, 10L), collapse = " "), shares(z$stored))) }
cat("\nStored modules at the chosen power (M00 is grey)\n"); for (m in seq_len(max(old))) cat(sprintf("M%02d %5d genes | %s\n", m, sum(old == m), gsub("M", "P", shares(new[old == m]))))
log_msg("Done.")

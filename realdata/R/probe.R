# Modules of one stored run under the WGCNA settings: what the cut, the merging and the kME rule of
# WGCNA::blockwiseModules() each do. Prints only; writes nothing.
# Usage: Rscript --vanilla R/probe.R <root> <out name, e.g. magic3d_with_celltype>
args <- commandArgs(trailingOnly = TRUE); root <- normalizePath(args[1L], mustWork = TRUE)
source(file.path(root, "R", "common.R")); rd_load(); options(width = 200)
DETECT <- 0.995; STAY <- 0.3; CORE <- 0.5; MIN_SIZE <- 20L; MERGE <- 0.15   # defaults of blockwiseModules()
out <- file.path(root, "out", args[2L])
feat <- read.csv(file.path(out, "features.csv"), stringsAsFactors = FALSE)
old <- read.csv(file.path(out, "module-genes.csv"), stringsAsFactors = FALSE)
disc <- as.data.frame(arrow::read_parquet(file.path(out, "discoveries.parquet")))
block <- which(feat$spatial_available); ids <- feat$feature_id[block]
oid <- if ("feature_id" %in% names(old)) old$feature_id else old$ensembl
was <- old$module[match(ids, oid)]; if (anyNA(was)) stop("module-genes.csv does not match.")
degree <- tabulate(c(disc$i, disc$j), nrow(feat))[block]
tt <- structure(list(
  results = data.frame(i = disc$i, j = disc$j, score = disc$score, t1 = disc$t1, log_q = disc$log10_q * log(10)),
  features = data.frame(feature_index = block, variance = feat$variance[block],
                        variance_at_floor = feat$variance_at_floor[block] %in% TRUE),
  feature_id = feat$feature_id, threshold = list(q_value = RD_Q)), class = "spdeST_test")
rm(disc); invisible(gc())
W <- spdeST.wgcna(tt, indices = ids, verbose = TRUE); rm(tt); N <- W$networks$selected; rm(W); invisible(gc())
S <- pmax(pmin(N$correlation, 1), -1); diag(S) <- 1; D <- 1 - N$TOM; H <- N$tree
N$TOM <- N$adjacency <- N$covariance <- N$correlation <- NULL; invisible(gc())
h <- H$height; ref <- unname(quantile(h, 0.05, type = 1))
cat("tree heights:", signif(quantile(h, c(0, .05, .25, .5, .75, .95, 1)), 5), "; default cut", 0.99 * (max(h) - ref) + ref, "\n")
eig <- function(l) spdeST:::mgcvst_module_eigengenes_cpp(S, l, max(l))
num <- function(l) unname(spdeST:::.mgcvst_wgcna_number(l))
trim <- function(l) {   # blockwiseModules(): too few core genes -> grey; genes of low kME -> grey; too small -> grey
  k <- eig(l)$kME; new <- l
  for (m in seq_len(max(l))) { g <- which(l == m)
    if (sum(k[g] > CORE) < MIN_SIZE / 3) new[g] <- 0L else {
      new[g[k[g] < STAY]] <- 0L; if (sum(new[g] > 0L) < MIN_SIZE) new[g] <- 0L } }
  num(new)
}
show <- function(name, l0) {
  z <- spdeST:::.mgcvst_wgcna_merge(S, l0, MERGE); l <- unname(z$labels); k <- z$kME
  cat("\n==", name, ":", max(l0), "->", max(l), "modules after merging; grey", sum(l == 0L), "; in a module without a discovered pair",
      sum(l > 0L & degree == 0L), "; kME < 0.3:", sum(k < STAY, na.rm = TRUE), "; ARI-free overlap follows\n")
  C <- z$eigengene_correlation; diag(C) <- NA
  T <- data.frame(module = seq_len(max(l)), genes = tabulate(l, max(l)), kME_q05 = NA, kME_med = NA, low = NA, closest = NA, from = "")
  for (m in seq_len(max(l))) { g <- which(l == m); T$kME_q05[m] <- quantile(k[g], .05); T$kME_med[m] <- median(k[g])
    T$low[m] <- sum(k[g] < STAY); T$closest[m] <- if (max(l) > 1L) max(C[m, ], na.rm = TRUE) else NA
    b <- sort(table(was[g]), decreasing = TRUE); b <- b[seq_len(min(5L, length(b)))]
    T$from[m] <- paste(sprintf("%s:%d", names(b), b), collapse = " ") }
  print(T, row.names = FALSE, digits = 3, right = FALSE)
  if (startsWith(args[2L], "magic3d")) for (m in c(4L, 12L, 35L)) { b <- sort(table(l[was == m]), decreasing = TRUE)
    cat("earlier module", m, "(", sum(was == m), "genes ) now:", paste(sprintf("%s:%d", names(b), b), collapse = " "), "\n") }
  invisible(l)
}
cut <- function(height) num(as.integer(dynamicTreeCut::cutreeDynamic(H, cutHeight = height, distM = D, minClusterSize = MIN_SIZE,
  deepSplit = 2L, verbose = 0)))
a <- cut(NULL); if (!identical(a, num(unname(N$unmerged)))) stop("The cut is not reproduced.")
b <- cut(DETECT)
show("default cut", a); show("default cut, kME rule", trim(a))
show("cut 0.995", b); show("cut 0.995, kME rule (blockwiseModules)", trim(b))
log_msg("Done.")

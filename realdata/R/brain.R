# MAGIC 3D whole-brain inference of one branch, from its stored Stage 2 fit:
#   modules    spdeST.wgcna() with its defaults (WGCNA guidance) on the stored discoveries (similarity U / t1 of a discovered pair, 0 otherwise)
#   fields     per module, the fitted fields A u_g divided gene-wise by their spatial SD, averaged, standardized
#   PCA        the leading principal components of the standardized fitted fields, and the shared direction
#              of the score vectors as the field of its gene loadings
#   regions    per field and anatomical region: mean, top- and bottom-decile ratio; R^2 of the field on region
# Adds to <root>/out/magic3d_<branch>/ (overwriting): module-genes.csv, field-summary.csv, field-regions.csv,
# fields.parquet. No pair table and no matrix of pairs is stored.
# Usage: Rscript --vanilla R/brain.R <root> <no_celltype|with_celltype>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE)
branch <- match.arg(args[2L], c("no_celltype", "with_celltype"))
source(file.path(root, "R", "common.R"))
rd_load()
HIGH <- 0.1           # a high (low) score is in the top (bottom) decile of the field
N_PC <- 10L           # principal components reported
MIN_POINTS <- 500L    # regions with fewer points are not reported
REGION_SHA <- "79edcced7b059fe8c1d9cde9f106b2c00cf690390b0541a27604916a9644a75f"
out <- file.path(root, "out", paste0("magic3d_", branch))
dir <- normalizePath(Sys.getenv("MAGIC_DATA"), mustWork = TRUE)

# ---- inputs --------------------------------------------------------------------------------------------------
feat <- read.csv(file.path(out, "features.csv"), stringsAsFactors = FALSE)
disc <- as.data.frame(arrow::read_parquet(file.path(out, "discoveries.parquet")))
genes <- read.csv(file.path(dir, "genes.csv"), stringsAsFactors = FALSE, check.names = FALSE)
geo <- readRDS(file.path(dir, "geometry.rds")); d <- geo$data; A <- geo$A; rm(geo)
ann_file <- file.path(dir, "adata_3D_obs.csv")
if (digest::digest(file = ann_file, algo = "sha256", serialize = FALSE) != REGION_SHA) stop("Region file differs.")
ann <- read.csv(ann_file, stringsAsFactors = FALSE, check.names = FALSE)
m <- match(d$point_id, paste0("sample-", ann$sample, ":", sub("-z[0-9]+$", "", ann[[1L]])))
if (anyNA(m)) stop(sum(is.na(m)), " observations have no anatomical region.")
region <- ann$region[m]; rm(ann)
fit <- readRDS(file.path(out, "stage2-fit.rds"))
if (!identical(fit$feature_id, feat$feature_id)) stop("features.csv does not match the fit.")
if (!identical(dim(A), c(nrow(d), nrow(fit$target_coefficients)))) stop("A does not match the fit.")
block <- which(feat$spatial_available); ids <- feat$feature_id[block]
symbol <- if ("symbol" %in% names(genes)) genes$symbol[match(ids, genes[[1L]])] else ids
log_msg("magic3d / ", branch, ": ", length(block), " genes, ", nrow(d), " observations, ",
        length(unique(region)), " regions.")

# ---- modules -------------------------------------------------------------------------------------------------
tt <- structure(list(
  results = data.frame(i = disc$i, j = disc$j, score = disc$score, t1 = disc$t1, log_q = disc$log10_q * log(10)),
  features = data.frame(feature_index = block, variance = feat$variance[block],
                        variance_at_floor = feat$variance_at_floor[block] %in% TRUE),
  feature_id = feat$feature_id, threshold = list(q_value = RD_Q)), class = "spdeST_test")
U <- fit$target_coefficients[, block, drop = FALSE]; S <- fit$score_a[, block, drop = FALSE]
rm(fit); invisible(gc())
W <- spdeST.wgcna(tt, indices = ids, verbose = TRUE)
rm(tt); invisible(gc())
N <- W$networks$selected; rm(W)
if (!identical(N$feature_id, ids)) stop("The network does not hold the genes in the order of the block.")
label <- unname(N$labels)
conn <- WGCNA::intramodularConnectivity(N$adjacency, colors = label)
kme <- N$kME; unmerged <- unname(N$unmerged); limited <- N$limited; edges <- N$pairs; at_floor <- ids %in% N$variance_at_floor
rm(N); invisible(gc())
deg <- function(k) tabulate(c(disc$i[k], disc$j[k]), nrow(feat))[block]
G <- data.frame(ensembl = ids, symbol = symbol, module = label, kWithin = conn$kWithin, kTotal = conn$kTotal,
  degree = deg(rep(TRUE, nrow(disc))), degree_pos = deg(disc$rho > 0), degree_neg = deg(disc$rho < 0),
  kME = kme, module_unmerged = unmerged,
  variance_at_floor = at_floor, stringsAsFactors = FALSE)
write.csv(G[order(G$module, -G$kWithin), ], file.path(out, "module-genes.csv"), row.names = FALSE)
sizes <- sort(table(label[label > 0L]), decreasing = TRUE)
log_msg(length(sizes), " modules (", max(unmerged), " before merging), ", sum(label == 0L), " grey, largest ", sizes[1L], "; ", edges,
        " discovered pairs, ", limited, " limited to [-1, 1].")

# ---- module fields -------------------------------------------------------------------------------------------
n <- nrow(A); AtA <- Matrix::crossprod(A); abar <- Matrix::colMeans(A)
mu <- as.numeric(crossprod(abar, U))
v <- (colSums(U * as.matrix(AtA %*% U)) - n * mu^2) / (n - 1)
usable <- colSums(!is.finite(U)) == 0L & v > 0
std <- function(z) { z <- as.numeric(z); (z - mean(z)) / stats::sd(z) }
Fm <- list(); info <- list()
for (k in as.integer(names(sizes))) {
  g <- which(label == k & usable); w <- 1 / (length(g) * sqrt(v[g]))
  tag <- sprintf("M%02d", k)
  Fm[[tag]] <- std(A %*% as.numeric(U[, g, drop = FALSE] %*% w))
  info[[tag]] <- data.frame(field = tag, kind = "module", genes = sum(label == k), genes_used = length(g),
                            share = NA_real_, stringsAsFactors = FALSE)
}

# ---- principal components of the standardized fitted fields ---------------------------------------------------
# F = (A - 1 abar') U diag(v)^(-1/2), observations x genes, every column centred with SD 1. Its right singular
# vectors are those of R U diag((n - 1) v)^(-1/2), where R'R = A'A - n abar abar' (q x q).
e <- eigen(as.matrix(AtA) - n * tcrossprod(abar), symmetric = TRUE)
pos <- e$values > max(e$values) * 1e-10
g <- which(usable)
M <- sweep((sqrt(e$values[pos]) * t(e$vectors[, pos])) %*% U[, g, drop = FALSE], 2L, sqrt((n - 1) * v[g]), "/")
rm(e); sv <- svd(M, nu = 0L, nv = N_PC); rm(M)
component <- function(tag, kind, load, share) {   # the field of gene loadings `load` on the standardized fields
  load <- load * sign(sum(load))
  Fm[[tag]] <<- std(A %*% as.numeric(U[, g, drop = FALSE] %*% (load / sqrt(v[g]))))
  info[[tag]] <<- data.frame(field = tag, kind = kind, genes = length(g), genes_used = length(g), share = share,
                             stringsAsFactors = FALSE)
}
for (k in seq_len(N_PC)) component(sprintf("PC%02d", k), "pc", sv$v[, k], sv$d[k]^2 / sum(sv$d^2))
# The shared direction of the score vectors (first right singular vector of the unit-norm scores), as a field.
Z <- sweep(S[, g, drop = FALSE], 2L, sqrt(colSums(S[, g, drop = FALSE]^2)), "/"); rm(S)
ss <- svd(Z, nu = 0L, nv = 1L); rm(Z)
component("SCORE1", "score", ss$v[, 1L], ss$d[1L]^2 / sum(ss$d^2))
rm(U); invisible(gc())

# ---- regions -------------------------------------------------------------------------------------------------
size <- table(region); ok <- names(size)[size >= MIN_POINTS]
R <- do.call(rbind, lapply(names(Fm), function(tag) {
  z <- Fm[[tag]]; hi <- z >= stats::quantile(z, 1 - HIGH); lo <- z <= stats::quantile(z, HIGH)
  data.frame(field = tag, region = ok, points = as.integer(size[ok]), mean_z = as.numeric(tapply(z, region, mean)[ok]),
    top_ratio = as.numeric(tapply(hi, region, mean)[ok]) / mean(hi),
    bottom_ratio = as.numeric(tapply(lo, region, mean)[ok]) / mean(lo), stringsAsFactors = FALSE)
}))
write.csv(R, file.path(out, "field-regions.csv"), row.names = FALSE)
I <- do.call(rbind, info)
I$region_R2 <- vapply(I$field, function(tag) summary(stats::lm(Fm[[tag]] ~ factor(region)))$r.squared, 0)
I$slice_R2 <- vapply(I$field, function(tag) summary(stats::lm(Fm[[tag]] ~ factor(d$slice_id)))$r.squared, 0)
I$exposure_spearman <- vapply(I$field, function(tag) stats::cor(Fm[[tag]], d$exposure, method = "spearman"), 0)
best <- function(tag, col) { z <- R[R$field == tag, ]; z[which.max(z[[col]]), c("region", col)] }
I$top_region <- vapply(I$field, function(tag) best(tag, "top_ratio")$region, "")
I$top_ratio <- vapply(I$field, function(tag) best(tag, "top_ratio")$top_ratio, 0)
I$bottom_region <- vapply(I$field, function(tag) best(tag, "bottom_ratio")$region, "")
I$bottom_ratio <- vapply(I$field, function(tag) best(tag, "bottom_ratio")$bottom_ratio, 0)
I$hubs <- vapply(I$field, function(tag) if (grepl("^M", tag)) {
  z <- G[G$module == as.integer(sub("^M", "", tag)), ]; paste(utils::head(z$symbol[order(-z$kWithin)], 8L), collapse = " ")
} else "", "")
write.csv(cbind(data = "magic3d", branch = branch, I), file.path(out, "field-summary.csv"), row.names = FALSE)
arrow::write_parquet(data.frame(point_id = d$point_id, slice_id = d$slice_id, x_mm = d$x_mm, y_mm = d$y_mm,
  z_mm = d$z_mm, region = region, as.data.frame(Fm), stringsAsFactors = FALSE),
  file.path(out, "fields.parquet"), compression = "zstd")
print(I[, c("field", "genes", "share", "region_R2", "slice_R2", "exposure_spearman", "top_region", "top_ratio")], row.names = FALSE, digits = 3)
log_msg("Done.")

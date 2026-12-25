# Visium-B and Mux, one branch: modules from the stored Stage 2 discoveries.
#   modules    spdeST.wgcna() with its defaults (WGCNA guidance) on the stored discoveries (similarity U / t1 of a discovered pair, 0 otherwise)
# Adds to <root>/out/<data>_<branch>/ (overwriting): module-genes.csv (one row per fitted feature; `ensembl` is the
# Ensembl gene of an RNA feature and empty otherwise, so that enrich.py queries genes only).
# Usage: Rscript --vanilla R/modules.R <root> <visium_b|mux> <branch>
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1L], mustWork = TRUE)
data <- match.arg(args[2L], c("visium_b", "mux"))
source(file.path(root, "R", "common.R")); source(file.path(root, "R", "data.R")); rd_load()
branch <- match.arg(args[3L], rd_branches[[data]])
out <- file.path(root, "out", paste0(data, "_", branch))
feat <- read.csv(file.path(out, "features.csv"), stringsAsFactors = FALSE)
disc <- as.data.frame(arrow::read_parquet(file.path(out, "discoveries.parquet")))
block <- which(feat$spatial_available); ids <- feat$feature_id[block]
type <- if (data == "mux") feat$group[block] else rep("RNA", length(block))
log_msg(data, " / ", branch, ": ", length(block), " features, ", nrow(disc), " discovered pairs.")
tt <- structure(list(
  results = data.frame(i = disc$i, j = disc$j, score = disc$score, t1 = disc$t1, log_q = disc$log10_q * log(10)),
  features = data.frame(feature_index = block, variance = feat$variance[block],
                        variance_at_floor = feat$variance_at_floor[block] %in% TRUE),
  feature_id = feat$feature_id, threshold = list(q_value = RD_Q)), class = "spdeST_test")
W <- spdeST.wgcna(tt, indices = ids, verbose = TRUE)
N <- W$networks$selected; rm(W)
if (!identical(N$feature_id, ids)) stop("The network does not hold the features in the order of the block.")
label <- unname(N$labels)
conn <- WGCNA::intramodularConnectivity(N$adjacency, colors = label)
deg <- function(k) tabulate(c(disc$i[k], disc$j[k]), nrow(feat))[block]
G <- data.frame(feature_id = ids, ensembl = ifelse(type == "RNA", sub("\\.[0-9]+$", "", sub("^RNA:", "", ids)), ""),
  symbol = feat$label[block], type = type, module = label, kWithin = conn$kWithin, kTotal = conn$kTotal,
  degree = deg(rep(TRUE, nrow(disc))), degree_pos = deg(disc$rho > 0), degree_neg = deg(disc$rho < 0),
  kME = N$kME, module_unmerged = unname(N$unmerged),
  variance_at_floor = ids %in% N$variance_at_floor, stringsAsFactors = FALSE)
lonely <- sum(G$module == 0L & G$degree == 0L)
G <- G[order(G$module, -G$kWithin), ]
write.csv(G, file.path(out, "module-genes.csv"), row.names = FALSE)
sizes <- sort(table(label[label > 0L]), decreasing = TRUE)
log_msg(length(sizes), " modules (", max(N$unmerged), " before merging), ", sum(label == 0L), " grey (", lonely, " without a discovered pair); ", N$pairs,
        " discovered pairs, ", N$limited, " limited to [-1, 1].")
S <- do.call(rbind, lapply(names(sizes), function(k) { z <- G[G$module == as.integer(k), ]
  data.frame(module = sprintf("M%02d", as.integer(k)), features = nrow(z),
    types = paste(names(table(z$type)), table(z$type), collapse = " "), degree_pos = sum(z$degree_pos),
    degree_neg = sum(z$degree_neg), hubs = paste(utils::head(z$symbol, 8L), collapse = " "), stringsAsFactors = FALSE) }))
print(S, row.names = FALSE, right = FALSE)
log_msg("Done.")

# Real-data runs of spdeST: shared settings and helpers. Thread counts come only from CONFIG.sh.
RD_VERSION <- "0.0.1.9086"
RD_Q <- 0.05
RD_ADJUST_GENES <- c(visium_b = "BH", mux = "BY", magic3d = "BY")   # selection of the genes; the pairs use BY
RD_KAPPA_UNIT <- 0.1
RD_CHUNK_SIZE <- 25L
RD_PCA_RANK <- 100L
RD_MISMATCH_N <- 5000L
RD_MISMATCH_SEED <- 20261120L
RD_PROBS <- c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)

log_msg <- function(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)

rd_load <- function() {
  lib <- normalizePath(Sys.getenv("SPDEST_LIB"), mustWork = TRUE)
  dep <- Sys.getenv("DEP_LIB")
  .libPaths(c(lib, if (nzchar(dep)) normalizePath(dep, mustWork = TRUE), .libPaths()))
  suppressPackageStartupMessages({
    library(Matrix); library(BiocParallel); library(mgcv); library(spdeST)
  })
  if (!identical(normalizePath(dirname(find.package("spdeST"))), lib)) stop("spdeST not loaded from ", lib)
  if (!identical(as.character(packageVersion("spdeST")), RD_VERSION)) stop("spdeST ", RD_VERSION, " is required.")
  invisible(lib)
}

rd_bpparam <- function(workers) {
  if (workers == 1L) BiocParallel::SerialParam() else
    BiocParallel::MulticoreParam(workers = workers, stop.on.error = TRUE)
}

# The output directory of one branch, emptied: a run overwrites the previous one.
rd_out <- function(root, data, branch, smoke) {
  out <- file.path(root, if (smoke > 0L) "smoke" else "out", paste0(data, "_", branch))
  unlink(out, recursive = TRUE)
  dir.create(out, recursive = TRUE)
  out
}

rd_verify_inputs <- function(dir, manifest) {
  f <- file.path(dir, names(manifest))
  if (any(!file.exists(f))) stop("Missing input file(s): ", paste(names(manifest)[!file.exists(f)], collapse = ", "))
  h <- vapply(f, function(x) digest::digest(file = x, algo = "sha256", serialize = FALSE), character(1L))
  bad <- unname(h) != unname(unlist(manifest))
  if (any(bad)) stop("Input sha256 differs for: ", paste(names(manifest)[bad], collapse = ", "))
  invisible(TRUE)
}

# Benjamini-Yekutieli in log space (NA stays NA, not counted).
rd_by_log <- function(lp) {
  out <- rep(NA_real_, length(lp)); ok <- which(is.finite(lp)); m <- length(ok)
  if (!m) return(out)
  o <- ok[order(lp[ok], decreasing = TRUE)]
  out[o] <- pmin(cummin(lp[o] + log(m) + log(sum(1 / seq_len(m))) - log(m:1)), 0)
  out
}

rd_valid <- function(d) is.finite(d$marginal_p_value) & d$marginal_p_value >= 0 & d$marginal_p_value <= 1

rd_fmt <- function(x, d = 4) formatC(x, digits = d, format = "g")
rd_qhead <- function() c(paste0("| 量 | ", paste(paste0(RD_PROBS * 100, "%"), collapse = " | "), " |"),
                         paste0("|---|", strrep("---:|", length(RD_PROBS))))
rd_qrow <- function(name, x) paste0("| ", name, " | ",
  paste(rd_fmt(stats::quantile(x, RD_PROBS, na.rm = TRUE, names = FALSE)), collapse = " | "), " |")

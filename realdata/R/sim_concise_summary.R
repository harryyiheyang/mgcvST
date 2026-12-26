# Table of the simulation of sim_concise.R: Rscript --vanilla R/sim_concise_summary.R <out.dir>
f <- list.files(commandArgs(TRUE)[1L], "^concise_rep[0-9]+\\.csv$", full.names = TRUE)
x <- do.call(rbind, lapply(f, read.csv))
row <- function(z, method, est, p) data.frame(rho0 = z$rho0[1L], method, pairs = nrow(z), missing = sum(is.na(est)),
  mean = mean(est, na.rm = TRUE), sd = sd(est, na.rm = TRUE), se.mean = sd(est, na.rm = TRUE) / sqrt(sum(!is.na(est))),
  reject = mean(p < 0.05, na.rm = TRUE))
one <- function(z) rbind(row(z, "spdeST", ifelse(z$status == 0L, z$rho, NA), exp(z$log_p)), row(z, "CONCISE", z$concise, z$concise_p),
                         row(z, "log Pearson", z$log_pearson, rep(NA_real_, nrow(z))))
options(width = 200)
cat(length(f), "replicates\n"); print(do.call(rbind, lapply(split(x, x$rho0), one)), row.names = FALSE, digits = 3)
cat("\nBy mean count\n"); print(do.call(rbind, lapply(split(x, list(x$rho0, x$mu1, x$mu2), drop = TRUE), function(z) cbind(mu1 = z$mu1[1L], mu2 = z$mu2[1L], one(z)[1:2, ]))), row.names = FALSE, digits = 3)
cat(sprintf("\nMedian seconds per replicate: spdeST %.0f, CONCISE %.0f\n", median(tapply(x$sec_spdest, x$rep, max)), median(tapply(x$sec_concise, x$rep, max))))

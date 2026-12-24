# Summary of the HE regression simulation: bias, SD against SE, coverage, by cell.
# Rscript --vanilla R/summary.R <out.dir> <visium_b|magic3d>
args <- commandArgs(TRUE)
out.dir <- args[1L]
data <- args[2L]
q.scan <- 0.05
z0 <- qnorm(0.975)

ff <- list.files(out.dir, pattern = paste0("^", data, "_rep[0-9]+\\.csv$"), full.names = TRUE)
P0 <- do.call(rbind, lapply(ff, read.csv))
P0$cell <- paste(P0$mu1, P0$mu2, sep = "/")
P0$ok <- P0$status == 0 & P0$conv1 & P0$conv2 & is.finite(P0$rho)
P0$floor <- P0$floor1 | P0$floor2
P0$sel <- P0$q1 <= q.scan & P0$q2 <= q.scan
P <- P0[P0$ok, ]
P$se <- 1 / sqrt(P$t1)
P$se1 <- P$se * pmax(1 - P$rho^2, 0)
P$cov0 <- abs(P$rho - P$rho0) <= z0 * P$se
P$cov1 <- abs(P$rho - P$rho0) <= z0 * P$se1
r <- pmin(pmax(P$rho, -1 + 1e-6), 1 - 1e-6)
P$cov2 <- abs(atanh(r) - atanh(P$rho0)) <= z0 * P$se
P$rej <- P$log_p <= log(0.05)

S <- NULL
for (set in c("all", "selected")) for (ce in c("all", unique(P$cell))) for (b in sort(unique(P$rho0))) {
  s0 <- P0$rho0 == b & (ce == "all" | P0$cell == ce)
  k <- P$rho0 == b & (ce == "all" | P$cell == ce) & (set == "all" | P$sel %in% TRUE)
  d <- P[k, ]
  if (nrow(d) < 2L) next
  # pairs within a replicate are independent by construction
  S <- rbind(S, data.frame(
    data = data, set = set, cell = ce, rho0 = b, pairs = nrow(d), failed = sum(!P0$ok[s0]),
    floor = mean(d$floor), t1 = median(d$t1), mean = mean(d$rho), median = median(d$rho),
    bias = mean(d$rho) - b, mc_se = sd(d$rho) / sqrt(nrow(d)),
    q05 = quantile(d$rho, 0.05), q95 = quantile(d$rho, 0.95),
    sd = sd(d$rho), rmse = sqrt(mean((d$rho - b)^2)),
    se_null = sqrt(mean(d$se^2)), se_alt = sqrt(mean(d$se^2)) * (1 - b^2),
    cover_null = mean(d$cov0), cover_alt = mean(d$cov1), cover_fisher = mean(d$cov2),
    reject = mean(d$rej), positive = mean(d$U > 0), out_of_range = mean(abs(d$rho) > 1),
    var_median = median(c(d$var1, d$var2)), row.names = NULL))
}
write.csv(S, file.path(out.dir, paste0(data, "_summary.csv")), row.names = FALSE)

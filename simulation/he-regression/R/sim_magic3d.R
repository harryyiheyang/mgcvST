# HE regression simulation on the MAGIC 3D brain: rho = U / t1 of gene pairs with a known field correlation.
# Rscript --vanilla R/sim_magic3d.R <out.dir> <threads> <first rep> <last rep>
args <- commandArgs(TRUE)
out.dir <- args[1L]
threads <- as.integer(args[2L])
reps <- as.integer(args[3L]):as.integer(args[4L])
.libPaths(c(Sys.getenv("SPDEST_LIB"), Sys.getenv("DEP_LIB"), .libPaths()))
library(Matrix)
library(BiocParallel)
library(mgcv)
library(spdeST)
stopifnot(packageVersion("spdeST") == "0.0.1.9085")

# ---- settings ----
kappa <- 0.1
rho0 <- c(-0.6, -0.3, 0, 0.3, 0.6)
lev <- rbind(c(2, 2), c(2, 0.3), c(0.3, 0.3))
copies <- 10L
sigma <- 0.5
size <- 2
max.coef <- 3
rank <- 100L
seed <- 20261224L

# ---- geometry and model ----
geo <- readRDS(Sys.getenv("MAGIC_INPUT"))
D <- geo$data
D$celltype <- factor(D$celltype, levels = geo$celltype_levels)
mesh <- fmesher::fm_mesh_3d(loc = geo$mesh$loc, tv = geo$mesh$tv)
model <- spdeST.set(response ~ celltype + offset(log(exposure)), D, family = nb(), mesh = mesh,
                    kappa = kappa, coordinates = c("x_mm", "y_mm", "z_mm"))
X <- model$spde_spec$fixed$X
A <- model$spde_spec$random[[1L]]$A
Q <- model$spde_spec$random[[1L]]$Q
g <- model$spde_spec$random[[1L]]$constraint
off <- model$offset
n <- nrow(X)
m <- ncol(A)

# ---- field covariance under the constraint, average variance 1 over the spots ----
S <- as.matrix(solve(Q))
S <- S - tcrossprod(S %*% g) / sum(g * (S %*% g))
eg <- eigen((S + t(S)) / 2, symmetric = TRUE)
H <- eg$vectors[, 1:(m - 1L)] %*% diag(sqrt(pmax(eg$values[1:(m - 1L)], 0)))
AH <- as.matrix(A %*% H)
v0 <- mean(rowSums(AH^2))
AH <- AH / sqrt(v0)

# ---- cell type effects of real genes ----
R <- readRDS(Sys.getenv("MAGIC_FIT"))
C <- R$nuisance_coefficients
rownames(C) <- colnames(X)
C <- C[-1L, , drop = FALSE]
C <- C[, colSums(!is.finite(C)) == 0L & apply(abs(C), 2L, max) <= max.coef, drop = FALSE]
rm(R)

# ---- design: independent gene pairs ----
des <- expand.grid(rho = rho0, lev = seq_len(nrow(lev)), copy = seq_len(copies))
nblk <- nrow(des)
p <- 2L * nblk
mu0 <- as.numeric(t(lev[des$lev, ]))
ids <- sprintf("g%04d", seq_len(p))
i1 <- seq(1L, p, by = 2L)
i2 <- i1 + 1L
rm(S, eg, H, geo)
invisible(gc())

for (r in reps) {
  f <- file.path(out.dir, sprintf("magic3d_rep%03d.csv", r))
  if (file.exists(f)) next
  set.seed(seed + r)
  E <- matrix(rnorm((m - 1L) * p), m - 1L, p)
  E[, i2] <- sweep(E[, i1], 2L, des$rho, "*") + sweep(E[, i2], 2L, sqrt(1 - des$rho^2), "*")
  Z <- AH %*% E
  gene <- sample(ncol(C), p, replace = TRUE)
  eta <- off + X[, -1L] %*% C[, gene] + sigma * Z
  eta <- sweep(eta, 2L, log(mu0) - log(colMeans(exp(eta))), "+")
  Y <- t(matrix(rnbinom(n * p, mu = exp(eta), size = size), n, p))
  storage.mode(Y) <- "double"
  rownames(Y) <- ids
  rm(Z, eta)

  scan <- spdeST.scan(Y, model, feature_id = ids, BPPARAM = SerialParam(),
                      chunk_size = 100L, threads = threads)
  fit <- spdeST.estimate(scan, Y, features = "all", BPPARAM = SerialParam(),
                      chunk_size = 100L, threads = threads)
  tst <- spdeST.test(fit, pairs = cbind(i1, i2), threads = threads, moments = "pcalearning",
                     rank = rank, adjust = "none", verbose = FALSE)
  z <- tst$results[match(i1, tst$results$i), ]
  d <- fit$diagnostics
  F1 <- tst$features[match(i1, tst$features$feature_index), ]
  F2 <- tst$features[match(i2, tst$features$feature_index), ]
  out <- data.frame(
    rep = r, rho0 = des$rho, mu1 = mu0[i1], mu2 = mu0[i2],
    U = z$score, t1 = z$t1, rho = z$score / z$t1, log_p = z$log_p_two_sided, status = z$status,
    q1 = d$marginal_q_value[i1], q2 = d$marginal_q_value[i2],
    var1 = F1$variance * v0, var2 = F2$variance * v0,
    floor1 = F1$variance_at_floor, floor2 = F2$variance_at_floor,
    trM1 = F1$trace_M, trM2 = F2$trace_M,
    conv1 = d$converged[i1], conv2 = d$converged[i2]
  )
  write.csv(out, f, row.names = FALSE)
}

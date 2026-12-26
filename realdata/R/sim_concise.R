# Visium-B, gene pairs with a known correlation of their spatial fields: the HE regression rho = U / t1 of spdeST and the
# spatial co-expression of CONCISE (Zhao et al. 2026, github.com/jiazhao97/CONCISE, R/concise_coexp.R) on the same counts.
# The design is that of the HE regression simulation. CONCISE takes no covariates; it gets the depth of the model as library
# size. Its corr_hat is the within-spot covariance over the root of the two total variances.
# Rscript --vanilla R/sim_concise.R <out.dir> <threads> <first rep> <last rep>; CONCISE_R is the path of concise_coexp.R
args <- commandArgs(TRUE)
out.dir <- args[1L]
threads <- as.integer(args[2L])
reps <- as.integer(args[3L]):as.integer(args[4L])
.libPaths(c(Sys.getenv("SPDEST_LIB"), Sys.getenv("DEP_LIB"), .libPaths()))
library(Matrix)
library(BiocParallel)
library(mgcv)
library(spdeST)
concise.file <- Sys.getenv("CONCISE_R")
stopifnot(digest::digest(file = concise.file, algo = "sha256", serialize = FALSE) ==
            "c9b740793813a08eedb0ead09e05040b16a88489da98622676ce01a47b66a47d")
source(concise.file)
pdist <- function(X, metric, p) as.matrix(dist(X))  # rdist::pdist(metric = "euclidean"), which CONCISE does not import
cat("spdeST", as.character(packageVersion("spdeST")), "\n")

# ---- settings ----
kappa <- 0.1
rho0 <- c(-0.6, -0.3, 0, 0.3, 0.6)
lev <- rbind(c(2, 2), c(2, 0.3), c(0.3, 0.3))
copies <- 10L
sigma <- 0.5
size <- 2
max.coef <- 3
seed <- 20261224L

# ---- geometry and model ----
x <- readRDS(Sys.getenv("VISIUM_INPUT"))
D <- x$D
basis <- spde_basis(x$mesh, as.matrix(D[, c("x", "y")]), kappa = kappa, project_intercept = TRUE)
fo <- response ~ offset(offset0) + cell_type + s(x, y, bs = "spde", xt = basis)
environment(fo) <- list2env(list(basis = basis))
model <- spdeST.set(fo, D, family = nb(link = "log"))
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
R <- readRDS(Sys.getenv("VISIUM_FIT"))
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
BPPARAM <- if (threads > 1L) MulticoreParam(threads) else SerialParam()

for (r in reps) {
  f <- file.path(out.dir, sprintf("concise_rep%03d.csv", r))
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

  time0 <- proc.time()[3L]
  scan <- spdeST.scan(Y, model, feature_id = ids, BPPARAM = BPPARAM, chunk_size = 25L)
  fit <- spdeST.estimate(scan, Y, features = "all", BPPARAM = BPPARAM, chunk_size = 25L)
  tst <- spdeST.test(fit, pairs = cbind(i1, i2), threads = threads, moments = "exact",
                     adjust = "none", verbose = FALSE)
  time1 <- proc.time()[3L]
  z <- tst$results[match(i1, tst$results$i), ]
  text <- capture.output(con <- CONCISE_coexp(ids, Y, as.matrix(D[, c("x", "y")]), remove_invalid_genes = TRUE,
                                              lib_size = exp(off)))
  time2 <- proc.time()[3L]
  con <- con[match(paste(ids[i1], ids[i2]), paste(con$gene1, con$gene2)), ]  # NA: CONCISE dropped a gene
  d <- fit$diagnostics
  L <- log1p(t(Y) / exp(off))
  F1 <- tst$features[match(i1, tst$features$feature_index), ]
  F2 <- tst$features[match(i2, tst$features$feature_index), ]
  out <- data.frame(
    rep = r, rho0 = des$rho, mu1 = mu0[i1], mu2 = mu0[i2],
    U = z$score, t1 = z$t1, rho = z$score / z$t1, log_p = z$log_p_two_sided, status = z$status,
    q1 = d$marginal_q_value[i1], q2 = d$marginal_q_value[i2],
    var1 = F1$variance * v0, var2 = F2$variance * v0,
    floor1 = F1$variance_at_floor, floor2 = F2$variance_at_floor,
    trM1 = F1$trace_M, trM2 = F2$trace_M,
    conv1 = d$converged[i1], conv2 = d$converged[i2],
    concise = con$corr_hat, concise_p = con$p_value,
    log_pearson = vapply(seq_len(nblk), function(k) cor(L[, i1[k]], L[, i2[k]]), 0),
    sec_spdest = time1 - time0, sec_concise = time2 - time1
  )
  write.csv(out, f, row.names = FALSE)
}

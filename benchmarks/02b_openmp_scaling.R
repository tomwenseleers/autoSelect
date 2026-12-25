# OpenMP thread-scaling benchmark for both C++17 kernels of autoSelect:
#   1. Path A: Dense ultrahigh-dimensional Gaussian ISIS (n=800, p=250,000, s=30)
#   2. Path B: Sparse nonnegative multichannel Poisson GC/MS (n=p=5,000, m=226, s=500)

suppressPackageStartupMessages({
  library(autoSelect)
  library(Matrix)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoSelect/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

threads <- c(1L, 2L, 4L, 8L)
rows <- list()

cat("=== OpenMP Scaling 1: Dense ISIS (n=800, p=250,000, s=30) ===\n")
set.seed(7001L)
n1 <- 800L; p1 <- 250000L; s1 <- 30L
X1 <- matrix(rnorm(n1 * p1), n1, p1)
act1 <- sort(sample.int(p1, s1))
b1 <- rep(0.55, s1) * sample(c(-1, 1), s1, replace = TRUE)
y1 <- as.numeric(X1[, act1] %*% b1) + rnorm(n1, sd = 1.0)
# Warmup
invisible(gselect(X1, y1, ic = "fdr", max_groups = 60L, screen_k = 150L, pair_swaps = FALSE, ncores = 8L))
t_base1 <- NA_real_
for (th in threads) {
  el <- min(replicate(2L, {
    t0 <- proc.time()[3L]
    f <- gselect(X1, y1, ic = "fdr", max_groups = 60L, screen_k = 150L, pair_swaps = FALSE, ncores = th)
    proc.time()[3L] - t0
  }))
  if (th == 1L) t_base1 <- el
  cat(sprintf("Dense ISIS | threads=%d | %.3fs | speedup=%.2fx\n", th, el, t_base1 / el))
  rows[[paste0("dense_", th)]] <- data.frame(
    kernel = "Dense ISIS (800 x 250,000)", threads = th,
    seconds = round(el, 3), speedup = round(t_base1 / el, 2),
    stringsAsFactors = FALSE
  )
}
rm(X1); gc(FALSE)

cat("=== OpenMP Scaling 2: Sparse Multichannel Deconv (5,000 x 5,000 x 226, s=500) ===\n")
sd2 <- sim_deconv(n = 5000L, p = 5000L, k = 500L, m = 226L, seed = 7002L)
# Warmup
invisible(gselect(sd2$X, sd2$Y, family = poisson("identity"), intercept = FALSE,
                  nonnegative = TRUE, grouped = TRUE, ic = "support", ncores = 8L))
t_base2 <- NA_real_
for (th in threads) {
  el <- min(replicate(2L, {
    t0 <- proc.time()[3L]
    f <- gselect(sd2$X, sd2$Y, family = poisson("identity"), intercept = FALSE,
                 nonnegative = TRUE, grouped = TRUE, ic = "support", ncores = th)
    proc.time()[3L] - t0
  }))
  if (th == 1L) t_base2 <- el
  cat(sprintf("Sparse Deconv | threads=%d | %.3fs | speedup=%.2fx\n", th, el, t_base2 / el))
  rows[[paste0("sparse_", th)]] <- data.frame(
    kernel = "Sparse Deconv (5k x 5k x 226)", threads = th,
    seconds = round(el, 3), speedup = round(t_base2 / el, 2),
    stringsAsFactors = FALSE
  )
}

sc_out <- do.call(rbind, rows)
write.csv(sc_out, file.path(res_dir, "openmp_scaling.csv"), row.names = FALSE)
print(sc_out)

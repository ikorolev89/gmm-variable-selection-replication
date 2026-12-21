#!/usr/bin/env Rscript
# Online Appendix B.2. Call from the package root after R/simulate.R.
# The grid comparison uses n = 100 and c = 1 in each design. Regenerate those
# samples in draw order, and check the three-point grid against the main fit.
options(warn = 2)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1,
           OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L)
  stop("Usage: Rscript --vanilla R/grid.R OUTPUT_DIR DRAWS WORKERS")
out <- args[1]
N <- as.integer(args[2])
workers <- as.integer(args[3])
stopifnot(N >= 2L, workers >= 1L)
source("R/estimators.R")
Rcpp::sourceCpp("src/grid.cpp")

# Each candidate consists of preliminary Lasso, adaptive Lasso, and ridge
# tuning parameters. A tied grid restricts all three values to be equal.
# For the endpoint comparisons the middle and largest unrestricted grids
# (free8 and free13) are also called "512" and "2197".
main <- c("tied3", "free3", "tied8", "free8", "tied13", "free13")
endpoints <- c("free8", "lower", "higher", "free13", "no100lasso", "no100ridge")
grid_names <- union(main, endpoints)
sizes <- setNames(c(3, 27, 8, 512, 13, 2197, 12^3, 9^3, 12^2*13, 13^2*12),
                  grid_names)
lambda <- 10^(-10:2)
n <- 100L
truth <- 21L     # bits 0, 2, 4 represent columns 1, 3, 5
noise <- 10L     # bits 1, 3 represent columns 2, 4
bits <- 2^(0:4)
clip <- function(b) pmax(pmin(b, 10), -10)

grid_draw <- function(theta, P, U, tied_beta, tied_refit) {
  u <- simulate_draw(n, theta, P, U)
  xy <- centered_fit(u$y, u$Y, u$Z)
  x <- xy$x
  r <- drop(xy$r)
  qx <- qr(x)
  full <- qr.coef(qx, r)
  fit <- evaluate_grids(x, r, crossprod(x), drop(crossprod(x, r)), full, lambda, n)
  dimnames(fit) <- list(grid_names, c(paste0("b", 1:5), "pre", "adaptive", "ridge",
      "mask", "hits", "score", "visited", "best_true", "count", "direct_mask",
      "kkt", "fallbacks"))
  # Check candidate counts, optimization, and equivalence of direct and
  # relative scores. A grid expansion cannot increase the minimized score.
  mask <- as.integer(fit[, "mask"])
  score <- fit[, "score"]
  hit <- fit[, "hits"] > 0
  oracle_score <- sum(qr.resid(qr(x[, c(1,3,5)]), r)^2) -
                  sum(qr.resid(qx, r)^2) - 2 * log(n)
  stopifnot(all(fit[, "count"] == sizes), all(fit[, "kkt"] < 1e-7),
            all(mask == fit[, "direct_mask"]), all(is.finite(score)),
            all(score >= -5 * log(n) - 1e-8),
            all(diff(score[c("tied3", "tied8", "tied13")]) <= 0),
            all(diff(score[c("free3", "free8", "free13")]) <= 0),
            all(score[c("tied3", "tied8", "tied13")] >= score[c("free3", "free8", "free13")]),
            all(score[c("lower", "higher")] <= score["free8"] + 1e-9),
            all(score["free13"] <= score + 1e-9),
            all(hit == is.finite(fit[, "best_true"])),
            all(hit == ((fit[, "visited"] %/% 2^truth) %% 2 == 1)),
            all(fit[, "best_true"] >= score),
            all(fit[, "best_true"] >= oracle_score - 1e-7),
            all((mask == truth) == (score == fit[, "best_true"])))

  # Refit each winning support once; the empty model estimates five zeros.
  refit <- matrix(0, length(mask), 5L, dimnames = list(grid_names, NULL))
  for (m in unique(mask)) {
    S <- which(bitwAnd(m, as.integer(bits)) != 0L)
    if (!length(S)) next
    b <- if (m == 31L) full else qr.coef(qr(x[, S, drop = FALSE]), r)
    refit[mask == m, S] <- rep(b, each = sum(mask == m))
  }
  penalized <- fit[, 1:5]
  stopifnot(all(drop((abs(penalized) > 1e-9) %*% bits) == mask),
            all((penalized != 0) == (refit != 0)),
            all((refit["tied3", ] != 0) == (tied_refit != 0)),
            max(abs(refit["tied3", ] - tied_refit)) < 1e-7,
            max(abs(penalized["tied3", ] - tied_beta)) < 1e-7)
  cbind(mask = mask, score = score, available = hit,
        penalized_loss = rowMeans(sweep(clip(penalized), 2, theta)^2),
        loss = rowMeans(sweep(clip(refit), 2, theta)^2),
        capped = rowSums(abs(cbind(penalized, refit)) > 10) > 0,
        kkt = fit[, "kkt"], fallbacks = fit[, "fallbacks"])
}

run_design <- function(d) {
  core <- readRDS(file.path(out, sprintf("core_d%d_n100.rds", d)))
  theta <- paper_theta(d)
  P <- paper_pi()
  U <- chol(paper_sigma())
  stopifnot(core$design == d, core$n == n, all(core$theta == theta),
            dim(core$est)[1] == N)
  e <- core$est[, , , "c100"]
  aic <- rowMeans(sweep(clip(e[, , "aic"]), 2, theta)^2)
  bic_mask <- drop((e[, , "bic"] != 0) %*% bits)
  set_stream(d, n)
  draws <- array(NA_real_, c(N, length(grid_names), 8L),
                 dimnames = list(NULL, grid_names,
                    c("mask", "score", "available", "penalized_loss", "loss",
                      "capped", "kkt", "fallbacks")))
  for (i in seq_len(N)) {
    draws[i, , ] <- tryCatch(
      grid_draw(theta, P, U, e[i, , "elastic"], e[i, , "post_elastic"]),
      error = function(err) stop("Grid, design ", d, ", draw ", i, ": ", conditionMessage(err)))
  }
  stopifnot(all(is.finite(draws)), identical(.Random.seed, core$next_rng))
  message("Grid design ", d, ": ", N, " draws, maximum KKT residual ",
          format(max(draws[, , "kkt"]), digits = 3),
          ", exhaustive sign searches ", sum(draws[, 1, "fallbacks"]))

  # The bic_ prefix denotes the Q + k log(n) tuning rule. AIC and BIC
  # themselves always use the separate exhaustive 32-model comparison.
  base <- data.frame(design = d, n = n, c = 1, grid = main,
                     combinations = unname(sizes[main]), draws = N)
  mask <- draws[, , "mask"]
  omit <- bitwAnd(as.integer(mask), truth) != truth
  dim(omit) <- dim(mask)
  dimnames(omit) <- dimnames(mask)
  summary <- cbind(base,
     bic_exact_pct = 100 * colMeans(mask[, main] == truth),
     bic_omitted_pct = 100 * colMeans(omit[, main]),
     bic_extra_pct = 100 * colMeans(matrix(bitwAnd(as.integer(mask[, main]), noise) != 0L, N)),
     bic_rmse = sqrt(colMeans(draws[, main, "penalized_loss"])),
     bic_refit_rmse = sqrt(colMeans(draws[, main, "loss"])),
     capped = colSums(draws[, main, "capped"]))

  # Delta method on the log RMSE ratio using within-draw loss differences.
  paired <- do.call(rbind, lapply(seq_along(main), function(j) {
    loss <- draws[, main[j], "loss"]
    ratio <- sqrt(mean(loss) / mean(aic))
    se <- sd(loss / mean(loss) - aic / mean(aic)) / (2 * sqrt(N))
    data.frame(base[j, ], method = "modified_refit", reference = "aic",
               ratio = ratio, low = ratio * exp(-qnorm(.975) * se),
               high = ratio * exp(qnorm(.975) * se),
               pct_change = 100 * (ratio - 1), log_se = se)
  }))

  # Counts compare each grid with free8 on the same draws. Preserve the full
  # denominator N in the MSE contribution of newly omitted regressors.
  cases <- c("512", "lower", "higher", "2197", "no100lasso", "no100ridge")
  endpoint <- do.call(rbind, lapply(seq_along(endpoints), function(j) {
    g <- endpoints[j]
    newly <- !omit[, "free8"] & omit[, g]
    delta <- draws[, g, "loss"] - draws[, "free8", "loss"]
    data.frame(design = d, n = n, c = 1, grid = cases[j], combinations = sizes[[g]],
               relative_score = mean(draws[, g, "score"]),
               available = mean(draws[, g, "available"]), correct = mean(mask[, g] == truth),
               agree = mean(mask[, g] == bic_mask), omit = mean(omit[, g]),
               new = sum(newly), saved = sum(omit[, "free8"] & !omit[, g]),
               rmse = sqrt(mean(draws[, g, "loss"])), aic = sqrt(mean(aic)),
               mask_diffs_vs_512 = sum(mask[, g] != mask[, "free8"]),
               mask_diffs_vs_2197 = sum(mask[, g] != mask[, "free13"]),
               mse_change = mean(delta), mse_from_new_omissions = mean(delta * newly))
  }))
  list(summary = summary, paired = paired, grid_endpoints = endpoint)
}

# Parallelize across designs only. Each design uses its own fixed stream.
workers <- if (.Platform$OS.type == "windows") 1L else min(2L, workers)
result <- parallel::mclapply(1:2, run_design, mc.cores = workers, mc.set.seed = FALSE)
stopifnot(all(vapply(result, is.list, logical(1))))
dest <- file.path(out, "summary", "grid")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
for (name in c("summary", "paired", "grid_endpoints")) {
  rows <- do.call(rbind, lapply(result, "[[", name))
  stopifnot(nrow(rows) == 12L, !anyNA(rows))
  write.csv(rows, file.path(dest, paste0(name, ".csv")), row.names = FALSE)
}

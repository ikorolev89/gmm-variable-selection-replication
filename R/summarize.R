#!/usr/bin/env Rscript
# Pool over all five coordinates and all observations of the Monte Carlo loss.
# The three common selection rules with shrinkage are scored before and after
# refitting. The alternative tuning criterion is used only for Table B.1.
options(warn = 2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla R/summarize.R OUTPUT_DIR DRAWS")
out <- args[1]
N <- as.integer(args[2])
stopifnot(N >= 2L)
source("R/estimators.R")
dest <- file.path(out, "summary")
dir.create(dest, showWarnings = FALSE, recursive = TRUE)
feasible <- setdiff(method_names, c("oracle", "cz_elastic", "cz_post_elastic"))
stopifnot(length(feasible) == 9L)
refits <- c(post = "lasso", bridge = "pen_bridge", post_elastic = "elastic",
            cz_post_elastic = "cz_elastic")
inputs <- tools::md5sum(c("R/simulate.R", "R/estimators.R", "src/fits.cpp", "src/tied.cpp"))
save_rows <- function(rows, name) {
  write.csv(do.call(rbind, rows), file.path(dest, name), row.names = FALSE)
}

# Appendix C.3. Use the same draw in numerator and denominator. When the losses
# coincide, the sample gives no information about uncertainty away from a tie.
paired <- function(u, v) {
  ratio <- sqrt(mean(u) / mean(v))
  delta <- (u / mean(u) - v / mean(v)) / 2
  se <- sd(delta) / sqrt(N)
  different <- sum(abs(u - v) > 1e-12)
  interval <- rep(NA_real_, 2)
  share <- NA_real_
  if (different > 0 && se > 1e-14) {
    interval <- ratio * exp(c(-1, 1) * qnorm(.975) * se)
    share <- max(delta^2) / sum(delta^2)
  } else {
    se <- NA_real_
  }
  c(ratio = ratio, log_ratio_mcse = se, low = interval[1], high = interval[2],
    pct = 100 * (ratio - 1), different_draws = different, max_influence_share = share)
}

summarize_cell <- function(est, theta, cell, overlap = FALSE) {
  active <- theta != 0
  ms <- dimnames(est)[[3]]
  loss <- matrix(NA_real_, N, length(ms), dimnames = list(NULL, ms))
  stats <- list()
  for (m in ms) {
    x <- est[, , m]
    present <- x != 0
    omit <- rowSums(!present[, active]) > 0
    extra <- rowSums(present[, !active]) > 0
    exact <- !omit & !extra
    if (m %in% names(refits)) {
      stopifnot(all(present == (est[, , refits[[m]]] != 0)))
      if (any(exact)) stopifnot(max(abs(x[exact, ] - est[exact, , "oracle"])) < 1e-7)
    }
    # Apply the bound to reported coefficients only. Use the original
    # (unbounded) selected set in every selection statistic.
    error <- sweep(pmax(pmin(x, 10), -10), 2, theta)^2
    loss[, m] <- L <- rowMeans(error)
    O <- mean(rowSums(error[, active] * !present[, active])) / 5
    H <- mean(rowSums(error[, active] * present[, active])) / 5
    F <- mean(rowSums(error[, !active])) / 5
    stopifnot(abs(mean(L) - (O + H + F)) < 1e-11)
    stats[[m]] <- data.frame(method = m, draws = N, rmse = sqrt(mean(L)),
      mcse = sd(L) / (2 * sqrt(N * mean(L))), mse_omitted = O, mse_retained = H,
      mse_irrelevant = F, correct = sum(exact), exact = mean(exact),
      omission = mean(omit), extra = mean(extra), empty = mean(rowSums(present) == 0),
      full = mean(rowSums(present) == 5), capped_draws = sum(rowSums(abs(x) > 10) > 0),
      max_abs = max(abs(x)))
  }
  tab <- do.call(rbind, stats)
  leaders <- feasible[order(tab[feasible, "rmse"])]
  tab$rank <- match(ms, leaders)
  tab <- tab[c(leaders, setdiff(ms, feasible)), ]
  ab <- expand.grid(method = ms, reference = ms, stringsAsFactors = FALSE)
  ab <- ab[ab$method != ab$reference, ]
  comp <- t(vapply(seq_len(nrow(ab)), function(i) {
    paired(loss[, ab$method[i]], loss[, ab$reference[i]])
  }, numeric(7)))
  pairs <- data.frame(ab, comp)
  if (overlap) {
    tab <- tab[, c("method", "draws", "rmse", "correct", "exact", "omission", "extra",
                   "rank", "max_abs", "mse_omitted", "mse_retained", "mse_irrelevant")]
    pairs <- pairs[, c("method","reference","ratio","log_ratio_mcse","low","high")]
  }
  list(stats = data.frame(cell, tab, row.names = NULL),
       pairs = data.frame(cell, pairs, row.names = NULL))
}

rankings <- comparisons <- overlaps <- overlap_pairs <- diagnostics <- list()
for (n in c(100L, 1000L)) for (d in 1:2) {
  id <- sprintf("core_d%d_n%d", d, n)
  obj <- readRDS(file.path(out, paste0(id, ".rds")))
  stopifnot(obj$design == d, obj$n == n, identical(obj$ids, seq_len(N)),
            obj$completed == N, identical(inputs, obj$inputs), all(is.finite(obj$est)),
            identical(obj$theta, paper_theta(d)), identical(dimnames(obj$est)[[3]], method_names),
            identical(obj$initial_rng, set_stream(d, n)))
  for (tag in names(signal_scales)) {
    scale <- unname(signal_scales[tag])
    beta <- obj$theta * scale
    cell <- data.frame(design = d, T = n, multiplier = scale,
                       theta1 = beta[1], theta3 = beta[3], theta5 = beta[5])
    key <- paste(id, tag)
    result <- summarize_cell(obj$est[, , , tag], beta, cell)
    rankings[[key]] <- result$stats
    comparisons[[key]] <- result$pairs
  }
  if (n == 100L) {
    etas <- c(c100 = 0, overlap_values)
    for (tag in names(etas)) {
      cell <- data.frame(design = d, T = n, multiplier = 1, eta = unname(etas[tag]))
      key <- paste(id, tag)
      result <- summarize_cell(obj$est[, , c("oracle", feasible), tag], obj$theta, cell, TRUE)
      overlaps[[key]] <- result$stats
      overlap_pairs[[key]] <- result$pairs
    }
  }
  checks <- obj$diagnostics[, 1:5, , drop = FALSE]
  diagnostics[[id]] <- data.frame(design = d, T = n, draws = N,
    setting = dimnames(checks)[[3]], t(apply(checks, c(2, 3), max)))
}
save_rows(rankings, "rankings.csv")
save_rows(comparisons, "paired.csv")
save_rows(overlaps, "overlap.csv")
save_rows(overlap_pairs, "overlap_pairs.csv")
save_rows(diagnostics, "diagnostics.csv")
message("Summarized 16 baseline settings and 8 overlap settings (two shared baselines).")

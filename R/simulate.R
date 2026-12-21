#!/usr/bin/env Rscript
# From the package root: Rscript --vanilla R/simulate.R output/full 10000 4
# Each worker generates all draws in a design/sample-size pair in order.
# The output contains raw coefficients. Apply the bound only when scoring.

options(warn = 2)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1,
           OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
args <- commandArgs(TRUE)
if (length(args) != 3L)
  stop("Usage: Rscript --vanilla R/simulate.R OUTPUT_DIR DRAWS WORKERS")
out <- args[1]
draws <- as.integer(args[2])
workers <- as.integer(args[3])
stopifnot(nzchar(out), draws > 0L, workers > 0L, draws == as.numeric(args[2]),
          workers == as.numeric(args[3]))
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
for (pkg in c("lars", "Rcpp")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}
source("R/estimators.R")
solvers <- c("src/fits.cpp", "src/tied.cpp")
for (path in solvers) Rcpp::sourceCpp(path)
versions <- c(R = R.version.string, lars = as.character(packageVersion("lars")),
              Rcpp = as.character(packageVersion("Rcpp")), BLAS = unname(extSoftVersion()["BLAS"]))
print(versions)
inputs <- tools::md5sum(c("R/simulate.R", "R/estimators.R", solvers))
stopifnot(!anyNA(inputs))

cells <- expand.grid(design = 1:2, n = c(100L, 1000L))
simulate_cell <- function(cell) {
  d <- cells$design[cell]
  n <- cells$n[cell]
  tag <- sprintf("core_d%d_n%d", d, n)
  path <- file.path(out, paste0(tag, ".rds"))
  theta <- paper_theta(d)
  Pi <- paper_pi()
  U <- chol(paper_sigma())
  # Appendix D rotates only the two irrelevant columns. On every draw
  # all variants share Z, the error vector, and the dependent variable.
  shifts <- if (n == 100L) lapply(overlap_values, function(eta) {
    P <- Pi
    P[5, c(2, 4)] <- eta * c(2, 3)
    P[6, c(2, 4)] <- sqrt(1 - eta^2) * c(2, 3)
    P - Pi
  }) else list()
  settings <- c(names(signal_scales), names(shifts))
  base <- seq_along(signal_scales)
  est <- array(NA_real_, c(draws, 5L, length(method_names), length(settings)),
               dimnames = list(NULL, NULL, method_names, settings))
  diagnostics <- array(NA_real_, c(draws, length(diagnostic_names), length(settings)),
                       dimnames = list(NULL, diagnostic_names, settings))
  first <- set_stream(d, n)
  for (i in seq_len(draws)) {
    tryCatch({
      u <- simulate_draw(n, theta, Pi, U)
      fit <- estimate(u$y, u$Y, u$Z, theta, signal_scales)
      est[i, , , base] <- fit$est
      diagnostics[i, , base] <- fit$checks
      for (key in names(shifts)) {
        X <- u$Y + u$Z %*% shifts[[key]]
        fit <- estimate(u$y, X, u$Z, theta, 1)
        est[i, , , key] <- fit$est
        diagnostics[i, , key] <- fit$checks
      }
    }, error = function(e) {
      stop(sprintf("%s draw %d: %s", tag, i, conditionMessage(e)), call. = FALSE)
    })
    if (i %% 1000L == 0L) message(tag, "  ", i, "/", draws)
  }
  stopifnot(all(is.finite(est)), all(is.finite(diagnostics)))
  result <- list(design = d, n = n, theta = theta, est = est,
                 diagnostics = diagnostics, ids = seq_len(draws), completed = draws,
                 initial_rng = first, next_rng = .Random.seed,
                 versions = versions, inputs = inputs)
  tmp <- tempfile(pattern = tag, tmpdir = out)
  saveRDS(result, tmp, compress = FALSE)
  stopifnot(file.rename(tmp, path))
  message(tag, ": ", draws, " paired draws; maximum bridge iterations ",
          max(diagnostics[, "bridge_iterations", ]))
  TRUE
}

# On Windows use the serial implementation, since mclapply requires fork.
jobs <- seq_len(nrow(cells))
if (.Platform$OS.type == "windows" || workers == 1L) {
  result <- lapply(jobs, simulate_cell)
} else {
  result <- parallel::mclapply(jobs, simulate_cell, mc.cores = min(workers, length(jobs)),
                               mc.set.seed = FALSE, mc.preschedule = FALSE)
}
stopifnot(all(vapply(result, isTRUE, logical(1))))

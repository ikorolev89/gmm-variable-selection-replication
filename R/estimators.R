# Simulation designs and centered two-step GMM (paper, Sections 2-3).
# All matrices use observations in rows. Loading these functions alone
# does not compile the solvers or alter the random-number generator.

paper_theta <- function(design) {
  stopifnot(design %in% 1:2)
  if (design == 1L) c(.8, 0, .7, 0, .9) else c(2, 0, 1, 0, .5)
}

paper_pi <- function() rbind(diag(5), c(0, 2, 0, 3, 0))

paper_sigma <- function() {
  S <- diag(2, 6)
  S[1, -1] <- S[-1, 1] <- c(.99, .90, .80, .70, .60)
  S
}

# Each design/sample-size pair owns one stream, regardless of worker count.
set_stream <- function(design, n) {
  stopifnot(design %in% 1:2, n %in% c(100L, 1000L))
  if (n == 100L) {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(20261028L + design)
  } else {
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(20261220L)
    if (design == 2L)
      assign(".Random.seed", parallel::nextRNGStream(.Random.seed), envir = .GlobalEnv)
  }
  invisible(.Random.seed)
}

simulate_draw <- function(n, theta, Pi, chol_sigma) {
  Z <- matrix(rnorm(n * 6), n, 6)
  u <- matrix(rnorm(n * 6), n, 6) %*% chol_sigma
  Y <- Z %*% Pi + u[, 2:6]
  list(y = drop(Y %*% theta + u[, 1]), Y = Y, Z = Z)
}

# W uses unrestricted 2SLS residuals and centered moments. The resulting
# transformed loss is Q_n(b) = sum((r - x %*% b)^2).
centered_fit <- function(y, X, Z) {
  n <- nrow(Z)
  G <- crossprod(Z, X) / n
  gy <- drop(crossprod(Z, y) / n)
  W0 <- solve(crossprod(Z) / n)
  first <- solve(n * crossprod(G, W0 %*% G), drop(n * crossprod(G, W0 %*% gy)))
  g <- Z * drop(y - X %*% first)
  L <- sqrt(n) * chol(solve(crossprod(sweep(g, 2L, colMeans(g))) / n))
  list(x = L %*% G, r = drop(L %*% gy))
}

# Bit j-1 indicates inclusion of regressor j. R column 1 is the empty
# model and column 32 is the unrestricted model.
model_size <- colSums(t(as.matrix(expand.grid(rep(list(0:1), 5)))))
model_id <- function(b) 1L + as.integer(crossprod(2^(0:4), b != 0))
method_names <- c("oracle", "full", "aic", "bic", "lasso", "post",
                  "pen_bridge", "bridge", "elastic", "post_elastic",
                  "cz_elastic", "cz_post_elastic")
signal_scales <- c(c025 = .25, c050 = .5, c100 = 1, c200 = 2)
overlap_values <- c(e050 = .5, e080 = .8, e095 = .95)
tied_penalties <- c(1e-6, 1, 10)
diagnostic_names <- c("bridge_iterations", "bridge_score", "elastic_kkt",
                      "lasso_kkt", "lasso_endpoint_error", "chl_lambda", "cz_lambda")
stopifnot(model_id(paper_theta(1)) == 22L, model_id(paper_theta(2)) == 22L)

# Appendix A.3. Score the penalized fits along the whole normalized path
# including both endpoints. Return the fit in the original coefficient units.
lasso_fit <- function(x, xn, norms, v, n, full) {
  path <- lars::lars(xn, v, type = "lasso", normalize = FALSE, intercept = FALSE,
                     max.steps = 100, eps = 1e-12, use.Gram = TRUE)
  beta <- t(path$beta) / norms
  beta[abs(beta) < 1e-10] <- 0
  stopifnot(ncol(beta) < 101L, ncol(beta) == length(path$lambda) + 1L)
  residuals <- v - x %*% beta
  score <- colSums(residuals^2) + log(n) * colSums(abs(beta) > 1e-10)
  j <- which.min(score)
  b <- beta[, j]
  # Appendix C.1 checks every knot, including the unpenalized endpoint.
  threshold <- tcrossprod(norms, c(path$lambda, 0))
  corr <- crossprod(x, residuals)
  active <- beta != 0
  kkt <- max(0, abs(corr[active] - threshold[active] * sign(beta[active])),
             abs(corr[!active]) - threshold[!active])
  list(beta = b, kkt = kkt, endpoint = max(abs(beta[, ncol(beta)] - full)))
}

# Reuse the common weight and regressors across all c within one draw.
# Changing c shifts the unrestricted 2SLS estimate by (c-1)*theta, so
# neither its residuals nor W change. An overlap change requires a new W.
estimate <- function(y, X, Z, theta, scales) {
  n <- nrow(Z)
  gmm <- centered_fit(y, X, Z)
  x <- gmm$x
  V <- gmm$r + tcrossprod(drop(x %*% theta), scales - 1)
  H <- crossprod(x)
  h <- crossprod(x, V)
  full <- solve(H, h)
  norms <- sqrt(diag(H))
  xn <- sweep(x, 2L, norms, "/")
  pen <- sqrt(2 * log(5)) * n^(1/3)
  est <- array(0, c(5, length(method_names), length(scales)))
  checks <- matrix(0, length(diagnostic_names), length(scales))

  for (k in seq_along(scales)) {
    v <- V[, k]
    z <- subset_bridge(H, h[, k], full[, k], pen, 2 / pen)
    B <- z$B
    Q <- colSums((v - x %*% B)^2)
    aic <- which.min(Q + 2 * model_size)
    bic <- which.min(Q + log(n) * model_size)
    br <- z$P[, 1]
    las <- lasso_fit(x, xn, norms, v, n, full[, k])

    # Score exactly the same candidates under both criteria. For a tie
    # choose the first candidate in ascending order of the common penalty.
    en <- tied_solver(H, h[, k], tied_penalties, n, 4.5)
    b <- en[, 1:5]
    S <- abs(b) > 1e-9
    q <- colSums((v - x %*% t(b))^2)
    stopifnot(all(q > 0), all(S == (b != 0)))
    charge <- log(n) * rowSums(S)
    chl <- which.min(q + charge)
    cz <- which.min(n * log(q) + charge)
    refit <- function(j) {
      keep <- S[j, ]
      fit <- numeric(5)
      if (any(keep)) fit[keep] <- qr.coef(qr(x[, keep, drop = FALSE]), v)
      fit
    }
    est[, , k] <- cbind(B[, c(22L, 32L, aic, bic)],
                         las$beta, B[, model_id(las$beta)],
                         br, B[, model_id(br)],
                         b[chl, ], refit(chl), b[cz, ], refit(cz))
    checks[, k] <- c(z$iterations, z$gap, max(en[, 11:12]), las$kkt,
                     las$endpoint, tied_penalties[c(chl, cz)])
  }
  stopifnot(all(is.finite(est)), all(is.finite(checks)),
            max(checks[2, ]) < 1e-4, max(checks[3:5, ]) < 1e-7)
  list(est = est, checks = checks)
}

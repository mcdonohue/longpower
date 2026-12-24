# Independent cell-mean parameterization: one common baseline mean, then
# separate control and active means at each postbaseline visit. This differs
# from the visit-mean/treatment-deviation parameterization in the vignette.
baseline_cell_information <- function(S, retention) {
  K <- nrow(S)
  M <- K - 1L
  X0 <- X1 <- matrix(0, K, 1L + 2L * M)
  X0[1L, 1L] <- X1[1L, 1L] <- 1
  X0[-1L, seq.int(2L, M + 1L)] <- diag(M)
  X1[-1L, seq.int(M + 2L, 2L * M + 1L)] <- diag(M)
  probability <- -diff(c(retention, 0))
  information <- matrix(0, ncol(X0), ncol(X0))
  for (Xg in list(X0, X1)) {
    for (k in seq_len(K)) {
      if (probability[k] == 0) next
      rows <- seq_len(k)
      D <- Xg[rows, , drop = FALSE]
      information <- information + probability[k] / 2 *
        crossprod(D, solve(S[rows, rows, drop = FALSE], D))
    }
  }
  contrast <- numeric(ncol(X0))
  contrast[M + 1L] <- -1
  contrast[2L * M + 1L] <- 1
  as.numeric(crossprod(contrast, solve(information, contrast)))
}

baseline_conditional_cov <- function(S) {
  S[-1L, -1L, drop = FALSE] -
    tcrossprod(S[-1L, 1L, drop = FALSE]) / S[1L, 1L]
}

baseline_adjusted_design <- function(S, retention, delta = 0.5) {
  conditional <- baseline_conditional_cov(S)
  K <- nrow(conditional)
  power.mmrm(Ra = stats::cov2cor(conditional), ra = retention[-1L],
    sigmaa = sqrt(conditional[K, K]), delta = delta, power = 0.8)
}

test_that("baseline-adjusted MMRM matches independent joint cLDA information", {
  times <- seq(0, 1.5, 0.25)
  S <- 55 + 24 * outer(times, times) +
    0.8 * sqrt(55 * 24) * outer(times, times, "+") + diag(10, length(times))
  fixtures <- list(S, matrix(c(4, 3, 3, 9), 2))
  for (covariance in fixtures) {
    K <- nrow(covariance)
    retention <- list(complete = rep(1, K),
      early = c(1, rep(0.7, K - 1L)),
      gradual = seq(1, 0.7, length.out = K),
      late = c(rep(1, K - 1L), 0.7))
    for (r in retention) {
      adjusted <- baseline_adjusted_design(covariance, r)
      factor <- baseline_cell_information(covariance, r)
      expected <- factor * (stats::qnorm(0.975) + stats::qnorm(0.8))^2 / 0.5^2
      expect_equal(adjusted$N, expected, tolerance = 1e-9)
      expect_equal(adjusted$N, adjusted$n1 + adjusted$n2)
    }
  }
})

test_that("conditioning raw scores or change scores gives the same covariance", {
  times <- 0:3
  S <- 5 + 2 * outer(times, times) +
    0.5 * outer(times, times, "+") + diag(3, length(times))
  K <- nrow(S)
  change <- cbind(rep(-1, K - 1L), diag(K - 1L))
  change_cov <- change %*% S %*% t(change)
  baseline_cross <- change %*% S[, 1L, drop = FALSE]
  conditional_change <- change_cov - tcrossprod(baseline_cross) / S[1L, 1L]
  expect_equal(conditional_change, baseline_conditional_cov(S), tolerance = 1e-12)
})

test_that("complete-data endpoint adjustment has the ANCOVA variance factor", {
  S <- matrix(c(4, 3, 3, 9), 2)
  adjusted <- baseline_adjusted_design(S, c(1, 1))
  raw <- power.mmrm(Ra = stats::cov2cor(S), ra = c(1, 1),
    sigmaa = 3, delta = 0.5, power = 0.8)
  expect_equal(adjusted$N / raw$N, 1 - S[1, 2]^2 / (S[1, 1] * S[2, 2]))
})

test_that("baseline-only loss is counted in randomized N without double loss", {
  S <- matrix(c(4, 3, 1, 3, 9, 2, 1, 2, 6), 3)
  complete <- baseline_adjusted_design(S, c(1, 1, 1))
  early <- baseline_adjusted_design(S, c(1, 0.7, 0.7))
  expect_equal(early$N, complete$N / 0.7)
  # For one postbaseline visit with retention r, the factor is 4*sigma_cond^2/r.
  two <- matrix(c(4, 3, 3, 9), 2)
  r <- 0.7
  factor <- 4 * (9 - 3^2 / 4) / r
  expect_equal(baseline_cell_information(two, c(1, r)), factor)
  e <- effective.sd(se = sqrt(factor / 200), pilot.n = c(100, 100),
    pilot = "two.arm", count.basis = "randomized")
  projected <- power.effective.sd(e, delta = 0.5, power = 0.8)
  expect_equal(projected$N, baseline_adjusted_design(two, c(1, r))$N)
})

test_that("zero baseline cross-covariance gives no adjustment gain", {
  S <- matrix(c(4, 0, 0, 0, 9, 2, 0, 2, 6), 3)
  for (r in list(c(1, 1, 1), c(1, 0.9, 0.7))) {
    adjusted <- baseline_adjusted_design(S, r)
    raw <- power.mmrm(Ra = stats::cov2cor(S), ra = r,
      sigmaa = sqrt(S[3, 3]), delta = 0.5, power = 0.8)
    expect_equal(adjusted$N, raw$N)
  }
})

test_that("MMRM arm variances agree with an independent endpoint formula", {
  correlation <- matrix(c(1, 0.5, 0.5, 1), 2)
  retention <- c(1, 0.8)
  # For two visits phi = 1/r2 - rho^2 * (1/r2 - 1/r1).
  phi <- 1 / 0.8 - 0.5^2 * (1 / 0.8 - 1)
  expected <- (qnorm(0.975) + qnorm(0.8))^2 *
    (phi * 2^2 + 2 * phi * 3^2) / 0.5^2
  result <- power.mmrm(Ra = correlation, ra = retention, sigmaa = 2,
    sigmab = 3, lambda = 2, delta = 0.5, power = 0.8)
  expect_equal(result$n1, expected)
  expect_equal(result$n2, expected / 2)
  expect_equal(result$N, result$n1 + result$n2)
  expect_equal(result$phi1, phi)
  expect_equal(power.mmrm(N = result$N, Ra = correlation, ra = retention,
    sigmaa = 2, sigmab = 3, lambda = 2, delta = 0.5)$power, 0.8)
  expect_equal(power.mmrm(N = result$N, Ra = correlation, ra = retention,
    sigmaa = 2, sigmab = 3, lambda = 2, power = 0.8)$delta, 0.5)
  expect_equal(power.mmrm(N = result$N, Ra = correlation, ra = retention,
    sigmaa = 2, sigmab = 3, lambda = 2, delta = 0.5,
    sig.level = NULL, power = 0.8)$sig.level, 0.05)
  # No-dropout limit is the two independent endpoint means formula.
  complete <- power.mmrm(Ra = correlation, ra = c(1, 1), sigmaa = 2,
    sigmab = 3, delta = 0.5, power = 0.8)
  expect_equal(complete$n1, (qnorm(0.975) + qnorm(0.8))^2 * (4 + 9) / 0.5^2)
})

test_that("general and AR1 MMRM calculations agree", {
  for (times in list(1:4, c(0, 0.5, 2, 3))) {
    for (alternative in c("one.sided", "two.sided")) {
      result <- power.mmrm.ar1(rho = 0.6, ra = c(1, 0.9, 0.8, 0.7),
        rb = c(1, 0.95, 0.85, 0.75), sigmaa = 2, sigmab = 3,
        lambda = 2, times = times, delta = 1, power = 0.8,
        alternative = alternative)
      direct <- power.mmrm(Ra = 0.6^abs(outer(times, times, "-")),
        ra = c(1, 0.9, 0.8, 0.7), rb = c(1, 0.95, 0.85, 0.75),
        sigmaa = 2, sigmab = 3, lambda = 2, delta = 1, power = 0.8,
        alternative = alternative)
      expect_equal(result$N, direct$N)
      solved <- power.mmrm.ar1(N = result$N,
        ra = c(1, 0.9, 0.8, 0.7), rb = c(1, 0.95, 0.85, 0.75),
        sigmaa = 2, sigmab = 3, lambda = 2, times = times,
        delta = 1, power = 0.8, alternative = alternative, tol = 1e-8)
      expect_equal(solved$rho, 0.6, tolerance = 1e-6)
    }
  }
  expect_equal(power.mmrm.ar1(rho = -0.5, ra = c(1, 0.8), sigmaa = 1,
    delta = 1, power = 0.8)$phi1, 1.1875)
})

test_that("MMRM rejects invalid covariance, retention, and allocation inputs", {
  calculate <- function(...) power.mmrm(delta = 1, power = 0.8, ...)
  expect_error(calculate(Ra = diag(2), ra = c(1, 0), sigmaa = 1), "retention")
  expect_error(calculate(Ra = diag(2), ra = c(0.8, 1), sigmaa = 1), "retention")
  expect_error(calculate(Ra = diag(2), ra = c(1, NA), sigmaa = 1), "retention")
  expect_error(calculate(Ra = matrix(1, 2, 2), ra = c(1, 1), sigmaa = 1), "positive definite")
  expect_error(calculate(Ra = diag(2) * 2, ra = c(1, 1), sigmaa = 1), "correlation matrix")
  expect_error(calculate(Ra = diag(2), ra = c(1, 1), sigmaa = 1, lambda = 0), "lambda")
  expect_error(calculate(Ra = diag(2), ra = c(1, 1), sigmaa = -1), "sigmaa")
  expect_error(power.mmrm.ar1(rho = 1, ra = c(1, 1), sigmaa = 1,
    delta = 1, power = 0.8), "rho")
  expect_error(power.mmrm.ar1(rho = -0.5, ra = c(1, 1), sigmaa = 1,
    times = c(0, 0.5), delta = 1, power = 0.8), "integer time")
})

test_that("fitted mmrm covariance gives the manual endpoint calculation", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  # Deliberately fit categorical visits: no slope interpretation is needed.
  fit <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | USUBJID),
    data = mmrm::fev_data)
  covariance <- mmrm::component(fit, "varcor")
  retention <- c(1, 0.9, 0.8, 0.7)
  result <- power.mmrm(object = fit, ra = retention, delta = 2, power = 0.8)
  direct <- power.mmrm(Ra = stats::cov2cor(covariance), ra = retention,
    sigmaa = sqrt(tail(diag(covariance), 1)), delta = 2, power = 0.8)
  expect_equal(result$N, direct$N)
  expect_error(power.mmrm(object = fit, Ra = diag(4), ra = retention,
    delta = 2, power = 0.8), "either fitted")
  expect_error(power.mmrm(object = fit, group = "PBO", ra = retention,
    delta = 2, power = 0.8), "only used with grouped")
  expect_error(lmmpower(fit, t = 1:4, parameter = "AVISITVIS2",
    pct.change = 0.3, power = 0.8), "continuous time")
  # A categorical pilot can supply covariance for an explicitly specified
  # future slope alternative, but never an inferred percent slope change.
  expect_equal(lmmpower(fit, t = 1:4, delta = 1, power = 0.8)$n,
    lmmpower(t = 1:4, R = covariance, delta = 1, power = 0.8)$n)
})

test_that("grouped mmrm covariance requires explicit group selection", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  fit <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | ARMCD / USUBJID),
    data = mmrm::fev_data)
  covariance <- mmrm::component(fit, "varcor")
  retention <- c(1, 0.9, 0.8, 0.7)
  expect_error(power.mmrm(object = fit, ra = retention, delta = 2, power = 0.8),
    "specify 'group'")
  result <- power.mmrm(object = fit, group = "PBO", groupb = "TRT",
    ra = retention, delta = 2, power = 0.8)
  direct <- power.mmrm(Ra = stats::cov2cor(covariance$PBO),
    Rb = stats::cov2cor(covariance$TRT),
    sigmaa = sqrt(tail(diag(covariance$PBO), 1)),
    sigmab = sqrt(tail(diag(covariance$TRT), 1)),
    ra = retention, delta = 2, power = 0.8)
  expect_equal(result$N, direct$N)
})

test_that("continuous-time mmrm models support proportional slope effects", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  data <- mmrm::fev_data
  data$time <- as.numeric(data$AVISIT)
  fit <- mmrm::mmrm(FEV1 ~ RACE + SEX + time + us(AVISIT | USUBJID), data = data)
  covariance <- mmrm::component(fit, "varcor")
  beta <- unname(stats::coef(fit)["time"])
  for (method in c("diggle", "liuliang")) {
    result <- lmmpower(fit, parameter = "time", t = 1:4,
      pct.change = 0.3, power = 0.8, method = method)
    direct <- lmmpower(t = 1:4, R = covariance, delta = 0.3 * beta,
      power = 0.8, method = method)
    expect_equal(result$n, direct$n)
    expect_length(result$n.CI, 2L)
    expect_equal(lmmpower(fit, parameter = "time", t = 1:4,
      pct.change = 0.3, n = result$n[1], method = method)$power, 0.8)
  }
  expect_error(lmmpower(fit, t = 1:3, delta = 1, power = 0.8), "every fitted visit")
  expect_error(lmmpower(fit, t = 1:4, delta = 1, power = 0.8,
    p = c(0, 0, 0, 1)), "not supported")
  expect_error(lmmpower(fit, t = 1:4, delta = 1, power = 0.8,
    method = "hu"), "arg")
})

test_that("structured mmrm covariance and separate fits are supported", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  fit_a <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + cs(AVISIT | USUBJID),
    data = mmrm::fev_data)
  fit_b <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + ar1(AVISIT | USUBJID),
    data = mmrm::fev_data)
  covariance_a <- mmrm::component(fit_a, "varcor")
  covariance_b <- mmrm::component(fit_b, "varcor")
  retention <- c(1, 0.9, 0.8, 0.7)
  result <- power.mmrm(object = fit_a, objectb = fit_b, ra = retention,
    delta = 2, power = 0.8)
  manual <- power.mmrm(Ra = stats::cov2cor(covariance_a),
    Rb = stats::cov2cor(covariance_b),
    sigmaa = sqrt(tail(diag(covariance_a), 1)),
    sigmab = sqrt(tail(diag(covariance_b), 1)), ra = retention,
    delta = 2, power = 0.8)
  expect_equal(result$N, manual$N)
})

test_that("named scalar inputs do not label MMRM design results", {
  calculate <- function(sigma, N = NULL, power = 0.8) {
    power.mmrm(N = N, Ra = diag(2), ra = c(1, 0.8), sigmaa = sigma,
      delta = 0.5, power = power)
  }
  named <- calculate(c(VIS2 = 2))
  plain <- calculate(2)
  expect_identical(named$N, plain$N)
  expect_identical(named$n1, plain$n1)
  expect_identical(named$n2, plain$n2)
  expect_identical(named$power, plain$power)
  fixed <- calculate(c(VIS2 = 2), N = c(total = 100), power = NULL)
  fixed_plain <- calculate(2, N = 100, power = NULL)
  expect_identical(fixed$N, fixed_plain$N)
  expect_identical(fixed$power, fixed_plain$power)
})

test_that("mmrm slope checks flag inconsistent time columns and spatial fits", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  data <- mmrm::fev_data
  data$time <- as.numeric(data$AVISIT)
  fit <- mmrm::mmrm(FEV1 ~ WEIGHT + time + us(AVISIT | USUBJID), data = data)
  expect_silent(lmmpower(fit, parameter = "time", t = 1:4,
    pct.change = 0.3, power = 0.8))
  # A shifted origin is allowed because it does not change the slope.
  expect_silent(lmmpower(fit, parameter = "time", t = 0:3,
    pct.change = 0.3, power = 0.8))
  expect_warning(lmmpower(fit, parameter = "time", t = c(0, 3, 6, 9),
    pct.change = 0.3, power = 0.8), "same units")
  # A numeric baseline covariate is not a time slope.
  expect_warning(lmmpower(fit, parameter = "WEIGHT", t = 1:4,
    pct.change = 0.3, power = 0.8), "same units")
  spatial <- mmrm::mmrm(FEV1 ~ time + sp_exp(time | USUBJID), data = data)
  expect_error(power.mmrm(object = spatial, ra = c(1, 0.9, 0.8, 0.7),
    delta = 2, power = 0.8), "spatial")
})

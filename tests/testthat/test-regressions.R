test_that("effect uncertainty has two ordered bounds and includes zero", {
  for (method in c("diggle", "liuliang", "edland", "hu")) {
    args <- list(t = 0:3, sig2.i = 2, sig2.s = 1, sig2.e = 2,
                 cov.s.i = 0.5, p = c(0, 0, 0, 1), method = method)
    calculate <- function(...) do.call(lmmpower, c(list(...), args))
    result <- calculate(delta = 1, delta.CI = c(0.5, 1.5), power = 0.8)
    expected <- sort(c(calculate(delta = 0.5, power = 0.8)$n[1],
                       calculate(delta = 1.5, power = 0.8)$n[1]))
    expect_equal(result$n.CI, expected)
    expect_length(result$n.CI, 2L)
    for (interval in list(c(-1, 2), c(2, -1), c(0, 2))) {
      result <- calculate(delta = 1, delta.CI = interval, power = 0.8)
      expect_equal(result$n.CI[1], calculate(delta = 2, power = 0.8)$n[1])
      expect_identical(result$n.CI[2], Inf)
      result <- calculate(n = 100, delta = 1, delta.CI = interval)
      expect_equal(result$power.CI[1], 0.025)
      expect_equal(result$power.CI[2], calculate(n = 100, delta = 2)$power)
    }
    negative <- calculate(n = 100, beta = -2, beta.CI = c(-3, -1), pct.change = 0.3)
    expect_equal(negative$delta.CI, c(-0.9, -0.3))
    expect_true(negative$power.CI[1] <= negative$power)
    expect_true(negative$power.CI[2] >= negative$power)
    zero <- calculate(n = 100, beta = 0, beta.CI = c(-1, 1), pct.change = 0.3)
    expect_equal(zero$delta.CI, c(-0.3, 0.3))
    expect_equal(zero$power, 0.025)
    # A detectable effect is determined by the design, not pilot slope uncertainty.
    detectable <- calculate(n = 100, power = 0.8, beta = 2, beta.CI = c(1, 3))
    expect_null(detectable$delta.CI)
    expect_null(detectable$n.CI)
  }
})

test_that("CI validation and explicit intervals are respected", {
  args <- list(n = 100, delta = 1, t = 0:3, R = diag(4))
  expect_error(do.call(lmmpower, c(args, list(delta.CI = 1))), "two finite")
  expect_error(do.call(lmmpower, c(args, list(delta.CI = c(NA, 1)))), "two finite")
  result <- do.call(lmmpower, c(args, list(delta.CI = c(2, 0.5), beta.CI = c(1, 3))))
  expect_equal(result$delta.CI, c(0.5, 2))
  expect_null(result$n.CI)
  expect_length(result$power.CI, 2L)
  for (method in c("diggle", "liuliang")) {
    expect_warning(result <- lmmpower(n = 10, delta = 1, delta.CI = c(-1, 2),
      t = 0:3, R = diag(4), power = 0.8, sig.level = NULL, method = method),
      "unattainable")
    expect_true(anyNA(result$sig.level.CI))
  }
})

test_that("normal approximation inversion is stable at tiny and large effects", {
  for (method in c("diggle", "liuliang")) {
    for (alternative in c("one.sided", "two.sided")) {
      calculate <- function(...) lmmpower(t = 0:3, R = diag(4),
        method = method, alternative = alternative, ...)
      expect_equal(calculate(n = 100, delta = 0)$power,
                   if (alternative == "two.sided") 0.025 else 0.05)
      expect_true(is.finite(calculate(n = 100, delta = 1e-10)$power))
      expect_equal(calculate(n = 100, delta = 100)$power, 1)
      design <- calculate(delta = 0.5, power = 0.8)
      expect_equal(calculate(n = design$n[1], delta = 0.5)$power, 0.8)
      expect_equal(calculate(n = design$n[1], delta = 0.5,
                             power = 0.8, sig.level = NULL)$sig.level, 0.05)
      expect_equal(calculate(n = design$n[1], power = 0.8)$delta, 0.5)
    }
  }
})

test_that("Edland wrapper forwards covariance and dropout probabilities", {
  result <- lmmpower(delta = 0.5, t = 0:3, sig2.i = 2, sig2.s = 1,
    sig2.e = 2, cov.s.i = 0.8, p = c(0.2, 0.1, 0.1, 0.6),
    power = 0.8, method = "edland")
  direct <- edland.linear.power(delta = 0.5, t = 0:3, sig2.int = 2,
    sig2.s = 1, sig2.e = 2, sig.b0b1 = 0.8,
    p = c(0.2, 0.1, 0.1, 0.6), power = 0.8)
  expect_equal(result$n, direct$n)
  expect_equal(result$sig.b0b1, 0.8)
  expect_equal(result$p, c(0.2, 0.1, 0.1, 0.6))
})

# Compute GLS information directly, independently of the package functions.
pilot_information <- function(times, probability, intercept, slope, covariance, error) {
  V <- intercept + outer(times, times) * slope +
    outer(times, times, "+") * covariance + diag(error, length(times))
  information <- matrix(0, length(times), length(times))
  for (j in seq_along(times)) {
    k <- seq_len(j)
    information[k, k] <- information[k, k, drop = FALSE] +
      probability[j] * solve(V[k, k, drop = FALSE])
  }
  information
}

test_that("CPRM uses both arms' variances and baseline-only information", {
  times <- c(0, 0.5, 1, 1.5)
  p <- c(0.2, 0.1, 0.1, 0.6)
  p2 <- c(0.1, 0.1, 0.2, 0.6)
  information1 <- pilot_information(times, p, 3, 2, 0.5, 1)
  information2 <- pilot_information(times, p2, 4, 5, 0.7, 2)
  contrast <- c(-1, 0, 0, 1)
  variance <- as.numeric(t(contrast) %*% solve(information1) %*% contrast +
    2 * t(contrast) %*% solve(information2) %*% contrast)
  expected <- (qnorm(0.975) + qnorm(0.8))^2 * variance / 0.5^2
  result <- cprm.power(delta = 0.5, power = 0.8, t = times, lambda = 2,
    sig2.int = 3, sig2.s = 2, sig.b0b1 = 0.5, sig2.e = 1,
    sig2.int_2 = 4, sig2.s_2 = 5, sig.b0b1_2 = 0.7, sig2.e_2 = 2,
    p = p, p_2 = p2)
  expect_equal(result$n, c(expected, expected / 2))
  expect_equal(result$N, 1.5 * expected)
  X <- cbind(1, times)
  slope.variance <- solve(t(X) %*% information1 %*% X)[2, 2]
  edland <- edland.linear.power(delta = 0.5, power = 0.8, t = times,
    sig2.int = 3, sig2.s = 2, sig.b0b1 = 0.5, sig2.e = 1, p = p)
  expect_equal(edland$n[1], 2 * (qnorm(0.975) + qnorm(0.8))^2 * slope.variance / 0.5^2)
})

test_that("Hu rejects malformed dropout and negative variances", {
  expect_error(hu.mackey.thomas.linear.power(delta = 1, power = 0.8,
    t = 0:1, p = c(0.3, 0.3), sig2.e = 1, cor.s.i = 0), "summing to 1")
  expect_error(hu.mackey.thomas.linear.power(delta = 1, power = 0.8,
    t = 0:1, p = c(0, 1), sig2.i = -1, sig2.e = 1, cor.s.i = 0), "variances")
})

test_that("GEE accepts an explicit delta and print returns its input", {
  skip_if_not_installed("gee")
  data <- lme4::sleepstudy
  invisible(capture.output(fit <- gee::gee(Reaction ~ Days, id = Subject,
    data = data, corstr = "exchangeable")))
  result <- lmmpower(fit, n = 100, delta = 3, t = 0:9)
  direct <- lmmpower(n = 100, delta = 3, t = 0:9,
    R = fit$working.correlation * fit$scale)
  expect_equal(result$power, direct$power)
  invisible(capture.output(printed <- print(result)))
  expect_identical(printed, result)
})

test_that("Liu-Liang allocation preserves group-1 input n", {
  result <- lmmpower(n = 100, delta = 0.5, t = 0:3, R = diag(4),
    method = "liuliang", Pi = c(0.25, 0.75))
  expect_equal(result$n, c(100, 300))
  expect_equal(result$N, 400)
  expect_error(lmmpower(n = 100, delta = 0.5, t = 0:3, R = diag(4),
    p = c(0.1, 0, 0, 0.9)), "dropout")
})

test_that("unsupported fitted random-effect and residual models are rejected", {
  fit <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
    data = lme4::cbpp, family = stats::binomial())
  expect_error(lmmpower(fit, t = 0:3, delta = 0.5, power = 0.8), "Gaussian linear")
  fit <- nlme::lme(Reaction ~ Days, random = ~1 | Subject,
    correlation = nlme::corAR1(form = ~Days | Subject), data = lme4::sleepstudy)
  expect_error(lmmpower(fit, t = 0:9, delta = 3, power = 0.8), "residuals")
})

test_that("Liu-Liang scalar correlation uses rows of matrix covariates", {
  times <- 0:3
  u <- list(cbind(times, times^2), matrix(0, 4, 2))
  v <- list(cbind(1, 1, times, times^2), cbind(1, 0, times, times^2))
  correlation <- matrix(0.2, 4, 4)
  diag(correlation) <- 1
  scalar <- liu.liang.linear.power(delta = c(0.2, 0.1), u = u, v = v,
    R = 0.2, power = 0.8)
  explicit <- liu.liang.linear.power(delta = c(0.2, 0.1), u = u, v = v,
    R = correlation, power = 0.8)
  expect_equal(scalar$N, explicit$N)
})

test_that("Hu requires explicit normalization of rounded probabilities", {
  rounded <- c(.0397, .0381, .0366, .0351, .2740, .2535, .2343, .0886)
  calculate <- function(p) hu.mackey.thomas.linear.power(
    n = 184, delta = 0.33, t = seq(0, 3.5, 0.5),
    cor.s.i = 0.07, sig2.i = 0.54, sig2.s = 1.01, sig2.e = 0.81,
    p = p, alternative = "one.sided")
  expect_equal(sum(rounded), 0.9999)
  expect_error(calculate(rounded), "probabilities summing to 1")
  result <- calculate(rounded / sum(rounded))
  expect_true(is.finite(result$power))
  expect_true(result$power >= 0 && result$power <= 1)
})

test_that("Edland wrapper works without intercept terms under complete follow-up", {
  times <- 0:3
  # Complete follow-up: slope variance is sig2.s + sig2.e / sum((t - mean(t))^2).
  slope.variance <- 1 + 2 / sum((times - mean(times))^2)
  expected <- 2 * (qnorm(0.975) + qnorm(0.8))^2 * slope.variance / 0.5^2
  result <- lmmpower(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
    power = 0.8, method = "edland")
  expect_equal(result$n[1], expected)
  # Intercept terms are irrelevant here, so omitting them equals any value.
  expect_equal(cprm.power(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
    power = 0.8)$n[1],
    cprm.power(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
      sig2.int = 5, sig.b0b1 = 0.4, power = 0.8)$n[1])
  expect_equal(edland.linear.power(delta = 0.5, t = times, sig2.s = 1,
    sig2.e = 2, power = 0.8)$n[1], expected)
  # With dropout, omitted intercept terms are an error, not an implicit zero.
  for (calculate in list(edland.linear.power, cprm.power)) {
    expect_error(calculate(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
      p = c(0.1, 0, 0, 0.9), power = 0.8), "sig2.int and sig.b0b1")
    expect_error(calculate(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
      sig2.int = 1, p_2 = c(0, 0.2, 0, 0.8), power = 0.8), "sig2.int and sig.b0b1")
  }
  expect_error(lmmpower(delta = 0.5, t = times, sig2.s = 1, sig2.e = 2,
    p = c(0.1, 0, 0, 0.9), power = 0.8, method = "edland"), "sig2.int")
})

test_that("Edland and CPRM inversions reject unattainable or invalid targets", {
  for (calculate in list(edland.linear.power, cprm.power)) {
    args <- list(t = 0:3, sig2.s = 1, sig2.e = 1)
    # Power below the zero-effect power (sig.level / 2) has no solution.
    expect_error(do.call(calculate, c(args, list(delta = 1, power = 0.01))),
      "zero-effect power")
    expect_error(do.call(calculate, c(args, list(n = 10, power = 0.01))),
      "zero-effect power")
    expect_error(do.call(calculate, c(args, list(delta = 1, power = 1.5))), "power")
    design <- do.call(calculate, c(args, list(delta = -1, power = 0.8, lambda = 2)))
    expect_equal(do.call(calculate, c(args, list(n = design$n[1], delta = 1,
      lambda = 2)))$power, 0.8)
    expect_equal(do.call(calculate, c(args, list(n = design$n[1], power = 0.8,
      lambda = 2)))$delta, 1)
  }
})

test_that("Hu agrees with direct GLS information for a common-baseline model", {
  times <- seq(0, 3.5, 0.5)
  p <- c(.0397, .0381, .0366, .0351, .2740, .2535, .2343, .0886)
  p <- p / sum(p)
  covariance <- 0.07 * sqrt(0.54 * 1.01)
  V <- 0.54 + outer(times, times) * 1.01 + outer(times, times, "+") * covariance +
    diag(0.81, length(times))
  for (lambda in c(1, 2)) {
    share <- c(lambda, 1) / (1 + lambda)
    information <- matrix(0, 3, 3)
    # Columns: common intercept, control slope, treatment slope difference.
    for (arm in 1:2) for (k in which(p > 0)) {
      X <- cbind(1, times, (arm == 1) * times)[seq_len(k), , drop = FALSE]
      information <- information + share[arm] * p[k] *
        t(X) %*% solve(V[seq_len(k), seq_len(k), drop = FALSE]) %*% X
    }
    expected <- solve(information)[3, 3] * (qnorm(0.95) + qnorm(0.8))^2 / 0.33^2
    result <- hu.mackey.thomas.linear.power(delta = 0.33, power = 0.8, t = times,
      lambda = lambda, sig2.i = 0.54, sig2.s = 1.01, sig2.e = 0.81,
      cor.s.i = 0.07, p = p, alternative = "one.sided")
    expect_equal(result$N, expected)
    expect_equal(result$n, expected * share)
  }
})

test_that("time and outcome rescaling and arm swapping leave designs unchanged", {
  times <- c(0, 0.5, 1.5, 3)
  base <- lmmpower(delta = 0.5, t = times, sig2.i = 2, sig2.s = 1,
    sig2.e = 1, cov.s.i = 0.3, power = 0.8)
  # Months instead of years: slope and its variance components rescale.
  months <- lmmpower(delta = 0.5 / 12, t = 12 * times, sig2.i = 2,
    sig2.s = 1 / 144, sig2.e = 1, cov.s.i = 0.3 / 12, power = 0.8)
  expect_equal(months$n, base$n)
  # Outcome in units ten times smaller.
  scaled <- lmmpower(delta = 5, t = times, sig2.i = 200, sig2.s = 100,
    sig2.e = 100, cov.s.i = 30, power = 0.8)
  expect_equal(scaled$n, base$n)
  R <- matrix(0.4, 3, 3) + diag(0.6, 3)
  ab <- power.mmrm(Ra = R, ra = c(1, 0.9, 0.7), sigmaa = 2,
    Rb = diag(3), rb = c(1, 0.8, 0.6), sigmab = 3, lambda = 2,
    delta = 1, power = 0.8)
  ba <- power.mmrm(Ra = diag(3), ra = c(1, 0.8, 0.6), sigmaa = 3,
    Rb = R, rb = c(1, 0.9, 0.7), sigmab = 2, lambda = 1 / 2,
    delta = 1, power = 0.8)
  expect_equal(ba$N, ab$N)
  expect_equal(c(ba$n1, ba$n2), c(ab$n2, ab$n1))
})

test_that("unsupported objects and unbracketed AR(1) targets give clear errors", {
  fit <- stats::lm(Reaction ~ Days, data = lme4::sleepstudy)
  expect_error(lmmpower(fit, delta = 1, t = 0:9, power = 0.8), "no method")
  expect_error(power.mmrm.ar1(N = 10, ra = c(1, 0.8), sigmaa = 1, delta = 1,
    power = 0.8), "no AR\\(1\\) correlation")
})

test_that("lmer fits with uncorrelated random effects are accepted", {
  data <- lme4::sleepstudy
  fit <- lme4::lmer(Reaction ~ Days + (Days || Subject), data)
  v <- as.data.frame(lme4::VarCorr(fit))$vcov
  expected <- lmmpower(beta = lme4::fixef(fit)[["Days"]], pct.change = 0.3,
    t = 0:9, sig2.i = v[1], sig2.s = v[2], sig2.e = v[3], power = 0.8)
  expect_equal(lmmpower(fit, pct.change = 0.3, t = 0:9, power = 0.8)$n,
               expected$n)
  # the order of the two terms does not matter
  swapped <- lme4::lmer(Reaction ~ Days + (0 + Days | Subject) + (1 | Subject),
                        data)
  expect_equal(lmmpower(swapped, pct.change = 0.3, t = 0:9, power = 0.8)$n,
               expected$n, tolerance = 1e-5)
})

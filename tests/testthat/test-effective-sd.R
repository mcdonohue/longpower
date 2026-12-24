z80 <- qnorm(0.975) + qnorm(0.8)
# Independent normal power for a difference with variance v (dominant tail).
normal_power <- function(delta, v, alpha = 0.05) pnorm(abs(delta) / sqrt(v) - qnorm(1 - alpha / 2))

test_that("placebo and two-arm normalizations give the documented identities", {
  e0 <- effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo", count.basis = "analyzed")
  e2 <- effective.sd(se = sqrt(2) * 0.2, pilot.n = c(100, 100), pilot = "two.arm",
    count.basis = "analyzed")
  expect_equal(e0$sd, 2)
  expect_equal(e2$sd, 2)
  expect_equal(e0$variance.factor, 4)    # a0 = m0 se^2, per participant
  expect_equal(e2$variance.factor, 16)   # A0 = N0 se^2, per total sample
  expect_equal(power.effective.sd(e0, n = 100, delta = 0.5)$power,
               power.effective.sd(e2, n = 100, delta = 0.5)$power)
  unequal <- effective.sd(se = 2 * sqrt(1 / 60 + 1 / 40), pilot.n = c(60, 40),
    pilot = "two.arm", count.basis = "randomized")
  expect_equal(unequal$sd, 2)
  expect_equal(unequal$allocation, 1.5)
  expect_equal(power.effective.sd(unequal, n = 150, delta = 0.5)$n, c(150, 100))
  expect_error(power.effective.sd(unequal, n = 150, delta = 0.5, lambda = 1),
    "pilot allocation")
})

test_that("normal power matches direct calculations and the published oracle", {
  e0 <- effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo", count.basis = "analyzed")
  design <- power.effective.sd(e0, delta = 0.5, power = 0.8)
  expect_equal(design$N, 502.328302998, tolerance = 1e-10)
  expect_equal(design$n, rep(251.164151499, 2), tolerance = 1e-10)
  # Two independent means with SD 2: Var = 4 (1/n1 + 1/n2).
  for (lambda in c(1, 2, 0.5)) {
    n1 <- 120; n2 <- n1 / lambda
    result <- power.effective.sd(e0, n = n1, delta = 0.4, lambda = lambda)
    expect_equal(result$power, normal_power(0.4, 4 * (1 / n1 + 1 / n2)))
    expect_equal(result$N, n1 + n2)
    expect_equal(result$se, sqrt(4 * (1 / n1 + 1 / n2)))
  }
  one <- power.effective.sd(e0, n = 100, delta = -0.4, alternative = "one.sided")
  expect_equal(one$power, pnorm(0.4 / sqrt(0.08) - qnorm(0.95)))
  expect_equal(one$delta, -0.4)
  expect_equal(power.effective.sd(e0, n = 100, delta = 0)$power, 0.025)
  expect_identical(power.effective.sd(e0, delta = 0, power = 0.8)$N, Inf)
  expect_error(power.effective.sd(e0, delta = 0.5, power = 0.01), "zero-effect power")
  expect_error(power.effective.sd(e0, n = 1, delta = 0.1, power = 0.99,
    sig.level = NULL), "unattainable")
})

test_that("inverse, scaling, arm-swap, and allocation properties hold", {
  e0 <- effective.sd(se = 0.3, pilot.n = 80, pilot = "placebo", count.basis = "randomized")
  for (alternative in c("two.sided", "one.sided")) {
    design <- power.effective.sd(e0, delta = 0.5, power = 0.85, lambda = 2,
      alternative = alternative)
    n1 <- design$n[1]
    expect_equal(power.effective.sd(e0, n = n1, delta = 0.5, lambda = 2,
      alternative = alternative)$power, 0.85)
    expect_equal(power.effective.sd(e0, n = n1, power = 0.85, lambda = 2,
      alternative = alternative)$delta, 0.5)
    expect_equal(power.effective.sd(e0, n = n1, delta = 0.5, power = 0.85,
      sig.level = NULL, lambda = 2, alternative = alternative)$sig.level, 0.05)
  }
  powers <- vapply(c(20, 50, 100, 200), function(n)
    power.effective.sd(e0, n = n, delta = 0.5)$power, numeric(1))
  expect_true(all(diff(powers) > 0))
  # Outcome units: SE and effect both times 10.
  e10 <- effective.sd(se = 3, pilot.n = 80, pilot = "placebo", count.basis = "randomized")
  expect_equal(power.effective.sd(e10, n = 60, delta = 5)$power,
               power.effective.sd(e0, n = 60, delta = 0.5)$power)
  # Changing a placebo pilot's allocation follows a0 (1/n1 + 1/n2).
  a0 <- 80 * 0.3^2
  expect_equal(power.effective.sd(e0, n = 90, delta = 0.5, lambda = 3)$power,
               normal_power(0.5, a0 * (1 / 90 + 1 / 30)))
  # Two-arm arm swapping: reversing the pilot arms and lambda swaps the arms.
  ab <- effective.sd(se = 0.25, pilot.n = c(60, 40), pilot = "two.arm", count.basis = "analyzed")
  ba <- effective.sd(se = 0.25, pilot.n = c(40, 60), pilot = "two.arm", count.basis = "analyzed")
  d_ab <- power.effective.sd(ab, delta = 0.4, power = 0.8)
  d_ba <- power.effective.sd(ba, delta = 0.4, power = 0.8)
  expect_equal(d_ab$N, d_ba$N)
  expect_equal(d_ab$n, rev(d_ba$n))
  # Two-arm projection: SE_N = se * sqrt(N0 / N).
  expect_equal(power.effective.sd(ab, n = 120, delta = 0.4)$se, 0.25 * sqrt(100 / 200))
})

test_that("raw inputs are validated and names are dropped", {
  build <- function(...) effective.sd(...)
  base <- list(se = 0.2, pilot.n = 100, pilot = "placebo", count.basis = "analyzed")
  for (bad in list(0, -1, NA, Inf, c(0.1, 0.2), "a"))
    expect_error(do.call(build, modifyList(base, list(se = bad))), "'se'")
  for (bad in list(0, 10.5, c(10, 10), NA))
    expect_error(do.call(build, modifyList(base, list(pilot.n = bad))), "pilot.n")
  expect_error(do.call(build, modifyList(base, list(pilot = "two.arm"))), "pilot.n")
  expect_error(effective.sd(se = 0.2, pilot.n = 100, count.basis = "analyzed"), "'pilot'")
  expect_error(effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo"), "count.basis")
  expect_error(effective.sd(0.2, pilot.n = 100, pilot = "placebo",
    count.basis = "analyzed"), "by name")
  named <- effective.sd(se = c(VIS4 = 0.2), pilot.n = c(n = 100), pilot = "placebo",
    count.basis = "analyzed")
  expect_null(names(named$se))
  expect_null(names(power.effective.sd(named, n = c(n = 100), delta = 0.5)$power))
  expect_identical(power.effective.sd(named, n = 100, delta = 0.5)$power,
    power.effective.sd(do.call(build, base), n = 100, delta = 0.5)$power)
  e <- do.call(build, base)
  expect_error(power.effective.sd(e, n = 100, delta = 0.5, power = 0.8), "exactly one")
  expect_error(power.effective.sd(list(), n = 100, delta = 0.5), "effective.sd")
  expect_error(power.effective.sd(e, n = 100, delta = 0.5, lambda = 0), "lambda")
  # No retention argument exists, so an attrited pilot SE cannot be deflated twice.
  expect_error(power.effective.sd(e, n = 100, delta = 0.5, ra = c(1, 0.8)), "unused argument")
  output <- capture.output(printed <- print(e))
  expect_identical(printed, e)
  expect_true(any(grepl("any future allocation", output)))
})

test_that("lm and glm contrasts match public model output", {
  data <- subset(PlantGrowth, group %in% c("ctrl", "trt2"))
  fit <- lm(weight ~ group, data = data)
  e <- effective.sd(fit, parameter = "grouptrt2", pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed")
  expect_equal(e$se, coef(summary(fit))["grouptrt2", "Std. Error"])
  expect_equal(e$estimate, unname(coef(fit)["grouptrt2"]))
  expect_equal(e$sd, e$se / sqrt(2 / 10))
  doubled <- effective.sd(fit, contrast = c(grouptrt2 = 2), pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed")
  expect_equal(doubled$se, 2 * e$se)
  expect_equal(power.effective.sd(doubled, n = 30, delta = 1)$power,
               power.effective.sd(e, n = 30, delta = 0.5)$power)
  gfit <- glm(weight ~ group, data = data)
  expect_equal(effective.sd(gfit, parameter = "grouptrt2", pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed")$se, e$se)
  bfit <- glm(cbind(ncases, ncontrols) ~ agegp, data = esoph, family = binomial())
  expect_error(effective.sd(bfit, parameter = "agegp.L", pilot.n = 88,
    pilot = "placebo", count.basis = "analyzed"), "Gaussian identity")
  expect_error(effective.sd(fit, parameter = "grouptrt1", pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed"), "not among")
  expect_error(effective.sd(fit, contrast = c(1, 1), pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed"), "names")
  expect_error(effective.sd(fit, parameter = "grouptrt2", contrast = c(grouptrt2 = 1),
    pilot.n = c(10, 10), pilot = "two.arm", count.basis = "analyzed"), "only one")
  expect_error(effective.sd(fit, parameter = "grouptrt2", pilot.n = c(10, 9),
    pilot = "two.arm", count.basis = "analyzed"), "must equal")
  # Rank deficiency: an aliased coefficient is not estimable.
  data$copy <- as.numeric(data$group == "trt2")
  aliased <- lm(weight ~ group + copy, data = data)
  expect_error(effective.sd(aliased, parameter = "copy", pilot.n = c(10, 10),
    pilot = "two.arm", count.basis = "analyzed"), "aliased")
})

test_that("mixed-model and GEE slopes match public model output", {
  fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
  e <- effective.sd(fit, parameter = "Days", pilot.n = 18, pilot = "placebo",
    count.basis = "analyzed", units = "ms/day")
  expect_equal(e$se, coef(summary(fit))["Days", "Std. Error"])
  expect_equal(e$sd, sqrt(18) * e$se)
  expect_error(effective.sd(fit, parameter = "Days", pilot.n = 180, pilot = "placebo",
    count.basis = "analyzed"), "observation rows")
  expect_error(effective.sd(fit, parameter = "Days", pilot.n = 17, pilot = "placebo",
    count.basis = "randomized"), "smaller")
  expect_silent(effective.sd(fit, parameter = "Days", pilot.n = 20, pilot = "placebo",
    count.basis = "randomized"))
  glmm <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
    data = lme4::cbpp, family = binomial())
  expect_error(effective.sd(glmm, parameter = "period2", pilot.n = 15,
    pilot = "placebo", count.basis = "analyzed"), "Gaussian linear")
  lfit <- nlme::lme(Reaction ~ Days, random = ~ Days | Subject, data = lme4::sleepstudy)
  expect_equal(effective.sd(lfit, parameter = "Days", pilot.n = 18, pilot = "placebo",
    count.basis = "analyzed")$se, summary(lfit)$tTable["Days", "Std.Error"])
  skip_if_not_installed("gee")
  invisible(capture.output(gfit <- gee::gee(Reaction ~ Days, id = Subject,
    data = lme4::sleepstudy, corstr = "exchangeable")))
  table <- summary(gfit)$coefficients
  expect_equal(effective.sd(gfit, parameter = "Days", pilot.n = 18, pilot = "placebo",
    count.basis = "analyzed")$se, table["Days", "Robust S.E."])
  expect_equal(effective.sd(gfit, parameter = "Days", pilot.n = 18, pilot = "placebo",
    count.basis = "analyzed", vcov = "naive")$se, table["Days", "Naive S.E."])
})

test_that("mmrm final-visit contrasts include main-effect and interaction covariance", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  data <- mmrm::fev_data   # includes missing visits and covariates
  fit <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | USUBJID), data = data)
  contrast <- c(ARMCDTRT = 1, "ARMCDTRT:AVISITVIS4" = 1)
  arms <- table(unique(data[, c("USUBJID", "ARMCD")])$ARMCD)
  n <- as.numeric(arms[c("TRT", "PBO")])
  e <- effective.sd(fit, contrast = contrast, pilot.n = n, pilot = "two.arm",
    count.basis = "randomized")
  full <- setNames(numeric(length(coef(fit))), names(coef(fit)))
  full[names(contrast)] <- contrast
  expect_equal(e$se, mmrm::df_1d(fit, full)$se)
  expect_equal(e$estimate, mmrm::df_1d(fit, full)$est)
  interaction <- effective.sd(fit, parameter = "ARMCDTRT:AVISITVIS4", pilot.n = n,
    pilot = "two.arm", count.basis = "randomized")
  expect_false(isTRUE(all.equal(interaction$se, e$se)))
  grouped <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT +
    us(AVISIT | ARMCD / USUBJID), data = data)
  full_grouped <- setNames(numeric(length(coef(grouped))), names(coef(grouped)))
  full_grouped[names(contrast)] <- contrast
  expect_equal(effective.sd(grouped, contrast = contrast, pilot.n = n,
    pilot = "two.arm", count.basis = "randomized")$se,
    mmrm::df_1d(grouped, full_grouped)$se)
  kr <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | USUBJID),
    data = data, method = "Kenward-Roger")
  expect_error(effective.sd(kr, contrast = contrast, pilot.n = n, pilot = "two.arm",
    count.basis = "randomized"), "Kenward-Roger")
  adjusted <- effective.sd(kr, contrast = contrast, pilot.n = n, pilot = "two.arm",
    count.basis = "randomized", allow.adjusted = TRUE)
  expect_true(adjusted$adjusted)
  expect_match(adjusted$covariance, "heuristic")
  expect_error(effective.sd(fit, contrast = contrast, pilot.n = 2 * n,
    pilot = "two.arm", count.basis = "analyzed"), "must equal")
})

test_that("retention converts to last-visit probabilities", {
  expect_equal(retention.to.pattern(c(1, 0.9, 0.8, 0.7)), c(0.1, 0.1, 0.1, 0.7))
  expect_equal(retention.to.pattern(c(1, 1, 1)), c(0, 0, 1))
  post <- retention.to.pattern(c(0.9, 0.8))
  expect_equal(as.numeric(post), c(0.1, 0.8))
  expect_equal(attr(post, "unobserved"), 0.1)
  expect_error(retention.to.pattern(c(0.8, 0.9)), "nonincreasing")
  expect_error(retention.to.pattern(c(1, 0)), "positive")
})

test_that("native and naive attrition adjustments match independent references", {
  # Two-visit endpoint benchmark: phi = 1/r - rho^2 (1/r - 1) versus 1/r.
  r <- 0.8; rho <- 0.5
  R <- matrix(c(1, rho, rho, 1), 2)
  native <- power.mmrm(Ra = R, ra = c(1, r), sigmaa = 1, delta = 0.5, power = 0.8)
  complete <- power.mmrm(Ra = R, ra = c(1, 1), sigmaa = 1, delta = 0.5, power = 0.8)
  expect_equal(native$phi1, 1.1875)
  # Naive deflation: complete-data requirement divided by final retention, once.
  naive_N <- complete$N / r
  expect_equal(naive_N / native$N, 1.25 / 1.1875)
  expect_equal(naive_N / native$N, 1.052631579, tolerance = 1e-9)
  # Equivalently, complete-data power at deflated counts r * N.
  expect_equal(power.mmrm(N = r * naive_N, Ra = R, ra = c(1, 1), sigmaa = 1,
    delta = 0.5)$power, 0.8)
  # No dependence or no attrition: native equals naive.
  independent <- power.mmrm(Ra = diag(2), ra = c(1, r), sigmaa = 1, delta = 0.5, power = 0.8)
  expect_equal(independent$N, power.mmrm(Ra = diag(2), ra = c(1, 1), sigmaa = 1,
    delta = 0.5, power = 0.8)$N / r)
  # Early versus late attrition with the same final retention, against a
  # direct information-matrix calculation.
  R3 <- 0.7^abs(outer(1:3, 1:3, "-"))
  endpoint_phi <- function(retention) {
    p <- retention - c(retention[-1], 0)
    information <- matrix(0, 3, 3)
    for (j in 1:3) if (p[j] > 0) {
      k <- seq_len(j)
      information[k, k] <- information[k, k] + p[j] * solve(R3[k, k, drop = FALSE])
    }
    solve(information)[3, 3]
  }
  early <- c(1, 0.7, 0.7); late <- c(1, 1, 0.7)
  for (retention in list(early, late))
    expect_equal(power.mmrm(Ra = R3, ra = retention, sigmaa = 1, delta = 0.5,
      power = 0.8)$phi1, endpoint_phi(retention))
  expect_lt(endpoint_phi(late), endpoint_phi(early))
  expect_lt(endpoint_phi(early), 1 / 0.7)
  # Edland: native pattern probabilities versus the naive complete-data
  # calculation at deflated counts.
  times <- 0:3
  p <- retention.to.pattern(c(1, 0.9, 0.8, 0.7))
  args <- list(t = times, sig2.int = 2, sig.b0b1 = 0.2, sig2.s = 0.5, sig2.e = 1,
    delta = 0.5)
  native_n <- do.call(edland.linear.power, c(args, list(p = p, power = 0.8)))$n[1]
  naive_n <- do.call(edland.linear.power, c(args, list(power = 0.8)))$n[1] / 0.7
  expect_lt(native_n, naive_n)
  expect_equal(do.call(edland.linear.power, c(args, list(n = 0.7 * naive_n)))$power, 0.8)
})

test_that("an attrited-pilot SE projects at randomized N without further deflation", {
  # Pilot SE equal to its information-based value reproduces the native
  # calculation exactly when projected on the randomized basis.
  R <- 0.6^abs(outer(1:3, 1:3, "-"))
  retention <- c(1, 0.85, 0.7)
  variance_per_N <- power.mmrm(N = 1, Ra = R, ra = retention, sigmaa = 2,
    delta = 1)
  phi <- variance_per_N$phi1
  N0 <- 200
  se <- sqrt(4 * phi * 4 / N0)   # Var = sigma^2 phi (1/n1 + 1/n2), n1 = n2 = 100
  e <- effective.sd(se = se, pilot.n = c(100, 100), pilot = "two.arm",
    count.basis = "randomized")
  for (N in c(100, 250, 400))
    expect_equal(power.effective.sd(e, n = N / 2, delta = 1)$power,
      power.mmrm(N = N, Ra = R, ra = retention, sigmaa = 2, delta = 1)$power)
})

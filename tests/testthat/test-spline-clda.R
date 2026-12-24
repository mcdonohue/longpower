times <- seq(0, 1.5, 0.25)
K <- length(times)
covariance <- 55 + 24 * outer(times, times) +
  0.8 * sqrt(55 * 24) * outer(times, times, "+") + diag(10, K)

# Subject-level GLS reference assembled independently: an explicit population
# of participants (whole counts per arm and last-visit pattern), stacked into
# one long design with a block-diagonal covariance.
stacked_variance <- function(designs, S, counts, contrast) {
  if (!is.list(S)) S <- rep(list(S), length(designs))
  X <- NULL; blocks <- list()
  for (g in seq_along(designs)) for (k in seq_len(nrow(S[[g]]))) {
    for (i in seq_len(counts[[g]][k])) {
      X <- rbind(X, designs[[g]][seq_len(k), , drop = FALSE])
      blocks[[length(blocks) + 1L]] <- S[[g]][seq_len(k), seq_len(k), drop = FALSE]
    }
  }
  n <- vapply(blocks, nrow, integer(1))
  W <- matrix(0, sum(n), sum(n))
  end <- cumsum(n); start <- end - n + 1L
  for (b in seq_along(blocks)) W[start[b]:end[b], start[b]:end[b]] <- solve(blocks[[b]])
  N <- sum(unlist(counts))
  as.numeric(N * t(contrast) %*% solve(t(X) %*% W %*% X) %*% contrast)
}

test_that("spline treatment design is zero at baseline for every basis", {
  bases <- list(linear = spline.clda.basis(numeric(0), c(0, 1.5)),
    df2 = spline.clda.basis(0.75, c(0, 1.5)),
    df3 = spline.clda.basis(c(0.5, 1), c(0, 1.5)),
    shifted = spline.clda.basis(0.75, c(-0.25, 1.75)))
  for (basis in bases) {
    expect_equal(basis$q, length(basis$knots) + 1L)
    columns <- spline.clda.columns(basis, time = c(0, 0), active = c(1, 0))
    expect_true(all(abs(unlist(columns)) < 1e-12))
    d <- clda.design(times, basis)
    expect_equal(d$active[1, ], d$control[1, ])
    expect_false(any(grepl("^trt$|active", colnames(d$active))))
    expect_equal(sum(grepl("^trt_", colnames(d$active))), basis$q)
  }
  # ns() alone is not zero at an origin inside its boundaries.
  raw <- splines::ns(0, knots = 0.75, Boundary.knots = c(-0.25, 1.75))
  expect_gt(max(abs(raw)), 0.01)
  expect_error(spline.clda.basis(1.5, c(0, 1.5)), "inside")
  expect_error(spline.clda.basis(Boundary.knots = c(0, 1)), "prespecified")
  expect_error(clda.design(times + 1, bases$df2), "origin")
  expect_error(spline.clda.columns(bases$df2, 1, active = 2), "0/1")
})

test_that("stored knots give identical columns for any row order or subset", {
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  t <- c(1.5, 0, 0.6, 1.1, 0.25)
  a <- c(1, 0, 1, 0, 1)
  full <- spline.clda.columns(basis, t, a)
  one <- spline.clda.columns(basis, 1.5, 1)
  expect_equal(unlist(full[1, ]), unlist(one[1, ]))
  order <- c(5, 3, 1, 4, 2)
  expect_equal(unname(as.matrix(spline.clda.columns(basis, t[order], a[order]))),
               unname(as.matrix(full[order, ])))
  # Quantile knots recomputed from the subset would differ; the stored basis does not.
  expect_equal(basis$knots, 0.75)
  # A linear basis spans the line through the origin.
  linear <- spline.clda.basis(numeric(0), c(0, 1.5))
  b <- spline.clda.columns(linear, t, 0)$ns1
  expect_equal(b[t == 0], 0)
  expect_equal(b[t > 0] / t[t > 0], rep(b[1] / t[1], sum(t > 0)))
})

test_that("final-time contrast is the active minus control design row", {
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  contrast <- spline.clda.contrast(basis, 1.5)
  b <- splines::ns(1.5, knots = 0.75, Boundary.knots = c(0, 1.5))
  expect_equal(unname(contrast[c("trt_ns1", "trt_ns2")]), as.numeric(b))
  expect_equal(unname(contrast[c("ns1", "ns2")]), c(0, 0))
  aligned <- spline.clda.contrast(basis, 1.5,
    coef.names = c("(Intercept)", "ns1", "ns2", "version", "trt_ns1", "trt_ns2"))
  expect_equal(names(aligned)[aligned != 0], c("trt_ns1", "trt_ns2"))
  expect_error(spline.clda.contrast(basis, 1.5, coef.names = c("ns1", "trt_ns1")),
               "trt_ns2")
  d <- clda.design(times, basis)
  expect_equal(d$contrast, c("(Intercept)" = 0, contrast))
})

test_that("fitted mmrm spline cLDA contrast matches public output and effective.sd", {
  skip_if_not_installed("mmrm", minimum_version = "0.3.15")
  set.seed(1)
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  N <- 120
  active <- rep(rep(0:1, N / 2), each = K)
  Y <- matrix(rnorm(N * K), N) %*% chol(covariance)
  data <- data.frame(id = factor(rep(seq_len(N), each = K)),
    visit = factor(rep(seq_len(K), N)), time = rep(times, N),
    y = as.vector(t(Y)) + 4 * rep(times, N) - 1.5 * active * rep(times, N))
  data$time[data$visit != "1"] <- data$time[data$visit != "1"] + rnorm(sum(data$visit != "1"), 0, 0.03)
  data <- cbind(data, spline.clda.columns(basis, data$time, active))
  data <- data[!(data$visit %in% c("6", "7") & as.integer(data$id) %% 5 == 0), ]
  fit <- mmrm::mmrm(y ~ ns1 + ns2 + trt_ns1 + trt_ns2 + us(visit | id), data = data)
  contrast <- spline.clda.contrast(basis, 1.5, coef.names = names(coef(fit)))
  public <- mmrm::df_1d(fit, contrast)
  V <- stats::vcov(fit)
  expect_equal(sqrt(drop(t(contrast) %*% V %*% contrast)), public$se)
  expect_equal(sum(contrast * coef(fit)), public$est)
  e <- effective.sd(fit, contrast = contrast[contrast != 0], pilot.n = c(N / 2, N / 2),
    pilot = "two.arm", count.basis = "randomized")
  expect_equal(e$se, public$se)
  expect_false(e$adjusted)
  # Neither single interaction coefficient, nor ignoring covariance, gives the SE.
  for (k in c("trt_ns1", "trt_ns2"))
    expect_false(isTRUE(all.equal(sqrt(V[k, k]) * abs(contrast[k]), public$se)))
  diagonal <- sqrt(sum(contrast^2 * diag(V)))
  expect_false(isTRUE(all.equal(diagonal, public$se)))
  kr <- mmrm::mmrm(y ~ ns1 + ns2 + trt_ns1 + trt_ns2 + us(visit | id), data = data,
                   method = "Kenward-Roger")
  expect_error(effective.sd(kr, contrast = contrast[contrast != 0], pilot.n = c(N / 2, N / 2),
    pilot = "two.arm", count.basis = "randomized"), "Kenward-Roger")
})

test_that("design information matches a stacked subject-level GLS reference", {
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  designs <- list(categorical = clda.design(times), spline = clda.design(times, basis))
  # Whole-number pattern counts; unequal allocation and baseline-only patterns.
  counts <- list(control = c(6, 0, 3, 0, 3, 0, 48), active = c(4, 2, 0, 2, 0, 4, 28))
  allocation <- c(60, 40) / 100
  retention <- lapply(counts, function(n) rev(cumsum(rev(n))) / sum(n))
  for (d in designs) {
    info <- design.information(d[c("control", "active")], covariance,
      retention = retention, allocation = allocation, contrast = d$contrast)
    reference <- stacked_variance(d[c("control", "active")], covariance, counts, d$contrast)
    expect_equal(info$variance.factor, reference, tolerance = 1e-10)
  }
  # Group-specific covariance is supported.
  other <- covariance * 1.3
  d <- designs$spline
  info <- design.information(d[c("control", "active")], list(covariance, other),
    retention = retention, allocation = allocation, contrast = d$contrast)
  expect_equal(info$variance.factor, stacked_variance(d[c("control", "active")],
    list(covariance, other), counts, d$contrast), tolerance = 1e-10)
})

test_that("a linear treatment basis reduces to the common-baseline linear model", {
  linear <- spline.clda.basis(numeric(0), c(0, 1.5))
  d <- clda.design(times, linear)
  b_T <- d$contrast["trt_ns1"]
  for (r in list(rep(1, K), seq(1, 0.7, length.out = K))) {
    info <- design.information(d[c("control", "active")], covariance, retention = r,
                               contrast = d$contrast)
    hu <- hu.mackey.thomas.linear.power(delta = 1.5, t = times, sig2.i = 55,
      sig2.s = 24, sig2.e = 10, cor.s.i = 0.8, p = retention.to.pattern(r), power = 0.8)
    spline <- power.design.information(info, delta = 1.5 * 1.5, power = 0.8)
    expect_equal(spline$N, hu$N, tolerance = 1e-8)
  }
})

test_that("categorical cLDA recovers the baseline-adjusted MMRM reference", {
  conditional <- covariance[-1, -1] - tcrossprod(covariance[-1, 1]) / covariance[1, 1]
  d <- clda.design(times)
  for (r in list(rep(1, K), c(1, rep(0.7, K - 1)), seq(1, 0.7, length.out = K),
                 c(rep(1, K - 1), 0.7))) {
    info <- design.information(d[c("control", "active")], covariance, retention = r,
                               contrast = d$contrast)
    mmrm <- power.mmrm(Ra = cov2cor(conditional), ra = r[-1],
      sigmaa = sqrt(conditional[K - 1, K - 1]), delta = 2.25, power = 0.8)
    expect_equal(power.design.information(info, delta = 2.25, power = 0.8)$N, mmrm$N,
                 tolerance = 1e-9)
  }
  complete <- design.information(d[c("control", "active")], covariance,
                                 contrast = d$contrast)
  expect_equal(round(power.design.information(complete, delta = 2.25, power = 0.8)$N, 2),
               351.22)
  raw <- power.mmrm(Ra = cov2cor(covariance), ra = rep(1, K),
                    sigmaa = sqrt(covariance[K, K]), delta = 2.25, power = 0.8)
  expect_equal(round(raw$N, 2), 1278.74)
})

test_that("units, counts, and native versus naive attrition behave correctly", {
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  d <- clda.design(times, basis)
  info <- design.information(d[c("control", "active")], covariance,
                             allocation = c(2, 1) / 3, contrast = d$contrast)
  design <- power.design.information(info, delta = 2, power = 0.85)
  expect_equal(design$n, design$N * c(2, 1) / 3)
  expect_equal(power.design.information(info, N = design$N, delta = 2)$power, 0.85)
  expect_equal(power.design.information(info, N = design$N, power = 0.85)$delta, 2)
  # Outcome units: covariance x 100 and effect x 10.
  scaled <- design.information(d[c("control", "active")], 100 * covariance,
                               allocation = c(2, 1) / 3, contrast = d$contrast)
  expect_equal(power.design.information(scaled, delta = 20, power = 0.85)$N, design$N)
  # Time units: months with knots and boundaries rescaled.
  months <- spline.clda.basis(9, c(0, 18))
  dm <- clda.design(12 * times, months)
  infom <- design.information(dm[c("control", "active")], covariance,
                              allocation = c(2, 1) / 3, contrast = dm$contrast)
  expect_equal(infom$variance.factor, info$variance.factor, tolerance = 1e-10)
  # Native equals naive without loss; naive deflation by final retention.
  complete <- design.information(d[c("control", "active")], covariance, contrast = d$contrast)
  N_complete <- power.design.information(complete, delta = 2, power = 0.8)$N
  early <- design.information(d[c("control", "active")], covariance,
    retention = c(1, rep(0.7, K - 1)), contrast = d$contrast)
  late <- design.information(d[c("control", "active")], covariance,
    retention = c(rep(1, K - 1), 0.7), contrast = d$contrast)
  N_early <- power.design.information(early, delta = 2, power = 0.8)$N
  N_late <- power.design.information(late, delta = 2, power = 0.8)$N
  naive <- N_complete / 0.7
  expect_lte(N_late, naive + 1e-8)
  expect_lte(N_early, naive + 1e-8)
  expect_false(isTRUE(all.equal(N_early, N_late)))
  # Participants with no observations stay in randomized N: retention 0.9 at
  # every visit needs exactly 1/0.9 times the complete-data N.
  absent <- design.information(d[c("control", "active")], covariance,
    retention = rep(0.9, K), contrast = d$contrast)
  expect_equal(power.design.information(absent, delta = 2, power = 0.8)$N, N_complete / 0.9)
})

test_that("design information rejects invalid inputs", {
  d <- clda.design(times)
  pair <- d[c("control", "active")]
  expect_error(design.information(pair, covariance[-1, -1], contrast = d$contrast), "matrix")
  expect_error(design.information(pair, -covariance, contrast = d$contrast), "positive definite")
  expect_error(design.information(pair, covariance, allocation = c(0.5, 0.6),
                                  contrast = d$contrast), "allocation")
  expect_error(design.information(pair, covariance, contrast = c(bogus = 1)), "bogus")
  duplicated <- lapply(pair, function(X) { X <- cbind(X, X[, 1]); colnames(X)[ncol(X)] <- "copy"; X })
  expect_error(design.information(duplicated, covariance, contrast = c(trt_visit7 = 1)),
               "not identified")
  expect_error(design.information(pair, covariance, retention = c(0.8, 0.9, rep(0.9, K - 2)),
                                  contrast = d$contrast), "nonincreasing")
  info <- design.information(pair, covariance, contrast = d$contrast)
  expect_error(power.design.information(info, N = 100, delta = 1, power = 0.8), "exactly one")
})

test_that("normal tail conventions are distinguished from an exact two-sided test", {
  d <- clda.design(times)
  info <- design.information(d[c("control", "active")], covariance, contrast = d$contrast)
  se <- sqrt(info$variance.factor / 400)
  z <- qnorm(0.975)
  exact <- function(delta) pnorm(delta / se - z) + pnorm(-delta / se - z)
  expect_equal(exact(0), 0.05)
  expect_equal(power.design.information(info, N = 400, delta = 0)$power, 0.025)
  dominant <- power.design.information(info, N = 400, delta = 2.25)$power
  expect_equal(dominant, pnorm(2.25 / se - z))
  expect_lt(exact(2.25) - dominant, 1e-6)
})

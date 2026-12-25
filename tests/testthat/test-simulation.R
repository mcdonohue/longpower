t7 <- seq(0, 1.5, 0.25)
V7 <- 55 + 24 * outer(t7, t7) + 0.8 * sqrt(55 * 24) * outer(t7, t7, "+") + diag(10, 7)
p7 <- c(0, 0.05, 0.05, 0.05, 0.05, 0.1, 0.7)
spec_N <- function(spec, delta, power = 0.8)
  power.design.information(design.information(spec), delta = delta, power = power)$N

test_that("specifications reproduce the analytic functions", {
  expect_equal(spec_N(longpower.spec("diggle", t = t7, R = V7), 1.5),
               diggle.linear.power(delta = 1.5, t = t7, R = V7, power = 0.8)$N)
  expect_equal(spec_N(longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10), 1.5),
               edland.linear.power(delta = 1.5, t = t7, sig2.s = 24, sig2.e = 10, power = 0.8)$N)
  expect_equal(
    spec_N(longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10, sig2.int = 55,
                          sig.b0b1 = 20, p = p7, lambda = 2, sig2.s_2 = 30), 1.5),
    edland.linear.power(delta = 1.5, t = t7, sig2.s = 24, sig2.e = 10, sig2.int = 55,
                        sig.b0b1 = 20, p = p7, lambda = 2, sig2.s_2 = 30, power = 0.8)$N)
  expect_equal(
    spec_N(longpower.spec("hu.mackey.thomas", t = t7, sig2.s = 24, sig2.e = 10, sig2.i = 55,
                          cor.s.i = 0.5, p = p7, lambda = 2), 1.5),
    hu.mackey.thomas.linear.power(delta = 1.5, t = t7, sig2.s = 24, sig2.e = 10, sig2.i = 55,
                                  cor.s.i = 0.5, p = p7, lambda = 2, power = 0.8)$N)
  expect_equal(
    spec_N(longpower.spec("cprm", t = t7, sig2.s = 24, sig2.e = 10, sig2.int = 55,
                          sig.b0b1 = 20, p = p7, lambda = 2), 1.5),
    cprm.power(delta = 1.5, t = t7, sig2.s = 24, sig2.e = 10, sig2.int = 55,
               sig.b0b1 = 20, p = p7, lambda = 2, power = 0.8)$N)
  Ra <- matrix(0.25, 3, 3) + diag(0.75, 3); Rb <- matrix(0.4, 3, 3) + diag(0.6, 3)
  expect_equal(
    spec_N(longpower.spec("power.mmrm", Ra = Ra, ra = c(1, 0.9, 0.8), sigmaa = 1, Rb = Rb,
                          rb = c(1, 0.85, 0.7), sigmab = 1.3, lambda = 2), 0.5),
    power.mmrm(Ra = Ra, ra = c(1, 0.9, 0.8), sigmaa = 1, Rb = Rb, rb = c(1, 0.85, 0.7),
               sigmab = 1.3, lambda = 2, delta = 0.5, power = 0.8)$N)
  expect_equal(
    spec_N(longpower.spec("power.mmrm.ar1", rho = 0.6, ra = c(1, 0.9, 0.8), sigmaa = 1,
                          times = c(1, 2, 4)), 0.5),
    power.mmrm.ar1(rho = 0.6, ra = c(1, 0.9, 0.8), sigmaa = 1, times = c(1, 2, 4),
                   delta = 0.5, power = 0.8)$N)
  u <- list(rep(1, 4), rep(0, 4)); v <- list(cbind(1, 1:4), cbind(1, 1:4))
  R <- matrix(0.6, 4, 4) + diag(0.4, 4)
  expect_equal(spec_N(longpower.spec("liu.liang", u = u, v = v, R = R, sigma2 = 2), 0.5),
               liu.liang.linear.power(delta = 0.5, u = u, v = v, R = R, sigma2 = 2,
                                      power = 0.8)$N)
  expect_equal(round(spec_N(longpower.spec("clda", times = t7, covariance = V7), 2.25), 2),
               351.22)
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  s <- longpower.spec("spline.clda", times = t7, covariance = V7, basis = basis)
  d <- clda.design(t7, basis)
  expect_equal(design.information(s)$variance.factor,
               design.information(d[c("control", "active")], V7, contrast = d$contrast)$variance.factor)
})

test_that("specification inputs are validated", {
  expect_error(longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10, sigma2 = 1), "unused")
  expect_error(longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10, p = p7), "required with dropout")
  expect_error(longpower.spec("liu.liang", u = list(cbind(1, 1:3)), v = list(cbind(1, 1:3)), R = 0.5),
               "scalar effect")
  expect_error(longpower.spec("custom", times = t7, covariance = V7, contrast = c(b = 1),
                              design = function(time, visit, group) cbind(a = time)), "named by design")
  s <- longpower.spec("clda", times = t7, covariance = V7)
  expect_error(design.information(s, V7), "only the specification")
  expect_error(longpower.spec("clda", times = t7, covariance = V7, effect = c(visit2 = 1)),
               "no component")
})

edland_spec <- longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10, sig2.int = 55,
                              sig.b0b1 = 20, p = p7)

test_that("simulation is reproducible, chunk-invariant, and restores the RNG", {
  set.seed(42); x1 <- runif(1); set.seed(42)
  a <- power.simulate(edland_spec, N = c(40, 60), delta = c(0, 1.5), B = 6, seed = 7, chunk = 2)
  expect_identical(runif(1), x1)
  b <- power.simulate(edland_spec, N = c(40, 60), delta = c(0, 1.5), B = 6, seed = 7, chunk = 6)
  expect_identical(a$replicates$estimate, b$replicates$estimate)
  c <- power.simulate(edland_spec, N = c(40, 60), delta = c(0, 1.5), B = 6, seed = 8)
  expect_false(identical(a$replicates$estimate, c$replicates$estimate))
  expect_equal(nrow(a$summary), 4L)
  expect_true(all(a$replicates$status == "ok"))
  expect_s3_class(a, "power.simulation")
  expect_output(print(a), "Power by repeated simulation")
})

test_that("common random numbers: smaller trials are prefixes of larger ones", {
  s <- power.simulate(edland_spec, N = c(20, 40), delta = c(0, 1), B = 1, seed = 3,
                      keep.data = TRUE)
  d <- s$data
  small <- d[[1]]; big <- d[[3]]       # N = 20 and N = 40, delta = 0
  for (g in 1:2) {
    ys <- small$y[small$group == g]; yb <- big$y[big$group == g]
    expect_identical(ys, yb[seq_along(ys)])
  }
  # The effect changes the means only (same residuals and dropout)
  expect_identical(d[[1]]$id, d[[2]]$id)
  expect_identical(attr(d[[1]], "last"), attr(d[[2]], "last"))
})

test_that("oracle GLS reproduces the expected-information SE and the stacked estimate", {
  s <- longpower.spec("diggle", t = t7, R = V7)
  sim <- power.simulate(s, N = 30, delta = 2, B = 2, seed = 1, keep.data = TRUE)
  expect_equal(sim$replicates$se, rep(sqrt(s$A / 30), 2))
  dat <- sim$data[[1]]
  X <- s$design(dat$time, dat$visit, dat$group)
  W <- kronecker(diag(30), solve(V7))
  b <- solve(crossprod(X, W %*% X), crossprod(X, W %*% dat$y))
  expect_equal(sim$replicates$estimate[1], unname(b[4, 1]))
})

test_that("dropout follows retention and custom dropout and visit times are checked", {
  s <- longpower.spec("clda", times = t7, covariance = V7, retention = seq(1, 0.7, length.out = 7))
  sim <- power.simulate(s, N = 2000, delta = 0, B = 1, seed = 2, keep.data = TRUE)
  expect_equal(sim$replicates$completers / 2000, 0.7, tolerance = 0.04)
  expect_error(power.simulate(s, N = 20, delta = 0, B = 1,
                              dropout = function(y, u, group, time) rep(9, nrow(y))), "last visits")
  expect_error(power.simulate(s, N = 20, delta = 0, B = 1,
                              visit.times = function(n, times) times), "n by K")
  none <- power.simulate(s, N = 20, delta = 0, B = 1, seed = 2, keep.data = TRUE,
    dropout = function(y, u, group, time) rep(c(0L, 7L), length.out = nrow(y)))
  expect_equal(none$replicates$randomized, 20)
  expect_equal(none$replicates$analyzed, 10)
})

test_that("failures are counted, not dropped", {
  flaky <- function(data, spec) {
    if (mean(data$y) > 0) stop("simulated failure")
    c(estimate = 1, se = 0.1)
  }
  s <- longpower.spec("power.mmrm", Ra = diag(2), ra = c(1, 1), sigmaa = 1)
  sim <- power.simulate(s, N = 10, delta = 0, B = 20, analysis = list(flaky = flaky), seed = 4)
  r <- sim$replicates; x <- sim$summary
  expect_equal(x$failed, sum(r$status == "error"))
  expect_true(x$failed > 0 && x$failed < 20)
  expect_equal(x$power, x$ok / x$B)
  expect_equal(x$power.ok, 1)
  expect_equal(x$power.upper, 1)
  expect_match(r$warning[r$status == "error"][1], "simulated failure")
})

test_that("resumable output reuses saved chunks and refuses other settings", {
  dir <- file.path(tempdir(), "longpower-sim-resume")
  unlink(dir, recursive = TRUE)
  a <- power.simulate(edland_spec, N = 30, delta = 1, B = 4, chunk = 2, seed = 5, out.dir = dir)
  expect_length(list.files(dir, "^chunk"), 2L)
  file.remove(file.path(dir, "chunk-00002.rds"))
  b <- power.simulate(edland_spec, N = 30, delta = 1, B = 4, chunk = 2, seed = 5, out.dir = dir)
  expect_identical(a$replicates$estimate, b$replicates$estimate)
  expect_error(power.simulate(edland_spec, N = 30, delta = 1, B = 4, chunk = 2, seed = 6,
                              out.dir = dir), "different settings")
  unlink(dir, recursive = TRUE)
})

test_that("analysis options are validated", {
  s <- longpower.spec("edland", t = t7, sig2.s = 24, sig2.e = 10)
  expect_error(power.simulate(s, N = 20, delta = 0, B = 1, analysis = "mmrm.adjusted"),
               "baseline visit")
  expect_error(power.simulate(s, N = 20, delta = 0, B = 1, analysis = "nope"))
  other <- longpower.spec("power.mmrm", Ra = diag(2), ra = c(1, 1), sigmaa = 1)
  expect_error(power.simulate(s, N = 20, delta = 0, B = 1,
                              analysis = list(x = list(engine = "oracle", spec = other))),
               "same visits")
})

test_that("oracle empirical power and Type I error agree with the prediction", {
  skip_on_cran()
  sim <- power.simulate(edland_spec, N = 300, delta = c(0, 1.5), B = 400, seed = 11)
  x <- sim$summary
  expect_lt(abs(x$power[1] - x$predicted.exact[1]), 3 * x$mcse[1] + 0.01)
  expect_lt(abs(x$power[2] - x$predicted[2]), 3 * x$mcse[2])
  expect_lt(abs(x$mean.se[2] / x$predicted.se[2] - 1), 0.02)
})

test_that("model-refit engines run on one small replicate", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  basis <- spline.clda.basis(0.75, c(0, 1.5))
  cs <- longpower.spec("clda", times = t7, covariance = V7, retention = seq(1, 0.8, length.out = 7))
  ss <- longpower.spec("spline.clda", times = t7, covariance = V7, basis = basis,
                       retention = seq(1, 0.8, length.out = 7))
  sim <- power.simulate(cs, N = 80, delta = 2, B = 1, seed = 1,
    analysis = list(adjusted = "mmrm.adjusted", categorical = "mmrm",
                    spline = list(engine = "mmrm", spec = ss), oracle = "oracle"))
  r <- sim$replicates
  expect_true(all(r$status == "ok"))
  expect_true(all(is.finite(r$df[r$analysis != "oracle"])))
  # Categorical cLDA equals baseline-adjusted MMRM (conditional likelihood)
  expect_equal(r$estimate[r$analysis == "adjusted"], r$estimate[r$analysis == "categorical"],
               tolerance = 1e-3)
  e <- power.simulate(edland_spec, N = 60, delta = 1, B = 1, seed = 1, analysis = "lmer")
  expect_true(e$replicates$status == "ok")
})

test_that("adjusted MMRM with one postbaseline visit is the ANCOVA", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  spec <- longpower.spec("clda", times = c(0, 1),
    covariance = matrix(c(1, 0.5, 0.5, 1), 2))
  sim <- power.simulate(spec, N = 60, delta = 0.5, B = 1, seed = 1,
    analysis = "mmrm.adjusted", keep.data = TRUE)
  expect_identical(sim$replicates$status, "ok")
  d <- sim$data[[1]]
  base <- d$y[d$visit == 1]
  change <- d$y[d$visit == 2] - base
  active <- d$group[d$visit == 2] == 2
  ancova <- summary(stats::lm(change ~ active + base))$coefficients[2, ]
  expect_equal(sim$replicates$estimate, ancova[["Estimate"]], tolerance = 1e-5)
  expect_equal(sim$replicates$se, ancova[["Std. Error"]], tolerance = 1e-5)
})

test_that("parallel runs reproduce serial runs", {
  skip_on_cran()
  skip_if(!identical(Sys.getenv("_R_CHECK_PACKAGE_NAME_"), "longpower"),
          "parallel workers need the installed package (run under R CMD check)")
  a <- power.simulate(edland_spec, N = 30, delta = 1, B = 4, chunk = 1, seed = 9)
  b <- power.simulate(edland_spec, N = 30, delta = 1, B = 4, chunk = 1, seed = 9, cores = 2)
  expect_identical(a$replicates$status, b$replicates$status)
  # Workers run single-threaded BLAS, so estimates can differ from the main
  # process in the last digits; the simulated trials themselves are the same.
  expect_equal(a$replicates$estimate, b$replicates$estimate, tolerance = 1e-10)
})

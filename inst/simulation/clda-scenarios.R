# Scenario study: baseline-adjusted MMRM, categorical cLDA, and spline cLDA
# (df 2 and df 3), all fitted with mmrm::mmrm() and unstructured covariance by
# nominal visit, built on longpower::power.simulate().
#
# Usage (from a shell):
#   Rscript clda-scenarios.R --mode quick --cores 2 --out clda-quick
#   Rscript clda-scenarios.R --mode full --B 1000 --cores 8 --out clda-1000
#   Rscript clda-scenarios.R --mode full --cores 8 --out clda-full   # B = 5000
# Rerunning the same command resumes from saved chunks in --out.
#
# Or source it in R and call clda_scenarios() / clda_run().
#
# Data-generating model: y_ij = mu0(t_ij) + A_i * (delta / 2.25) * D(t_ij) + e_ij,
# e_i ~ N(0, Sigma) with Sigma indexed by NOMINAL visit (an explicit choice; not
# a continuous-time covariance), t_ij the actual time. Every benefit D reaches
# 2.25 points at 18 months, so delta is the true difference at exactly 18 months
# (the exact-time estimand). With off-schedule visits the final visit occurs at
# 18 months plus a random offset, so the mean difference at the nominal final
# visit (the nominal-visit estimand) is delta / 2.25 * E[D(T_K)], which differs
# from delta when D is curved. Categorical analyses (MMRM, categorical cLDA)
# estimate the nominal-visit estimand; spline cLDA, fitted on actual times,
# estimates the exact-time estimand. Both targets are reported.

clda_scenarios <- function() {
  times <- seq(0, 1.5, 0.25)
  K <- length(times)
  Sigma <- 55 + 24 * outer(times, times) +
    0.8 * sqrt(55 * 24) * outer(times, times, "+") + diag(10, K)
  basis2 <- longpower::spline.clda.basis(0.75, c(0, 1.5))
  basis3 <- longpower::spline.clda.basis(c(0.5, 1), c(0, 1.5))
  b2 <- function(t) as.matrix(longpower::spline.clda.columns(basis2, t, 0))[, 1:2, drop = FALSE]
  B2 <- b2(c(0.75, 1.5))
  beta0 <- solve(B2, c(2.5, 7))     # placebo worsens 2.5 points by 9 months, 7 by 18
  gamma <- solve(B2, c(1.6, 2.25))  # nonlinear benefit with early onset (in df-2 span)
  benefit <- list(
    linear = function(t) 2.25 * t / 1.5,
    nonlinear = function(t) drop(b2(t) %*% gamma),
    delayed = function(t) 2.25 * pmax(t - 0.5, 0))  # onset at 6 months: outside the span
  mu0 <- function(t) 10 + drop(b2(t) %*% beta0)
  r_final <- 0.7
  hazard <- 1 - r_final^(1 / (K - 1))
  retention <- list(none = rep(1, K), early = c(1, rep(r_final, K - 1)),
    gradual = seq(1, r_final, length.out = K), late = c(rep(1, K - 1), r_final),
    mar = (1 - hazard)^(0:(K - 1)))  # MCAR analog of the MAR mechanism
  # Observed-history MAR: before each follow-up visit, the logit dropout hazard
  # rises 0.6 per SD of the previous residual. Monotone.
  mar <- function(y, u, group, time) {
    last <- rep(K, nrow(y))
    for (k in 2:K) {
      z <- (y[, k - 1] - mu0(time[, k - 1])) / sqrt(Sigma[k - 1, k - 1])
      out <- last == K & u[, k] < stats::plogis(stats::qlogis(hazard) + 0.6 * z)
      last[out] <- k - 1
    }
    last
  }
  # Off-schedule follow-up: SD 0.06 years (about 3 weeks), truncated at 0.12.
  jitter <- function(n, times) {
    e <- matrix(pmax(-0.12, pmin(0.12, stats::rnorm(n * (length(times) - 1), 0, 0.06))), n)
    cbind(times[1], sweep(e, 2, times[-1], "+"))
  }
  # E[D(T_K)] for the final visit: T_K = 1.5 + offset, offset ~ N(0, 0.06^2)
  # clamped to [-0.12, 0.12], so the bounds carry point masses.
  final_visit_mean <- function(D, schedule) {
    if (schedule != "jitter") return(D(1.5))
    sd <- 0.06; b <- 0.12
    inner <- stats::integrate(function(e) D(1.5 + e) * stats::dnorm(e, 0, sd), -b, b,
                              rel.tol = 1e-10)$value
    inner + (D(1.5 - b) + D(1.5 + b)) * stats::pnorm(-b, 0, sd)
  }
  runs <- data.frame(
    benefit = c("linear", "nonlinear", "nonlinear", "nonlinear", "nonlinear",
                "delayed", "nonlinear", "nonlinear"),
    schedule = c(rep("nominal", 6), "jitter", "nominal"),
    dropout = c("none", "none", "early", "gradual", "late", "none", "none", "mar"),
    stringsAsFactors = FALSE)
  runs$N <- list(c(200, 350), c(200, 350), 350, 350, 350, 350, 350, 350)
  runs$delta <- list(2.25, c(0, 2.25), 2.25, c(0, 2.25), 2.25, 2.25, 2.25, c(0, 2.25))
  list(times = times, Sigma = Sigma, basis2 = basis2, basis3 = basis3, mu0 = mu0,
       benefit = benefit, retention = retention, mar = mar, jitter = jitter,
       final_visit_mean = final_visit_mean,
       runs = runs, r_final = r_final, seed = 20261223L)
}

clda_run <- function(sc, i, B, cores = 1L, cl = NULL, out = NULL, chunk = 50L) {
  run <- sc$runs[i, ]
  ret <- sc$retention[[run$dropout]]
  spec <- function(basis = NULL) {
    if (is.null(basis)) longpower::longpower.spec("clda", times = sc$times,
                                                  covariance = sc$Sigma, retention = ret)
    else longpower::longpower.spec("spline.clda", times = sc$times, covariance = sc$Sigma,
                                   retention = ret, basis = basis)
  }
  cat_spec <- spec()
  D <- sc$benefit[[run$benefit]]
  mu0 <- sc$mu0
  sim <- longpower::power.simulate(cat_spec, N = run$N[[1]], delta = run$delta[[1]], B = B,
    analysis = list(mmrm_adjusted = "mmrm.adjusted", clda_categorical = "mmrm",
                    clda_spline_df2 = list(engine = "mmrm", spec = spec(sc$basis2)),
                    clda_spline_df3 = list(engine = "mmrm", spec = spec(sc$basis3))),
    mean = function(time, visit, group, delta) mu0(time) + (group == 2L) * delta / 2.25 * D(time),
    dropout = if (run$dropout == "mar") sc$mar,
    visit.times = if (run$schedule == "jitter") sc$jitter,
    seed = sc$seed, cores = cores, cl = cl, chunk = chunk,
    out.dir = if (!is.null(out)) file.path(out, sprintf("run%02d_%s_%s_%s", i, run$benefit,
                                                        run$schedule, run$dropout)))
  s <- sim$summary
  # Naive forecast: complete-data variance inflated by 1 / final retention.
  complete <- c(mmrm_adjusted = 1, clda_categorical = 1, clda_spline_df2 = 2, clda_spline_df3 = 3)
  A_complete <- vapply(names(complete), function(m) {
    s0 <- if (complete[[m]] == 1) longpower::longpower.spec("clda", times = sc$times, covariance = sc$Sigma)
          else longpower::longpower.spec("spline.clda", times = sc$times, covariance = sc$Sigma,
                                         basis = if (complete[[m]] == 2) sc$basis2 else sc$basis3)
    s0$A
  }, numeric(1))
  q <- stats::qnorm(0.975)
  s$predicted.naive <- stats::pnorm(abs(s$delta) /
    sqrt(A_complete[s$analysis] / (s$N * ret[length(ret)])) - q)
  s$retained.final <- s$completers
  # Exact-time (delta) and nominal-visit targets; bias and coverage against the
  # nominal-visit target come from the saved replicate estimates.
  ratio <- sc$final_visit_mean(D, run$schedule) / 2.25
  s$target.time <- s$delta
  s$target.visit <- s$delta * ratio
  rep <- sim$replicates[sim$replicates$status == "ok", ]
  rep$target.visit <- rep$delta * ratio
  key <- paste(rep$N, rep$delta, rep$analysis)
  bv <- tapply(rep$estimate - rep$target.visit, key, mean)
  cv <- tapply(abs(rep$estimate - rep$target.visit) <= q * rep$se, key, mean)
  k <- paste(s$N, s$delta, s$analysis)
  s$bias.visit <- as.numeric(bv[k])
  s$coverage.visit <- as.numeric(cv[k])
  cbind(run[c("benefit", "schedule", "dropout")], s, row.names = NULL)
}

clda_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  opt <- function(name, default) {
    i <- match(paste0("--", name), args)
    if (is.na(i)) default else args[i + 1L]
  }
  mode <- opt("mode", "quick")
  B <- as.integer(opt("B", if (mode == "quick") 50L else 5000L))
  cores <- as.integer(opt("cores", 1L))
  out <- opt("out", paste0("clda-", mode))
  suppressPackageStartupMessages(library(longpower))
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  sc <- clda_scenarios()
  started <- Sys.time()
  cl <- NULL
  if (cores > 1L) {
    Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl))
  }
  res <- do.call(rbind, lapply(seq_len(nrow(sc$runs)), function(i) {
    cat(format(Sys.time(), "%H:%M:%S"), "run", i, "of", nrow(sc$runs), "\n")
    clda_run(sc, i, B, cl = cl, out = out, chunk = if (mode == "quick") 10L else 50L)
  }))
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  utils::write.csv(res, file.path(out, "summary.csv"), row.names = FALSE)
  writeLines(c(
    sprintf("mode: %s  B: %d  seed: %d  cores: %d", mode, B, sc$seed, cores),
    sprintf("runs: %d  fits: %d  not ok: %d", nrow(sc$runs), sum(res$B), sum(res$failed)),
    sprintf("wall-clock minutes (this invocation): %.2f", minutes),
    sprintf("date: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    sprintf("R: %s", R.version.string),
    sprintf("longpower: %s", utils::packageVersion("longpower")),
    sprintf("mmrm: %s", utils::packageVersion("mmrm")),
    sprintf("platform: %s", R.version$platform)), file.path(out, "provenance.txt"))
  cat("Done:", sum(res$B), "fits in", round(minutes, 2), "minutes. Output:", out, "\n")
}

if (sys.nframe() == 0L) clda_main()

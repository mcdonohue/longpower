#' Simulation specifications for longpower designs
#'
#' Build a data-generating and analysis specification that matches one of the
#' package's analytic power calculations, for use with
#' \code{\link{power.simulate}}. Each specification holds the visit schedule,
#' a mean design (as a function of actual time, nominal visit, and group),
#' the covariance over nominal visits, monotone retention, allocation, and the
#' scalar contrast \eqn{c^T\beta} that the analytic calculation targets. The
#' expected-information variance of the specification
#' (\code{\link{design.information}}) reproduces the corresponding analytic
#' function.
#'
#' The \code{...} arguments use the same names as the analytic functions:
#' \describe{
#' \item{\code{"diggle"}}{\code{t}, \code{sigma2}, \code{R}, as in
#'   \code{\link{diggle.linear.power}}. Separate intercepts and slopes by
#'   group, equal allocation, complete follow-up.}
#' \item{\code{"liu.liang"}}{\code{u}, \code{v}, \code{sigma2}, \code{R} or
#'   \code{R.list}, \code{Pi}, and optional \code{times}, as in
#'   \code{\link{liu.liang.linear.power}}. Each covariate type is a group;
#'   \code{u} must have a single column (a scalar effect) and all types the
#'   same number of rows.}
#' \item{\code{"edland"}}{\code{t}, \code{lambda}, \code{sig2.int},
#'   \code{sig2.s}, \code{sig.b0b1}, \code{sig2.e}, their \code{_2} versions,
#'   \code{p}, \code{p_2}, as in \code{\link{edland.linear.power}}. Group 1
#'   (the numerator of \code{lambda}) is labeled \code{"active"}.}
#' \item{\code{"hu.mackey.thomas"}}{\code{t}, \code{lambda}, \code{sig2.i},
#'   \code{cor.s.i}, \code{sig2.s}, \code{sig2.e}, \code{p}, as in
#'   \code{\link{hu.mackey.thomas.linear.power}}. Unlike \code{"edland"},
#'   the groups share one intercept (randomized groups equal at baseline).}
#' \item{\code{"cprm"}}{as \code{"edland"}, for \code{\link{cprm.power}}:
#'   visit means by group and the change from baseline to the last visit.}
#' \item{\code{"power.mmrm"}}{\code{Ra}, \code{ra}, \code{sigmaa},
#'   \code{Rb}, \code{rb}, \code{sigmab}, \code{lambda}, and optional
#'   \code{times}, as in \code{\link{power.mmrm}}: visit means by group,
#'   difference at the last visit, constant visit SD.}
#' \item{\code{"power.mmrm.ar1"}}{\code{rho}, \code{ra}, \code{sigmaa},
#'   \code{rb}, \code{sigmab}, \code{lambda}, \code{times}, as in
#'   \code{\link{power.mmrm.ar1}}.}
#' \item{\code{"clda"}}{\code{times} (first is baseline), \code{covariance}
#'   (matrix, or list by group), \code{retention}, \code{allocation}: the
#'   categorical-time cLDA of \code{\link{clda.design}}.}
#' \item{\code{"spline.clda"}}{as \code{"clda"} plus \code{basis} from
#'   \code{\link{spline.clda.basis}}. The design uses actual visit times.}
#' \item{\code{"custom"}}{\code{times}, \code{design} (a function of
#'   \code{time}, \code{visit}, \code{group} returning a matrix with named
#'   columns, one row per element), \code{covariance}, \code{contrast},
#'   \code{retention}, \code{allocation}, \code{groups}, \code{beta},
#'   \code{effect}, \code{random} (\code{"slope"} or \code{NULL}).}
#' }
#'
#' For all methods, \code{beta} (null-model coefficients; zero by default)
#' and \code{effect} (the direction of the treatment effect, rescaled so that
#' \eqn{c^T}\code{effect} \eqn{= 1}) may be supplied. Under a correctly
#' specified mean model the power does not depend on either.
#'
#' @param method the analytic method to mirror.
#' @param ... method arguments, named as in the analytic function.
#' @param beta optional named null-model coefficients.
#' @param effect optional named treatment-effect direction.
#' @return An object of class \code{"longpower.spec"}.
#' @seealso \code{\link{power.simulate}}, \code{\link{design.information}}
#' @examples
#' t <- seq(0, 1.5, 0.25)
#' spec <- longpower.spec("edland", t = t, sig2.s = 24, sig2.e = 10,
#'                        sig2.int = 55, sig.b0b1 = 0.8 * sqrt(55 * 24))
#' spec
#' # The specification reproduces the analytic calculation:
#' power.design.information(design.information(spec), delta = 1.5, power = 0.8)$N
#' edland.linear.power(delta = 1.5, t = t, sig2.s = 24, sig2.e = 10,
#'                     power = 0.8)$N
#' @export
longpower.spec <- function(method = c("diggle", "liu.liang", "edland",
  "hu.mackey.thomas", "cprm", "power.mmrm", "power.mmrm.ar1", "clda",
  "spline.clda", "custom"), ..., beta = NULL, effect = NULL)
{
  method <- match.arg(method)
  a <- list(...)
  spec <- switch(method,
    diggle = .spec_diggle(a), liu.liang = .spec_liu_liang(a),
    edland = .spec_random_slope(a, "edland"),
    hu.mackey.thomas = .spec_hu(a), cprm = .spec_random_slope(a, "cprm"),
    power.mmrm = .spec_power_mmrm(a), power.mmrm.ar1 = .spec_power_mmrm_ar1(a),
    clda = .spec_clda(a, spline = FALSE), spline.clda = .spec_clda(a, spline = TRUE),
    custom = .spec_custom(a))
  spec$method <- method
  .spec_finish(spec, beta, effect)
}

.spec_args <- function(a, allowed) {
  bad <- setdiff(names(a), allowed)
  if (length(bad)) stop("unused argument(s) for this method: ", paste(bad, collapse = ", "))
  a
}

.spec_check_times <- function(t, name = "t") {
  if (!is.numeric(t) || length(t) < 2L || any(!is.finite(t)) || any(diff(t) <= 0))
    stop("'", name, "' must contain at least two increasing finite times")
  t
}

.spec_pattern_retention <- function(p, K, name) {
  if (is.null(p)) return(rep(1, K))
  if (!is.numeric(p) || length(p) != K || any(!is.finite(p)) || any(p < 0) ||
      abs(sum(p) - 1) > 1e-8)
    stop("'", name, "' must contain one probability per visit, summing to 1")
  rev(cumsum(rev(p)))
}

.spec_rc_cov <- function(t, s2i, s01, s2s, s2e) {
  s2i + outer(t, t, "+") * s01 + outer(t, t) * s2s + diag(s2e, length(t))
}

.spec_slope_design <- function(groups.active) {
  force(groups.active)
  function(time, visit, group) {
    a <- as.numeric(groups.active[group])
    cbind("(Intercept)" = 1, time = time, active = a, "active:time" = a * time)
  }
}

.spec_cell_design <- function(K, groups.active, baseline.shared = FALSE) {
  force(K); force(groups.active); force(baseline.shared)
  function(time, visit, group) {
    a <- as.numeric(groups.active[group])
    V <- outer(visit, seq_len(K), "==") * 1
    if (baseline.shared) {
      X <- cbind(V, a * V[, -1L, drop = FALSE])
      colnames(X) <- c(paste0("visit", seq_len(K)), paste0("trt_visit", seq_len(K)[-1L]))
    } else {
      X <- cbind(V, a * V)
      colnames(X) <- c(paste0("visit", seq_len(K)), paste0("active:visit", seq_len(K)))
    }
    X
  }
}

.spec_diggle <- function(a) {
  a <- .spec_args(a, c("t", "sigma2", "R"))
  t <- .spec_check_times(a$t)
  K <- length(t)
  sigma2 <- if (is.null(a$sigma2)) 1 else a$sigma2
  R <- a$R
  if (is.null(R)) stop("'R' is required")
  if (is.null(dim(R))) R <- matrix(R, K, K) + diag(1 - R, K)
  list(times = t, groups = c("control", "active"),
       design = .spec_slope_design(c(control = 0, active = 1)),
       covariance = list(sigma2 * R, sigma2 * R), retention = list(rep(1, K), rep(1, K)),
       allocation = c(0.5, 0.5), contrast = c("active:time" = 1),
       time.dependent = TRUE, random = NULL, baseline = FALSE)
}

.spec_random_slope <- function(a, method) {
  a <- .spec_args(a, c("t", "lambda", "sig2.int", "sig2.s", "sig.b0b1", "sig2.e",
                       "sig2.int_2", "sig2.s_2", "sig.b0b1_2", "sig2.e_2", "p", "p_2"))
  t <- .spec_check_times(a$t)
  K <- length(t)
  lambda <- if (is.null(a$lambda)) 1 else a$lambda
  if (is.null(a$sig2.s) || is.null(a$sig2.e)) stop("'sig2.s' and 'sig2.e' are required")
  d <- function(x, y) if (is.null(x)) y else x
  s2i <- d(a$sig2.int, 0); s01 <- d(a$sig.b0b1, 0)
  r1 <- .spec_pattern_retention(a$p, K, "p")
  r2 <- .spec_pattern_retention(d(a$p_2, a$p), K, "p_2")
  if ((r1[K] < 1 || r2[K] < 1) && (is.null(a$sig2.int) || is.null(a$sig.b0b1)))
    stop("'sig2.int' and 'sig.b0b1' are required with dropout")
  V1 <- .spec_rc_cov(t, s2i, s01, a$sig2.s, a$sig2.e)
  V2 <- .spec_rc_cov(t, d(a$sig2.int_2, s2i), d(a$sig.b0b1_2, s01),
                     d(a$sig2.s_2, a$sig2.s), d(a$sig2.e_2, a$sig2.e))
  active <- c(control = 0, active = 1)
  if (method == "edland") {
    design <- .spec_slope_design(active)
    contrast <- c("active:time" = 1)
  } else {
    design <- .spec_cell_design(K, active)
    contrast <- stats::setNames(c(1, -1), paste0("active:visit", c(K, 1)))
  }
  list(times = t, groups = c("control", "active"), design = design,
       covariance = list(V2, V1), retention = list(r2, r1),
       allocation = c(1, lambda) / (1 + lambda), contrast = contrast,
       time.dependent = method == "edland",
       random = if (method == "edland") "slope" else NULL, baseline = FALSE)
}

.spec_hu <- function(a) {
  a <- .spec_args(a, c("t", "lambda", "sig2.i", "cor.s.i", "sig2.s", "sig2.e", "p"))
  if (is.null(a$cor.s.i) || is.null(a$sig2.e)) stop("'cor.s.i' and 'sig2.e' are required")
  s2i <- if (is.null(a$sig2.i)) 0 else a$sig2.i
  s2s <- if (is.null(a$sig2.s)) 0 else a$sig2.s
  spec <- .spec_random_slope(list(t = a$t, lambda = a$lambda, sig2.int = s2i, sig2.s = s2s,
                          sig.b0b1 = a$cor.s.i * sqrt(s2i * s2s), sig2.e = a$sig2.e,
                          p = a$p), "edland")
  # Hu, Mackey and Thomas assume a common (randomized) intercept.
  spec$design <- function(time, visit, group) {
    a <- as.numeric(group == 2L)
    cbind("(Intercept)" = 1, time = time, "active:time" = a * time)
  }
  spec
}

.spec_power_mmrm <- function(a) {
  a <- .spec_args(a, c("Ra", "ra", "sigmaa", "Rb", "rb", "sigmab", "lambda", "times"))
  Ra <- a$Ra
  if (!is.matrix(Ra)) stop("'Ra' must be a correlation matrix")
  K <- nrow(Ra)
  d <- function(x, y) if (is.null(x)) y else x
  Rb <- d(a$Rb, Ra); ra <- a$ra; rb <- d(a$rb, ra)
  if (is.null(a$sigmaa) || is.null(ra)) stop("'sigmaa' and 'ra' are required")
  sb <- d(a$sigmab, a$sigmaa)
  lambda <- d(a$lambda, 1)
  times <- .spec_check_times(d(a$times, seq_len(K)), "times")
  if (length(times) != K) stop("'times' must match the visits in 'Ra'")
  list(times = times, groups = c("control", "active"),
       design = .spec_cell_design(K, c(control = 0, active = 1)),
       covariance = list(sb^2 * Rb, a$sigmaa^2 * Ra), retention = list(rb, ra),
       allocation = c(1, lambda) / (1 + lambda),
       contrast = stats::setNames(1, paste0("active:visit", K)),
       time.dependent = FALSE, random = NULL, baseline = FALSE)
}

.spec_power_mmrm_ar1 <- function(a) {
  a <- .spec_args(a, c("rho", "ra", "sigmaa", "rb", "sigmab", "lambda", "times"))
  times <- if (is.null(a$times)) seq_along(a$ra) else a$times
  R <- a$rho^abs(outer(times, times, "-"))
  .spec_power_mmrm(list(Ra = R, ra = a$ra, sigmaa = a$sigmaa, rb = a$rb,
                        sigmab = a$sigmab, lambda = a$lambda, times = times))
}

.spec_clda <- function(a, spline) {
  a <- .spec_args(a, c("times", "covariance", "retention", "allocation",
                       if (spline) "basis"))
  times <- .spec_check_times(a$times, "times")
  K <- length(times)
  cov <- a$covariance
  if (is.null(cov)) stop("'covariance' is required")
  if (!is.list(cov)) cov <- list(cov, cov)
  ret <- a$retention
  if (is.null(ret)) ret <- rep(1, K)
  if (!is.list(ret)) ret <- list(ret, ret)
  alloc <- if (is.null(a$allocation)) c(0.5, 0.5) else a$allocation
  if (spline) {
    basis <- a$basis
    if (is.null(basis)) stop("'basis' is required")
    nominal <- clda.design(times, basis)
    design <- function(time, visit, group) {
      act <- as.numeric(group == 2L)
      X <- cbind("(Intercept)" = 1, as.matrix(spline.clda.columns(basis, time, act)))
      X
    }
  } else {
    nominal <- clda.design(times)
    design <- .spec_cell_design(K, c(control = 0, active = 1), baseline.shared = TRUE)
  }
  list(times = times, groups = c("control", "active"), design = design,
       covariance = cov, retention = ret, allocation = alloc,
       contrast = nominal$contrast[nominal$contrast != 0],
       time.dependent = spline, random = NULL, baseline = TRUE)
}

.spec_liu_liang <- function(a) {
  a <- .spec_args(a, c("u", "v", "sigma2", "R", "R.list", "Pi", "times"))
  u <- a$u; v <- a$v
  if (!is.list(u) || !is.list(v) || length(u) != length(v) || !length(u))
    stop("'u' and 'v' must be nonempty lists of the same length")
  u <- lapply(u, as.matrix); v <- lapply(v, as.matrix)
  if (any(vapply(u, ncol, 1L) != 1L)) stop("simulation requires a scalar effect: 'u' must have one column")
  K <- unique(c(vapply(u, nrow, 1L), vapply(v, nrow, 1L)))
  if (length(K) != 1L) stop("all covariate types must have the same number of visits")
  G <- length(u)
  sigma2 <- if (is.null(a$sigma2)) 1 else a$sigma2
  if (sum(!is.null(a$R), !is.null(a$R.list)) != 1L) stop("exactly one of 'R' or 'R.list' is required")
  Rl <- if (is.null(a$R)) a$R.list else rep(list(a$R), G)
  Rl <- lapply(Rl, function(R) if (is.null(dim(R))) matrix(R, K, K) + diag(1 - R, K) else R)
  Pi <- if (is.null(a$Pi)) rep(1 / G, G) else a$Pi
  X <- lapply(seq_len(G), function(i) {
    m <- cbind(u[[i]], v[[i]])
    colnames(m) <- c("u", paste0("v", seq_len(ncol(v[[i]]))))
    m
  })
  times <- if (is.null(a$times)) seq_len(K) else a$times
  list(times = .spec_check_times(times, "times"), groups = paste0("type", seq_len(G)),
       design = function(time, visit, group) {
         out <- matrix(0, length(visit), ncol(X[[1]]), dimnames = list(NULL, colnames(X[[1]])))
         for (g in unique(group)) out[group == g, ] <- X[[g]][visit[group == g], , drop = FALSE]
         out
       },
       covariance = lapply(Rl, function(R) sigma2 * R), retention = rep(list(rep(1, K)), G),
       allocation = Pi, contrast = c(u = 1), time.dependent = FALSE, random = NULL,
       baseline = FALSE)
}

.spec_custom <- function(a) {
  a <- .spec_args(a, c("times", "design", "covariance", "contrast", "retention",
                       "allocation", "groups", "random", "baseline"))
  times <- .spec_check_times(a$times, "times")
  if (!is.function(a$design)) stop("'design' must be a function(time, visit, group)")
  groups <- if (is.null(a$groups)) c("control", "active") else a$groups
  G <- length(groups)
  cov <- a$covariance
  if (!is.list(cov)) cov <- rep(list(cov), G)
  ret <- if (is.null(a$retention)) rep(1, length(times)) else a$retention
  if (!is.list(ret)) ret <- rep(list(ret), G)
  list(times = times, groups = groups, design = a$design, covariance = cov,
       retention = ret, allocation = if (is.null(a$allocation)) rep(1 / G, G) else a$allocation,
       contrast = a$contrast, time.dependent = TRUE, random = a$random,
       baseline = isTRUE(a$baseline))
}

.spec_nominal <- function(spec) {
  K <- length(spec$times)
  lapply(seq_along(spec$groups), function(g)
    spec$design(spec$times, seq_len(K), rep(g, K)))
}

.spec_finish <- function(spec, beta, effect) {
  K <- length(spec$times); G <- length(spec$groups)
  if (length(spec$covariance) != G || length(spec$retention) != G || length(spec$allocation) != G)
    stop("covariance, retention, and allocation must have one entry per group")
  X <- .spec_nominal(spec)
  cols <- colnames(X[[1]])
  if (is.null(cols) || anyDuplicated(cols)) stop("design columns must have unique names")
  if (is.null(names(spec$contrast)) || !all(names(spec$contrast) %in% cols))
    stop("'contrast' must be named by design columns")
  cvec <- stats::setNames(numeric(length(cols)), cols)
  cvec[names(spec$contrast)] <- spec$contrast
  spec$contrast <- cvec
  info <- design.information(X, spec$covariance, spec$retention, spec$allocation, cvec)
  align <- function(x, what) {
    out <- stats::setNames(numeric(length(cols)), cols)
    if (is.null(x)) return(out)
    if (is.null(names(x)) || !all(names(x) %in% cols)) stop("'", what, "' must be named by design columns")
    out[names(x)] <- x
    out
  }
  spec$beta <- align(beta, "beta")
  if (is.null(effect)) effect <- cvec / sum(cvec^2)
  effect <- align(effect, "effect")
  if (abs(sum(cvec * effect)) < 1e-12) stop("'effect' has no component along the contrast")
  spec$effect <- effect / sum(cvec * effect)
  spec$chol <- lapply(spec$covariance, chol)
  spec$A <- info$variance.factor
  structure(spec, class = "longpower.spec")
}

#' @export
print.longpower.spec <- function(x, ...) {
  cat("longpower simulation specification (", x$method, ")\n", sep = "")
  cat("  visits:", format(signif(x$times, 4)), "\n")
  cat("  groups:", paste0(x$groups, " (", format(round(x$allocation, 3)), ")", collapse = ", "), "\n")
  cat("  final retention:", paste(vapply(x$retention, function(r) format(round(r[length(r)], 3)), ""), collapse = ", "), "\n")
  nz <- x$contrast[x$contrast != 0]
  cat("  contrast:", paste0(format(signif(nz, 4)), "*", names(nz), collapse = " + "), "\n")
  cat("  variance factor A (Var = A/N):", format(signif(x$A, 6)), "\n")
  invisible(x)
}


# ---------------------------------------------------------------------------
# Simulation

#' Simulate power for a longpower design by repeated refits
#'
#' Generate trials from a \code{\link{longpower.spec}}, apply monotone
#' dropout, fit one or more analyses to each trial, and summarize empirical
#' power, Type I error, bias, standard-error calibration, coverage, and
#' failures next to the analytic (expected-information) prediction.
#'
#' Each replicate uses its own L'Ecuyer-CMRG stream derived from \code{seed},
#' so the simulated trials do not depend on the number of workers or the chunk
#' size. Fitted estimates can differ in the last few digits between the main
#' session and workers, which run single-threaded BLAS. Within a replicate the
#' same participants (residuals, dropout uniforms, and visit times) are used
#' for every sample size, effect size, and analysis (common random numbers),
#' and smaller trials are prefixes of larger ones. Group sizes are fixed at
#' \code{N * allocation}, rounded by largest remainder. The caller's random
#' number state is restored on exit.
#'
#' Analyses are given by engine name, or as a list with elements
#' \code{engine} and \code{spec} to fit a different mean model (for example a
#' spline analysis of data generated under a categorical specification):
#' \describe{
#' \item{\code{"oracle"}}{generalized least squares with the true covariance
#'   (closed form; no packages needed). Checks the design and dropout parts
#'   of the analytic approximation only.}
#' \item{\code{"mmrm"}}{\code{mmrm::mmrm()} with unstructured covariance by
#'   visit (separate by group if the specification's covariances differ),
#'   Satterthwaite degrees of freedom.}
#' \item{\code{"lmer"}}{\code{lme4::lmer()} with random intercepts and slopes
#'   in time (REML); Wald z.}
#' \item{\code{"mmrm.adjusted"}}{for specifications with a baseline visit:
#'   \code{mmrm} of postbaseline change on group-by-visit and
#'   baseline-by-visit, contrast at the last visit.}
#' \item{a function}{\code{function(data, spec)} returning a vector with
#'   \code{estimate}, \code{se}, and optionally \code{df}. \code{data} has
#'   columns \code{id}, \code{group}, \code{visit} (factor), \code{time},
#'   \code{y}, and the design columns (as \code{.x1}, \code{.x2}, ...; the
#'   names are in \code{attr(data, "design.names")}).}
#' }
#'
#' The primary test is a Wald z-test (two-sided unless
#' \code{alternative = "one.sided"}, then in the direction of \code{delta}).
#' Where degrees of freedom are available a t-test is also reported.
#' Unconditional power counts failed fits as non-rejections. The analytic
#' prediction uses the analysis specification's contrast with the generating
#' covariance, retention, and allocation, and is reported with the package's
#' dominant-tail convention and for the exact two-sided test (which has
#' rejection rate \code{sig.level} at \code{delta = 0}). It assumes the
#' analysis contrast estimates \code{delta} and MCAR dropout following the
#' specification's retention.
#'
#' @param spec a \code{\link{longpower.spec}}.
#' @param N total randomized sample sizes.
#' @param delta treatment effects on the contrast scale; include 0 for Type I
#' error.
#' @param B number of replicates.
#' @param analysis analyses to fit (see Details); a character vector or a
#' named list.
#' @param sig.level significance level.
#' @param alternative \code{"two.sided"} or \code{"one.sided"}.
#' @param mean optional \code{function(time, visit, group, delta)} giving the
#' true mean for each row, to study mean-model misspecification. Defaults to
#' the specification's design times \code{beta + delta * effect}.
#' @param estimand optional \code{function(delta)} giving the true value of
#' the target contrast when \code{mean} is supplied (default: \code{delta}).
#' One target applies to every analysis. With \code{visit.times}, analyses
#' indexed by nominal visit and analyses on actual time can target different
#' quantities (the mean at the nominal visit versus the value at the exact
#' scheduled time); score each against its own target from \code{replicates},
#' as \code{inst/simulation/clda-scenarios.R} does.
#' @param dropout optional \code{function(y, u, group, time)} returning each
#' participant's last observed visit (0 to K), given the complete outcome
#' matrix \code{y}, a matrix of independent uniforms \code{u}, the group
#' index, and the visit-time matrix. Defaults to MCAR monotone loss from the
#' specification's retention (\code{last = sum(u[, 1] < retention)}).
#' @param visit.times optional \code{function(n, times)} returning an
#' \code{n} by K matrix of actual visit times (for off-schedule visits).
#' Covariance stays indexed by nominal visit.
#' @param seed integer seed for the replicate streams.
#' @param cores number of PSOCK workers (default 1). Parallel runs need the
#' installed package; BLAS and OpenMP threads are set to 1 in workers.
#' @param cl optional existing cluster to use instead of \code{cores}.
#' @param chunk replicates per chunk (the unit of parallel work and of
#' saved output).
#' @param out.dir optional directory for resumable chunk files. An existing
#' directory with the same settings is resumed.
#' @param keep.data keep generated data sets in the result (for checking;
#' memory heavy). Each is a long data frame (after dropout) with attributes
#' \code{replicate}, \code{N}, \code{delta}, and \code{last} (each
#' participant's last observed visit).
#' @return An object of class \code{"power.simulation"} with
#' \code{summary} (one row per sample size, effect, and analysis),
#' \code{replicates} (one row per fit), and the settings.
#' @seealso \code{\link{longpower.spec}}, \code{\link{design.information}}
#' @examples
#' t <- seq(0, 1.5, 0.25)
#' spec <- longpower.spec("edland", t = t, sig2.s = 24, sig2.e = 10,
#'                        sig2.int = 55, sig.b0b1 = 0.8 * sqrt(55 * 24),
#'                        p = c(rep(0, 6), 1))
#' # Known-covariance GLS: fast, checks the design part of the approximation
#' sim <- power.simulate(spec, N = 200, delta = c(0, 1.5), B = 50,
#'                       analysis = "oracle", seed = 1)
#' sim
#' \donttest{
#' # Refit the model the analytic method assumes (random slopes)
#' sim2 <- power.simulate(spec, N = 200, delta = 1.5, B = 20,
#'                        analysis = "lmer", seed = 1)
#' sim2$summary
#' }
#' @export
power.simulate <- function(spec, N, delta, B = 100, analysis = "oracle",
  sig.level = 0.05, alternative = c("two.sided", "one.sided"),
  mean = NULL, estimand = NULL, dropout = NULL, visit.times = NULL,
  seed = 1L, cores = 1L, cl = NULL, chunk = 10L, out.dir = NULL,
  keep.data = FALSE)
{
  if (!inherits(spec, "longpower.spec")) stop("'spec' must come from longpower.spec()")
  alternative <- match.arg(alternative)
  if (!is.numeric(N) || !length(N) || any(!is.finite(N)) || any(N < 2))
    stop("'N' must be total sample sizes of at least 2")
  if (!is.numeric(delta) || !length(delta) || any(!is.finite(delta)))
    stop("'delta' must be finite")
  if (!is.numeric(B) || length(B) != 1L || B < 1) stop("'B' must be a positive count")
  B <- as.integer(B); chunk <- as.integer(max(1L, min(chunk, B)))
  if (!is.numeric(sig.level) || length(sig.level) != 1L || sig.level <= 0 || sig.level >= 1)
    stop("'sig.level' must be in (0, 1)")
  if (!is.null(mean) && !is.function(mean)) stop("'mean' must be a function")
  if (!is.null(dropout) && !is.function(dropout)) stop("'dropout' must be a function")
  if (!is.null(visit.times) && !is.function(visit.times)) stop("'visit.times' must be a function")
  analysis <- .sim_analyses(analysis, spec)
  needs <- unique(unlist(lapply(analysis, `[[`, "package")))
  for (p in needs) if (!requireNamespace(p, quietly = TRUE))
    stop("package '", p, "' is required for the requested analysis")
  N <- sort(unique(as.integer(round(N))))
  settings <- list(spec = spec, N = N, delta = delta, B = B, analysis = analysis,
                   sig.level = sig.level, alternative = alternative, mean = mean,
                   estimand = estimand, dropout = dropout, visit.times = visit.times,
                   keep.data = keep.data)
  fingerprint <- list(times = spec$times, covariance = spec$covariance,
    retention = spec$retention, allocation = spec$allocation, contrast = spec$contrast,
    beta = spec$beta, effect = spec$effect, N = N, delta = delta,
    analysis = names(analysis), sig.level = sig.level, alternative = alternative,
    seed = seed, chunk = chunk, custom = c(!is.null(mean), !is.null(dropout), !is.null(visit.times)))
  seeds <- .sim_seeds(seed, B)
  .sim_restore_rng(environment())
  chunks <- split(seq_len(B), ceiling(seq_len(B) / chunk))
  files <- NULL
  if (!is.null(out.dir)) {
    dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
    cfg <- file.path(out.dir, "settings.rds")
    if (file.exists(cfg)) {
      old <- readRDS(cfg)
      if (!isTRUE(all.equal(old, fingerprint)))
        stop("'out.dir' holds results for different settings; use a new directory")
    } else saveRDS(fingerprint, cfg)
    files <- file.path(out.dir, sprintf("chunk-%05d.rds", seq_along(chunks)))
  }
  # A stored chunk can be shorter than this call's, after a run with another 'B'.
  stored <- function(i) {
    if (!file.exists(files[i])) return(FALSE)
    old <- readRDS(files[i])
    all(chunks[[i]] %in% old$fits$replicate) && !(keep.data && is.null(old$data))
  }
  todo <- if (is.null(files)) seq_along(chunks) else
    which(!vapply(seq_along(chunks), stored, logical(1)))
  run.chunk <- function(i) {
    res <- lapply(chunks[[i]], function(r) .sim_replicate(settings, r, seeds[[r]]))
    out <- list(fits = do.call(rbind, lapply(res, `[[`, "fits")),
                data = if (keep.data) unlist(lapply(res, `[[`, "data"), recursive = FALSE))
    if (!is.null(files)) saveRDS(out, files[i])
    out
  }
  started <- Sys.time()
  if (length(todo)) {
    if (is.null(cl) && cores > 1L) {
      old <- Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                          "VECLIB_MAXIMUM_THREADS"), unset = NA)
      Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1,
                 VECLIB_MAXIMUM_THREADS = 1)
      cl <- parallel::makePSOCKcluster(as.integer(cores))
      for (v in names(old)) if (is.na(old[[v]])) Sys.unsetenv(v) else
        do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
      on.exit(parallel::stopCluster(cl), add = TRUE)
    }
    if (!is.null(cl)) {
      parallel::clusterCall(cl, function(p) {
        Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
        for (q in c("longpower", p)) suppressPackageStartupMessages(loadNamespace(q))
        NULL
      }, needs)
      new <- parallel::parLapplyLB(cl, todo, run.chunk)
    } else new <- lapply(todo, run.chunk)
  }
  results <- if (is.null(files)) new else lapply(files, readRDS)
  fits <- do.call(rbind, lapply(results, `[[`, "fits"))
  fits <- fits[fits$replicate <= B, ]
  rownames(fits) <- NULL
  data <- if (keep.data) Filter(function(x) attr(x, "replicate") <= B,
    unlist(lapply(results, `[[`, "data"), recursive = FALSE))
  structure(list(summary = .sim_summary(fits, settings), replicates = fits,
                 data = data,
                 settings = settings[c("N", "delta", "B", "sig.level", "alternative")],
                 spec = spec, analysis = names(analysis), seed = seed,
                 minutes = as.numeric(difftime(Sys.time(), started, units = "mins"))),
            class = "power.simulation")
}

.sim_restore_rng <- function(env) {
  kind <- RNGkind()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  do.call(on.exit, list(substitute({
    RNGkind(kind[1], kind[2], kind[3])
    if (had) assign(".Random.seed", old, envir = globalenv()) else
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
  }, list(kind = kind, had = had, old = old)), add = TRUE), envir = env)
}

.sim_seeds <- function(seed, B) {
  old.kind <- RNGkind()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    RNGkind(old.kind[1], old.kind[2], old.kind[3])
    if (had) assign(".Random.seed", old, envir = globalenv()) else
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
  })
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  s <- get(".Random.seed", envir = globalenv())
  out <- vector("list", B)
  for (r in seq_len(B)) {
    s <- parallel::nextRNGStream(s)
    out[[r]] <- s
  }
  out
}

.sim_analyses <- function(analysis, spec) {
  if (is.function(analysis)) analysis <- list(custom = analysis)
  if (is.character(analysis)) analysis <- stats::setNames(as.list(analysis), analysis)
  if (!is.list(analysis) || !length(analysis)) stop("'analysis' must name at least one analysis")
  if (is.null(names(analysis)) || any(!nzchar(names(analysis))) || anyDuplicated(names(analysis)))
    stop("analyses must have unique names")
  lapply(analysis, function(a) {
    if (is.character(a) || is.function(a)) a <- list(engine = a)
    if (is.null(a$spec)) a$spec <- spec
    if (!inherits(a$spec, "longpower.spec")) stop("an analysis 'spec' must come from longpower.spec()")
    if (!isTRUE(all.equal(a$spec$times, spec$times)) ||
        length(a$spec$groups) != length(spec$groups))
      stop("an analysis specification must have the same visits and groups")
    e <- a$engine
    if (is.character(e)) {
      e <- match.arg(e, c("oracle", "mmrm", "lmer", "mmrm.adjusted"))
      if (e == "mmrm.adjusted" && !isTRUE(a$spec$baseline))
        stop("'mmrm.adjusted' requires a specification with a baseline visit (clda, spline.clda)")
      a$package <- switch(e, mmrm = , mmrm.adjusted = "mmrm", lmer = "lme4", character(0))
    } else if (!is.function(e)) stop("each analysis engine must be a name or a function")
    else a$package <- character(0)
    a$engine <- e
    # Expected-information prediction for this analysis under the generating model.
    X <- .spec_nominal(a$spec)
    if (identical(e, "mmrm.adjusted")) {
      cd <- clda.design(spec$times)
      X <- cd[c("control", "active")]; cvec <- cd$contrast
    } else cvec <- a$spec$contrast
    a$A <- design.information(X, spec$covariance, spec$retention, spec$allocation, cvec)$variance.factor
    a
  })
}

.sim_counts <- function(N, allocation) {
  raw <- N * allocation
  n <- floor(raw)
  extra <- N - sum(n)
  if (extra > 0) n[order(raw - n, decreasing = TRUE)[seq_len(extra)]] <-
    n[order(raw - n, decreasing = TRUE)[seq_len(extra)]] + 1
  n
}

.sim_replicate <- function(settings, r, stream) {
  spec <- settings$spec
  K <- length(spec$times); G <- length(spec$groups)
  # The caller (power.simulate) restores the user's random number state.
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", stream, envir = globalenv())
  nmax <- .sim_counts(max(settings$N), spec$allocation)
  # Latent quantities shared across N, delta, and analyses.
  lat <- lapply(seq_len(G), function(g) {
    n <- nmax[g]
    list(Z = matrix(stats::rnorm(n * K), n, K) %*% spec$chol[[g]],
         U = matrix(stats::runif(n * K), n, K))
  })
  for (g in seq_len(G)) {
    lat[[g]]$T <- if (is.null(settings$visit.times))
      matrix(spec$times, nmax[g], K, byrow = TRUE) else {
        tt <- settings$visit.times(nmax[g], spec$times)
        if (!is.matrix(tt) || any(dim(tt) != c(nmax[g], K)))
          stop("'visit.times' must return an n by K matrix")
        tt
      }
  }
  out <- list(); data.out <- list()
  for (Nn in settings$N) {
    n <- .sim_counts(Nn, spec$allocation)
    for (d in settings$delta) {
      dat <- .sim_data(settings, lat, n, d)
      target <- if (is.null(settings$estimand)) d else settings$estimand(d)
      for (nm in names(settings$analysis)) {
        f <- .sim_fit(settings$analysis[[nm]], dat, spec)
        out[[length(out) + 1L]] <- data.frame(replicate = r, N = Nn, delta = d,
          analysis = nm, status = f$status, estimate = f$estimate, se = f$se,
          df = f$df, target = target, A = settings$analysis[[nm]]$A,
          randomized = Nn, analyzed = length(unique(dat$id)), rows = nrow(dat),
          completers = sum(attr(dat, "last") == K), seconds = f$seconds,
          warning = f$warning, stringsAsFactors = FALSE)
      }
      if (isTRUE(settings$keep.data)) {
        attr(dat, "replicate") <- r; attr(dat, "N") <- Nn; attr(dat, "delta") <- d
        data.out[[length(data.out) + 1L]] <- dat
      }
    }
  }
  list(fits = do.call(rbind, out), data = data.out)
}

.sim_data <- function(settings, lat, n, d) {
  spec <- settings$spec
  K <- length(spec$times)
  rows <- list(); last.all <- integer(0); start <- 0L
  for (g in seq_along(n)) {
    if (n[g] == 0) next
    idx <- seq_len(n[g])
    Tm <- lat[[g]]$T[idx, , drop = FALSE]
    time <- as.vector(t(Tm)); visit <- rep(seq_len(K), n[g]); grp <- rep(g, n[g] * K)
    mu <- if (is.null(settings$mean)) {
      drop(spec$design(time, visit, grp) %*% (spec$beta + d * spec$effect))
    } else settings$mean(time, visit, grp, d)
    Y <- matrix(mu, n[g], K, byrow = TRUE) + lat[[g]]$Z[idx, , drop = FALSE]
    U <- lat[[g]]$U[idx, , drop = FALSE]
    last <- if (is.null(settings$dropout)) {
      rowSums(outer(U[, 1], spec$retention[[g]], "<"))
    } else as.integer(settings$dropout(Y, U, g, Tm))
    if (length(last) != n[g] || any(last < 0 | last > K)) stop("'dropout' must return last visits in 0..K")
    keep <- as.vector(t(outer(last, seq_len(K), ">=")))
    rows[[g]] <- data.frame(id = rep(start + idx, each = K)[keep], group = grp[keep],
                            visit = visit[keep], time = time[keep],
                            y = as.vector(t(Y))[keep])
    last.all <- c(last.all, last); start <- start + n[g]
  }
  dat <- do.call(rbind, rows)
  attr(dat, "last") <- last.all
  attr(dat, "nominal") <- is.null(settings$visit.times)
  dat
}

.sim_fit <- function(a, dat, gen) {
  t0 <- proc.time()[["elapsed"]]
  warn <- character(0)
  res <- tryCatch(withCallingHandlers(.sim_engine(a, dat, gen), warning = function(w) {
    warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) structure(list(msg = conditionMessage(e)), class = "sim.error"))
  secs <- proc.time()[["elapsed"]] - t0
  w <- if (length(warn)) paste(unique(warn), collapse = " | ") else NA_character_
  if (inherits(res, "sim.error"))
    return(list(status = "error", estimate = NA_real_, se = NA_real_, df = NA_real_,
                seconds = secs, warning = paste(c(res$msg, stats::na.omit(w)), collapse = " | ")))
  est <- unname(res[["estimate"]]); se <- unname(res[["se"]])
  df <- if ("df" %in% names(res)) unname(res[["df"]]) else NA_real_
  ok <- length(est) == 1L && length(se) == 1L && is.finite(est) && is.finite(se) && se > 0
  list(status = if (ok) "ok" else "invalid", estimate = if (ok) est else NA_real_,
       se = if (ok) se else NA_real_, df = if (ok) df else NA_real_, seconds = secs, warning = w)
}

.sim_design_data <- function(dat, spec) {
  X <- spec$design(dat$time, dat$visit, dat$group)
  nm <- colnames(X)
  colnames(X) <- paste0(".x", seq_along(nm))
  out <- cbind(dat, X)
  out$id <- factor(out$id)
  out$visit <- factor(out$visit, levels = seq_along(spec$times))
  attr(out, "design.names") <- stats::setNames(nm, colnames(X))
  out
}

.sim_engine <- function(a, dat, gen) {
  spec <- a$spec; e <- a$engine
  cvec <- spec$contrast
  if (is.function(e)) return(e(.sim_design_data(dat, spec), spec))
  if (e == "oracle") {
    K <- length(spec$times)
    p <- length(cvec)
    info <- matrix(0, p, p); score <- numeric(p)
    X <- spec$design(dat$time, dat$visit, dat$group)
    if (isTRUE(attr(dat, "nominal"))) {
      # Nominal times: participants with the same group and last visit share
      # design rows, so accumulate by pattern.
      first <- !duplicated(dat$id)
      size <- tabulate(match(dat$id, unique(dat$id)))
      pat <- paste(dat$group[first], size)
      for (k in unique(pat)) {
        who <- unique(dat$id)[pat == k]
        rows <- which(dat$id %in% who)
        g <- dat$group[rows[1]]; m <- size[pat == k][1]
        Xi <- X[rows[seq_len(m)], , drop = FALSE]
        W <- chol2inv(chol(gen$covariance[[g]][seq_len(m), seq_len(m), drop = FALSE]))
        XtW <- crossprod(Xi, W)
        info <- info + length(who) * XtW %*% Xi
        score <- score + XtW %*% rowSums(matrix(dat$y[rows], m))
      }
      ids <- list()
    } else ids <- split(seq_len(nrow(dat)), dat$id)
    for (rows in ids) {
      g <- dat$group[rows[1]]; v <- dat$visit[rows]
      Xi <- X[rows, , drop = FALSE]
      W <- chol2inv(chol(gen$covariance[[g]][v, v, drop = FALSE]))
      XtW <- crossprod(Xi, W)
      info <- info + XtW %*% Xi
      score <- score + XtW %*% dat$y[rows]
    }
    Q <- qr(info)
    if (Q$rank < p) stop("the analysis contrast is not identified in this trial")
    b <- qr.coef(Q, score)
    est <- sum(cvec * b)
    return(c(estimate = est, se = sqrt(sum(cvec * qr.solve(Q, cvec))), df = Inf))
  }
  if (e == "mmrm.adjusted") {
    K <- length(spec$times)
    base <- dat[dat$visit == 1L, c("id", "y")]
    post <- dat[dat$visit > 1L, ]
    post$base <- base$y[match(post$id, base$id)]
    post <- post[!is.na(post$base), ]
    post$chg <- post$y - post$base
    post$A <- as.numeric(post$group == 2L)
    post$visit <- factor(post$visit, levels = 2:K)
    post$id <- factor(post$id)
    fit <- mmrm::mmrm(chg ~ A * visit + base * visit + us(visit | id), data = post)
    cf <- names(mmrm::component(fit, "beta_est"))
    cc <- stats::setNames(numeric(length(cf)), cf)
    cc["A"] <- 1; cc[paste0("A:visit", K)] <- 1
    r <- mmrm::df_1d(fit, cc)
    return(c(estimate = r$est, se = r$se, df = r$df))
  }
  d <- .sim_design_data(dat, spec)
  xs <- names(attr(d, "design.names"))
  cc <- stats::setNames(cvec, xs)
  if (e == "mmrm") {
    grouped <- length(unique(lapply(gen$covariance, unname))) > 1L
    if (grouped) d$grp <- factor(d$group)
    f <- stats::as.formula(paste("y ~ 0 +", paste(xs, collapse = " + "),
      if (grouped) "+ us(visit | grp / id)" else "+ us(visit | id)"))
    fit <- mmrm::mmrm(f, data = d)
    cf <- names(mmrm::component(fit, "beta_est"))
    if (!all(xs %in% cf)) stop("some design columns were not estimable")
    r <- mmrm::df_1d(fit, cc[cf])
    return(c(estimate = r$est, se = r$se, df = r$df))
  }
  if (e == "lmer") {
    f <- stats::as.formula(paste("y ~ 0 +", paste(xs, collapse = " + "), "+ (1 + time | id)"))
    fit <- lme4::lmer(f, data = d, REML = TRUE)
    b <- lme4::fixef(fit)
    if (!all(xs %in% names(b))) stop("some design columns were not estimable")
    V <- as.matrix(stats::vcov(fit))[xs, xs]
    return(c(estimate = sum(cc * b[xs]), se = sqrt(drop(t(cc) %*% V %*% cc)), df = NA_real_))
  }
  stop("unknown engine")
}

.sim_summary <- function(fits, settings) {
  alpha <- settings$sig.level
  two <- settings$alternative == "two.sided"
  q <- stats::qnorm(1 - if (two) alpha / 2 else alpha)
  key <- interaction(fits$N, fits$delta, fits$analysis, drop = TRUE, lex.order = TRUE)
  rows <- lapply(split(fits, key), function(x) {
    ok <- x$status == "ok"
    z <- x$estimate / x$se
    sgn <- if (x$delta[1] < 0) -1 else 1
    rej <- if (two) abs(z) > q else sgn * z > q
    rej[!ok] <- FALSE
    tq <- ifelse(is.finite(x$df), stats::qt(1 - if (two) alpha / 2 else alpha, pmax(x$df, 1)), NA)
    rt <- if (two) abs(z) > tq else sgn * z > tq
    B <- nrow(x); p <- mean(rej)
    e <- x$estimate[ok] - x$target[ok]
    cover <- abs(x$estimate[ok] - x$target[ok]) <= stats::qnorm(1 - alpha / 2) * x$se[ok]
    se.true <- sqrt(x$A[1] / x$N[1])
    m <- abs(x$delta[1]) / se.true
    data.frame(N = x$N[1], delta = x$delta[1], analysis = x$analysis[1], B = B,
      ok = sum(ok), failed = B - sum(ok), warnings = sum(!is.na(x$warning) & ok),
      power = p, mcse = sqrt(p * (1 - p) / B),
      power.ok = if (any(ok)) mean(rej[ok]) else NA_real_,
      power.upper = mean(rej | !ok),
      power.t = if (any(ok & is.finite(x$df))) mean(rt[ok & is.finite(x$df)]) else NA_real_,
      predicted = stats::pnorm(m - q),
      predicted.exact = if (two) stats::pnorm(m - q) + stats::pnorm(-m - q) else stats::pnorm(m - q),
      bias = if (any(ok)) mean(e) else NA_real_,
      bias.mcse = if (sum(ok) > 1) stats::sd(e) / sqrt(sum(ok)) else NA_real_,
      emp.sd = if (sum(ok) > 1) stats::sd(x$estimate[ok]) else NA_real_,
      mean.se = if (any(ok)) mean(x$se[ok]) else NA_real_,
      predicted.se = se.true,
      coverage = if (any(ok)) mean(cover) else NA_real_,
      completers = mean(x$completers / x$randomized),
      seconds = mean(x$seconds), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(match(out$analysis, names(settings$analysis)), out$N, out$delta), ]
  rownames(out) <- NULL
  out
}

#' @export
print.power.simulation <- function(x, digits = 3, ...) {
  cat("Power by repeated simulation:", x$settings$B, "replicates, seed", x$seed, "\n")
  cat("Specification:", x$spec$method, "  Analyses:", paste(x$analysis, collapse = ", "), "\n")
  s <- x$summary
  show <- data.frame(N = s$N, delta = s$delta, analysis = s$analysis,
    power = round(s$power, digits), mcse = round(s$mcse, digits),
    predicted = round(if (all(s$delta == 0)) s$predicted.exact else s$predicted, digits),
    exact = round(s$predicted.exact, digits),
    bias = signif(s$bias, digits), se.ratio = round(s$mean.se / s$emp.sd, digits),
    coverage = round(s$coverage, digits), failed = s$failed)
  print(show, row.names = FALSE)
  cat("Power counts failed fits as non-rejections. 'predicted' is the package's\n",
      "dominant-tail approximation; 'exact' is the two-sided normal power\n",
      "(equal to sig.level at delta = 0).\n", sep = "")
  invisible(x)
}

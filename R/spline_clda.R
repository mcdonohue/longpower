#' Natural cubic spline basis for constrained longitudinal data analysis
#'
#' Store a prespecified natural cubic spline basis in continuous time, centered
#' so that every basis function is zero at the time origin (baseline). The same
#' stored knots and boundaries are reused for pilot fitting, simulation,
#' design-information calculations, endpoint prediction, and contrasts. This
#' follows the spline mean structure of Donohue et al. (2023, Section 2.3).
#'
#' The basis is \eqn{b(t) = B(t) - B(t_0)}, where \eqn{B} is
#' \code{splines::ns(t, knots = knots, Boundary.knots = Boundary.knots)} and
#' \eqn{t_0} is \code{origin}. With \code{intercept = FALSE} (as here),
#' \code{ns()} has \code{length(knots) + 1} columns, so \code{df} in
#' \code{ns()} equals the number of basis columns, and \code{df - 1} is the
#' number of interior knots. The two-degree-of-freedom spline of Donohue et al.
#' (2023) therefore has one interior knot and two basis columns. \code{ns()}
#' is zero at its lower boundary, but not at an origin inside the boundaries;
#' the explicit centering enforces the baseline constraint either way.
#'
#' Knots must be chosen from the design (for example, planned visit times),
#' not recomputed from each dataset, arm, prediction row, or simulated trial.
#' A spline with no interior knots is linear in time.
#'
#' @param knots interior knots (possibly \code{numeric(0)}).
#' @param Boundary.knots two boundary knots.
#' @param origin baseline time at which the basis is zero.
#' @return An object of class \code{"spline.clda.basis"} with the knots,
#' boundaries, origin, the number of basis columns \code{q}, and the
#' uncentered basis at the origin.
#' @references Donohue MC, Langford O, Insel PS, van Dyck CH, Petersen RC,
#' Craft S, Sethuraman G, Raman R, Aisen PS (2023). Natural cubic splines for
#' the analysis of Alzheimer's clinical trials. \emph{Pharmaceutical
#' Statistics}, 22(3), 508-519. \doi{10.1002/pst.2285}
#' @seealso \code{\link{spline.clda.columns}}, \code{\link{clda.design}},
#' \code{\link{spline.clda.contrast}}, \code{\link{design.information}},
#' \code{vignette("spline-clda", package = "longpower")}
#' @examples
#' basis <- spline.clda.basis(knots = 0.75, Boundary.knots = c(0, 1.5))
#' spline.clda.columns(basis, time = c(0, 0.75, 1.5), active = c(0, 1, 1))
#' @export
spline.clda.basis <- function(knots, Boundary.knots, origin = 0) {
  if (missing(knots) || missing(Boundary.knots))
    stop("'knots' and 'Boundary.knots' must be prespecified")
  if (!is.numeric(knots) || any(!is.finite(knots)))
    stop("'knots' must be finite numeric values (possibly numeric(0))")
  if (!is.numeric(Boundary.knots) || length(Boundary.knots) != 2L ||
      any(!is.finite(Boundary.knots)) || Boundary.knots[1] >= Boundary.knots[2])
    stop("'Boundary.knots' must be two increasing finite values")
  knots <- sort(unname(knots))
  if (anyDuplicated(knots) || any(knots <= Boundary.knots[1] | knots >= Boundary.knots[2]))
    stop("interior knots must be distinct and strictly inside the boundaries")
  if (!is.numeric(origin) || length(origin) != 1L || !is.finite(origin))
    stop("'origin' must be a single finite time")
  B0 <- .longpower_ns(origin, knots, Boundary.knots)
  structure(list(knots = knots, Boundary.knots = unname(Boundary.knots),
    origin = origin, q = length(knots) + 1L, B0 = B0),
    class = "spline.clda.basis")
}

.longpower_ns <- function(time, knots, Boundary.knots) {
  B <- splines::ns(time, knots = knots, Boundary.knots = Boundary.knots)
  matrix(unclass(B)[, , drop = FALSE], nrow = length(time))
}

.longpower_check_basis <- function(basis) {
  if (!inherits(basis, "spline.clda.basis"))
    stop("'basis' must be created by spline.clda.basis()")
  invisible(basis)
}

# Centered basis b(t) = B(t) - B(origin).
.longpower_spline_values <- function(basis, time) {
  if (!is.numeric(time) || any(!is.finite(time)))
    stop("'time' must be finite numeric values")
  B <- .longpower_ns(time, basis$knots, basis$Boundary.knots)
  B - matrix(basis$B0, nrow(B), ncol(B), byrow = TRUE)
}

#' @rdname spline.clda.basis
#' @param x a \code{"spline.clda.basis"} object.
#' @param ... unused.
#' @method print spline.clda.basis
#' @export
print.spline.clda.basis <- function(x, ...) {
  cat("Natural cubic spline basis centered at time", format(x$origin), "\n")
  cat("  basis columns (ns df):", x$q, "\n")
  cat("  interior knots:", if (length(x$knots)) format(x$knots) else "none", "\n")
  cat("  boundary knots:", format(x$Boundary.knots), "\n")
  invisible(x)
}

#' Numeric design columns for spline cLDA
#'
#' Evaluate a stored \code{\link{spline.clda.basis}} at each record's actual
#' elapsed time, returning the centered basis columns and their products with
#' a numeric 0/1 treatment indicator. These columns give the mean model
#' \deqn{E\{Y_i(t)\} = \beta_0 + \sum_k \beta_k b_k(t) + A_i \sum_k \gamma_k
#' b_k(t),}{E Y(t) = b0 + sum_k beta_k b_k(t) + A sum_k gamma_k b_k(t),} with
#' a common intercept and no standalone treatment main effect, so the
#' treatment difference is zero at baseline. Use them as explicit numeric
#' columns in a model formula, for example
#' \code{y ~ ns1 + ns2 + trt_ns1 + trt_ns2 + us(visit | id)} with
#' \code{mmrm::mmrm()}, where \code{visit} is the nominal visit factor that
#' indexes the unstructured covariance.
#'
#' @param basis a \code{"spline.clda.basis"} object.
#' @param time actual elapsed time of each record.
#' @param active numeric or logical 0/1 treatment indicator for each record.
#' @return A data frame with columns \code{ns1, ..., nsq} and
#' \code{trt_ns1, ..., trt_nsq}.
#' @seealso \code{\link{spline.clda.basis}}, \code{\link{spline.clda.contrast}}
#' @examples
#' basis <- spline.clda.basis(knots = 0.75, Boundary.knots = c(0, 1.5))
#' spline.clda.columns(basis, time = c(0, 0.75, 1.5), active = 1)
#' @export
spline.clda.columns <- function(basis, time, active) {
  .longpower_check_basis(basis)
  b <- .longpower_spline_values(basis, time)
  if (is.logical(active)) active <- as.numeric(active)
  if (!is.numeric(active) || any(is.na(active)) || any(!active %in% c(0, 1)))
    stop("'active' must be a 0/1 treatment indicator")
  if (length(active) == 1L) active <- rep(active, length(time))
  if (length(active) != length(time))
    stop("'active' must have length 1 or the length of 'time'")
  out <- cbind(b, b * active)
  colnames(out) <- c(paste0("ns", seq_len(basis$q)), paste0("trt_ns", seq_len(basis$q)))
  as.data.frame(out)
}

#' Final-time treatment contrast for spline cLDA
#'
#' Build the scalar treatment contrast \eqn{\Delta(T) = \sum_k \gamma_k
#' b_k(T)}{Delta(T) = sum_k gamma_k b_k(T)} as the difference between the
#' active and control fixed-effect design rows at the same time \code{T}
#' (and the same covariate values, which cancel). This is generally not a
#' single interaction coefficient, and not an omnibus test of all spline
#' coefficients. Because the treatment difference is zero at baseline, it is
#' also the treatment difference in change from baseline.
#'
#' @param basis a \code{"spline.clda.basis"} object.
#' @param time the target time \code{T}.
#' @param coef.names optional coefficient names of a fitted model or design.
#' If supplied, the result is aligned to them, with zero weight on every
#' other coefficient, and every spline column must be present.
#' @return A named numeric contrast vector.
#' @seealso \code{\link{effective.sd}}, \code{\link{design.information}}
#' @examples
#' basis <- spline.clda.basis(knots = 0.75, Boundary.knots = c(0, 1.5))
#' spline.clda.contrast(basis, 1.5)
#' @export
spline.clda.contrast <- function(basis, time, coef.names = NULL) {
  .longpower_check_basis(basis)
  if (!is.numeric(time) || length(time) != 1L || !is.finite(time))
    stop("'time' must be a single target time")
  rows <- spline.clda.columns(basis, time = c(time, time), active = c(1, 0))
  contrast <- unlist(rows[1, ]) - unlist(rows[2, ])
  if (is.null(coef.names)) return(contrast)
  missing.names <- setdiff(names(contrast), coef.names)
  if (length(missing.names))
    stop("spline columns not among the coefficients: ",
         paste(missing.names, collapse = ", "))
  out <- stats::setNames(numeric(length(coef.names)), coef.names)
  out[names(contrast)] <- contrast
  out
}

#' Fixed-effect design rows for cLDA at nominal visits
#'
#' Control and active design matrices (one row per nominal visit) for either
#' categorical-time cLDA or spline cLDA, for use with
#' \code{\link{design.information}}.
#'
#' Categorical-time cLDA (\code{basis = NULL}; Donohue et al. 2023, Section
#' 2.1) has one mean per visit, shared by both arms, and active-arm effects at
#' postbaseline visits only, so there is no baseline treatment coefficient.
#' Spline cLDA has a common intercept, the centered basis columns, and their
#' products with treatment.
#'
#' @param times visit times, starting at baseline.
#' @param basis \code{NULL} for categorical time, or a
#' \code{"spline.clda.basis"} object evaluated at \code{times}.
#' @return A list with matrices \code{control} and \code{active}, and the
#' final-visit (or final-time) treatment contrast \code{contrast}.
#' @examples
#' clda.design(c(0, 0.5, 1))
#' clda.design(c(0, 0.5, 1), spline.clda.basis(numeric(0), c(0, 1)))
#' @export
clda.design <- function(times, basis = NULL) {
  if (!is.numeric(times) || length(times) < 2L || any(!is.finite(times)) ||
      any(diff(times) <= 0))
    stop("'times' must be at least two increasing visit times")
  K <- length(times)
  if (is.null(basis)) {
    effects <- rbind(rep(0, K - 1L), diag(K - 1L))
    control <- cbind(diag(K), matrix(0, K, K - 1L))
    active <- cbind(diag(K), effects)
    names <- c(paste0("visit", seq_len(K)), paste0("trt_visit", seq_len(K)[-1L]))
    contrast <- stats::setNames(c(rep(0, 2L * K - 2L), 1), names)
  } else {
    .longpower_check_basis(basis)
    if (!isTRUE(all.equal(times[1], basis$origin)))
      stop("the first visit time must equal the basis origin")
    control <- cbind(1, as.matrix(spline.clda.columns(basis, times, 0)))
    active <- cbind(1, as.matrix(spline.clda.columns(basis, times, 1)))
    names <- c("(Intercept)", colnames(control)[-1L])
    contrast <- c("(Intercept)" = 0, spline.clda.contrast(basis, times[K]))
  }
  dimnames(control) <- dimnames(active) <- list(NULL, names)
  if (any(abs(active[1, ] - control[1, ]) > 1e-12))
    stop("the treatment design is not zero at baseline")
  list(control = control, active = active, contrast = contrast)
}

#' Expected information for a scalar contrast under monotone dropout
#'
#' Compute the large-sample variance factor of a scalar treatment contrast for
#' a fixed visit schedule, a known (or plug-in) covariance indexed by nominal
#' visit, and outcome-independent monotone observation patterns:
#' \deqn{I_0 = \sum_g \pi_g \sum_k p_{gk} X_{gk}^T \Sigma_{gk}^{-1} X_{gk},
#' \qquad A = c^T I_0^{-1} c, \qquad \mathrm{Var}(\hat\Delta_N) \approx A/N,}{
#' I0 = sum_g pi_g sum_k p_gk X_gk' Sigma_gk^-1 X_gk, A = c' I0^-1 c,
#' Var(Delta_N) = A/N,} where \eqn{X_{gk}} and \eqn{\Sigma_{gk}} are the
#' design rows and covariance for visits \eqn{1, \dots, k}, and \eqn{p_{gk}} is
#' the probability that visit \eqn{k} is the last observed. This is the
#' generalized least squares information for the actual mean design,
#' including nuisance coefficients, so it applies to categorical-time cLDA,
#' spline cLDA, linear common-baseline models, and baseline-adjusted MMRM
#' (using the postbaseline design and the covariance conditional on
#' baseline).
#'
#' Participants with no observed visits (retention below 1 at the first
#' visit) contribute no information but remain in the randomized total
#' \eqn{N}. The calculation does not assess covariance estimation,
#' finite-sample degrees of freedom, convergence, or mean-model
#' misspecification; use simulation for those, and for irregular visit times
#' or outcome-dependent (MAR) dropout.
#'
#' @param design a list of design matrices, one per group (each with one row
#' per nominal visit and the same columns), for example from
#' \code{\link{clda.design}}; or a \code{\link{longpower.spec}}, in which
#' case the other arguments come from the specification.
#' @param covariance a covariance matrix over nominal visits, or a list with
#' one per group.
#' @param retention visit retention probabilities (nonincreasing, at most 1),
#' or a list with one vector per group. Defaults to complete follow-up.
#' @param allocation group proportions, summing to 1.
#' @param contrast the contrast vector \eqn{c} over the design columns; if
#' named, it is aligned to the column names.
#' @return An object of class \code{"design.information"} with the variance
#' factor \code{A} per total randomized participant, the information matrix,
#' and the inputs.
#' @seealso \code{\link{power.design.information}}, \code{\link{clda.design}},
#' \code{\link{retention.to.pattern}}, \code{\link{power.mmrm}}
#' @examples
#' times <- c(0, 0.5, 1)
#' S <- 2 + outer(times, times) + diag(1, 3)
#' d <- clda.design(times)
#' info <- design.information(d[c("control", "active")], S,
#'                            retention = c(1, 0.9, 0.8), contrast = d$contrast)
#' power.design.information(info, delta = 1, power = 0.8)
#' @export
design.information <- function(design, covariance, retention = NULL,
  allocation = rep(1 / length(design), length(design)), contrast)
{
  if (inherits(design, "longpower.spec")) {
    if (!missing(covariance) || !is.null(retention) || !missing(contrast))
      stop("give only the specification when 'design' is a longpower.spec")
    return(design.information(.spec_nominal(design), design$covariance,
      design$retention, design$allocation, design$contrast))
  }
  if (!is.list(design) || length(design) < 1L || !all(vapply(design, is.matrix, logical(1))))
    stop("'design' must be a list of design matrices, one per group")
  G <- length(design)
  K <- nrow(design[[1]])
  p <- ncol(design[[1]])
  columns <- colnames(design[[1]])
  for (X in design) {
    if (nrow(X) != K || ncol(X) != p || !identical(colnames(X), columns))
      stop("design matrices must have the same dimensions and column names")
    if (any(!is.finite(X))) stop("design matrices must be finite")
  }
  as_list <- function(x, name) {
    if (is.null(x) || !is.list(x)) x <- rep(list(x), G)
    if (length(x) != G) stop("'", name, "' must have one element per group")
    x
  }
  covariance <- as_list(covariance, "covariance")
  for (S in covariance) {
    if (!is.matrix(S) || !all(dim(S) == K) || any(!is.finite(S)) ||
        !isTRUE(all.equal(S, t(S), check.attributes = FALSE)))
      stop("each covariance must be a finite symmetric ", K, " x ", K, " matrix")
    if (min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) <= 0)
      stop("each covariance must be positive definite")
  }
  retention <- as_list(if (is.null(retention)) rep(1, K) else retention, "retention")
  patterns <- lapply(retention, function(r) {
    if (length(r) != K) stop("each retention vector must have one value per visit")
    retention.to.pattern(r)
  })
  if (!is.numeric(allocation) || length(allocation) != G || any(!is.finite(allocation)) ||
      any(allocation <= 0) || abs(sum(allocation) - 1) > 1e-8)
    stop("'allocation' must be positive group proportions summing to 1")
  if (!is.numeric(contrast) || any(!is.finite(contrast)))
    stop("'contrast' must be a finite numeric vector")
  if (!is.null(names(contrast)) && !is.null(columns)) {
    unknown <- setdiff(names(contrast), columns)
    if (length(unknown)) stop("contrast names not among the design columns: ",
                              paste(unknown, collapse = ", "))
    full <- stats::setNames(numeric(p), columns)
    full[names(contrast)] <- contrast
    contrast <- full
  }
  if (length(contrast) != p) stop("'contrast' must have one weight per design column")
  if (all(contrast == 0)) stop("'contrast' must have a nonzero weight")
  information <- matrix(0, p, p, dimnames = list(columns, columns))
  for (g in seq_len(G)) for (k in seq_len(K)) {
    if (patterns[[g]][k] == 0) next
    rows <- seq_len(k)
    Xk <- design[[g]][rows, , drop = FALSE]
    R <- chol(covariance[[g]][rows, rows, drop = FALSE])
    W <- backsolve(R, Xk, transpose = TRUE)
    information <- information + allocation[g] * patterns[[g]][k] * crossprod(W)
  }
  decomposition <- qr(information)
  if (decomposition$rank < p)
    stop("the mean design is not identified by the observation patterns ",
         "(information rank ", decomposition$rank, " < ", p, ")")
  A <- as.numeric(crossprod(contrast, solve(information, contrast)))
  structure(list(variance.factor = A, information = information,
    contrast = unname(contrast), columns = columns, allocation = unname(allocation),
    retention = retention, patterns = patterns, groups = names(design)),
    class = "design.information")
}

#' @rdname design.information
#' @param x a \code{"design.information"} object.
#' @param ... unused.
#' @method print design.information
#' @export
print.design.information <- function(x, ...) {
  cat("Expected-information variance factor (known covariance)\n")
  cat("  A = c' I0^-1 c =", format(x$variance.factor),
      " [Var(contrast) = A / N, N total randomized]\n")
  cat("  groups:", length(x$allocation), " allocation:", format(x$allocation), "\n")
  cat("  mean parameters:", length(x$columns), "\n")
  invisible(x)
}

#' Power from an expected-information variance factor
#'
#' Normal-approximation power, total sample size, detectable effect, or
#' significance level for a scalar contrast with variance \eqn{A/N}, where
#' \eqn{A} comes from \code{\link{design.information}} and \eqn{N} is the total
#' randomized sample size at the allocation used there.
#'
#' Two-sided calculations use the package's dominant-tail normal
#' approximation (power \code{sig.level / 2} at zero effect).
#'
#' @param object a \code{"design.information"} object.
#' @param N total randomized sample size.
#' @param delta target contrast, in outcome units.
#' @param power power.
#' @param sig.level type I error.
#' @param alternative \code{"two.sided"} or \code{"one.sided"}.
#' @return An object of class \code{"power.longtest"} with \code{N}, arm sizes
#' \code{n}, \code{delta}, the projected \code{se}, \code{sig.level}, and
#' \code{power}.
#' @seealso \code{\link{design.information}}
#' @examples
#' times <- c(0, 0.5, 1)
#' S <- 2 + outer(times, times) + diag(1, 3)
#' d <- clda.design(times)
#' info <- design.information(d[c("control", "active")], S, contrast = d$contrast)
#' power.design.information(info, N = 100, delta = 1)
#' @export
power.design.information <- function(object, N = NULL, delta = NULL, power = NULL,
  sig.level = 0.05, alternative = c("two.sided", "one.sided"))
{
  if (!inherits(object, "design.information"))
    stop("'object' must be created by design.information()")
  if (sum(vapply(list(N, delta, power, sig.level), is.null, logical(1))) != 1L)
    stop("exactly one of 'N', 'delta', 'power', and 'sig.level' must be NULL")
  alternative <- match.arg(alternative)
  calculated <- .longpower_normal(N, delta, power, sig.level,
    object$variance.factor, alternative)
  structure(list(N = calculated$n, n = calculated$n * object$allocation,
    delta = if (is.null(delta)) calculated$delta else unname(delta),
    se = sqrt(object$variance.factor / calculated$n),
    sig.level = calculated$sig.level, power = calculated$power,
    alternative = alternative,
    note = "N is total randomized sample size; n gives group sizes",
    method = "Expected-information normal approximation (known covariance)"),
    class = "power.longtest")
}

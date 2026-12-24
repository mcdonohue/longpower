#' Effective-SD approximation from the standard error of a pilot estimator
#'
#' Construct an effective standard deviation from the standard error (SE) of a
#' specific scalar pilot estimator or contrast, for use with
#' \code{\link{power.effective.sd}}. This is an approximation that scales an
#' estimated variance in proportion to \eqn{1/N}. It is separate from the
#' covariance-based formulas elsewhere in the package.
#'
#' The input is the SE of the estimator that the future analysis will use (for
#' example a mean, a change from baseline, a slope, or a final-visit treatment
#' difference), not an outcome's marginal SD or a model's residual SD. Its units
#' must match the target effect supplied to \code{\link{power.effective.sd}}.
#' The pilot point estimate is kept for provenance only; it is never used as
#' the treatment effect.
#'
#' \strong{Placebo-only pilot} (\code{pilot = "placebo"}). With \eqn{m_0}
#' pilot participants and one-arm estimator SE \eqn{s_0}, the per-participant
#' variance is \eqn{a_0 = m_0 s_0^2} and the effective SD is
#' \eqn{\sqrt{a_0}}{sqrt(a0)}. A future trial with two independent arms having
#' the same per-participant precision has
#' \deqn{\mathrm{Var}(\hat\Delta) \approx a_0 (1/n_1 + 1/n_2) = A(\lambda)/N,
#' \quad A(\lambda) = a_0 (1+\lambda)^2/\lambda,}{Var(Delta) = a0 (1/n1 + 1/n2)
#' = A(lambda)/N, A(lambda) = a0 (1 + lambda)^2 / lambda,}
#' so the future allocation \eqn{\lambda = n_1/n_2} may be changed. This
#' assumes that the treatment contrast is the difference of two independently
#' replicated one-arm estimators. It does not hold in general for joint
#' two-arm models with a shared baseline mean (as in
#' \code{\link{hu.mackey.thomas.linear.power}}), shared covariate or nuisance
#' parameters, different variances in the two arms, or a different target
#' analysis. For those, use the SE of an actual two-arm contrast or a
#' design-specific calculation.
#'
#' \strong{Two-arm pilot} (\code{pilot = "two.arm"}). With pilot arm counts
#' \eqn{n_{10}, n_{20}}, \eqn{N_0 = n_{10} + n_{20}} and the SE \eqn{s_{\Delta0}}
#' of the actual pilot treatment contrast (including all coefficient covariance
#' terms), the total-sample variance factor is \eqn{A_0 = N_0 s_{\Delta0}^2},
#' and \eqn{\mathrm{Var}(\hat\Delta_N) \approx A_0/N}{Var(Delta_N) = A0/N} for
#' the same allocation. The descriptive effective SD is
#' \eqn{s_{\Delta0}/\sqrt{1/n_{10} + 1/n_{20}}}{sDelta0 / sqrt(1/n10 + 1/n20)}
#' (\eqn{s_{\Delta0}\sqrt{N_0}/2}{sDelta0 sqrt(N0) / 2} for balanced arms). A
#' single contrast SE does not identify the two arms' separate information, so
#' \code{power.effective.sd} keeps the pilot allocation and rejects a
#' different \code{lambda}.
#'
#' \strong{Assumptions for both routes.} The future trial resembles the pilot
#' in population, visit schedule, covariance, covariate distribution,
#' analysis and estimand, weights, and missing-data pattern. Counts are
#' independent participants, not observation rows, and are supplied
#' explicitly (\code{nobs()} is never substituted). \code{count.basis}
#' records whether they are randomized or analyzed participants; projected
#' sample sizes are on the same basis. The pilot SE already reflects the
#' pilot's missing data, so no further dropout inflation should be applied;
#' changed retention or schedules need an information calculation (for example
#' \code{\link{power.mmrm}}) or simulation. The SE is itself an estimate;
#' explore sensitivity to plausible larger and smaller values rather than
#' treating it as known.
#'
#' \strong{Fitted models.} A scalar linear target \eqn{\theta = c^T\beta} is
#' specified by a named \code{contrast} (missing coefficients have weight 0)
#' or a single coefficient name \code{parameter}. Names must match the model's
#' fixed-effect coefficients exactly, and a contrast with nonzero weight on an
#' aliased (non-estimable) coefficient is rejected. The SE is
#' \eqn{\sqrt{c^T \hat V c}}{sqrt(c' V c)} using:
#' \itemize{
#' \item \code{lm} and Gaussian identity-link \code{glm}: \code{vcov()}.
#' \item \code{lmer} (\code{lmerMod}): \code{vcov()} of the fixed effects
#'   (model-based, unadjusted); GLMMs are rejected.
#' \item \code{nlme::lme}: \code{vcov()} (model-based, unadjusted).
#' \item \code{gee::gee} with Gaussian family and identity link: robust
#'   (sandwich) covariance by default, or the model-based (naive) covariance
#'   with \code{vcov = "naive"}.
#' \item \code{mmrm}: \code{mmrm::component(object, "beta_vcov")}. If the fit
#'   used an adjusted coefficient covariance (\code{summary(object)$vcov} other
#'   than \code{"Asymptotic"}, for example Kenward-Roger or empirical), the
#'   call is rejected unless \code{allow.adjusted = TRUE}, which records that
#'   scaling an adjusted SE by \eqn{1/N} is heuristic. Refitting with
#'   \code{vcov = "Asymptotic"} avoids this.
#' }
#' Where the model identifies subjects, the analyzed subject count is
#' compared with \code{pilot.n}: it must match for \code{count.basis =
#' "analyzed"} and must not exceed it for \code{"randomized"}. A count equal to
#' the number of observation rows, but not of subjects, is rejected.
#'
#' Contrasts from \pkg{emmeans} can be used through the raw-SE route: pass a
#' one-row contrast's SE as \code{se}, with \code{se.type} recording how it
#' was computed (emmeans may use an adjusted covariance, for example
#' Kenward-Roger for \code{lmer} fits).
#'
#' @param object a fitted model (see Details), or \code{NULL} when \code{se} is
#' supplied directly.
#' @param ... further arguments passed to methods.
#' @param se for raw input, the SE of the pilot estimator (\code{pilot =
#' "placebo"}) or of the pilot treatment contrast (\code{pilot = "two.arm"}).
#' @param pilot.n pilot participant counts: one count for a placebo-only
#' pilot, or two arm counts \code{c(n10, n20)} for a two-arm pilot, in the
#' order of the contrast (group 1 minus group 2).
#' @param pilot \code{"placebo"} or \code{"two.arm"}; must be given.
#' @param count.basis \code{"randomized"} or \code{"analyzed"}; must be given.
#' @param contrast for fitted models, a named numeric vector of coefficient
#' weights defining \eqn{c}.
#' @param parameter for fitted models, a single coefficient name, as an
#' alternative to \code{contrast}.
#' @param label optional description of the target estimator.
#' @param units optional description of the estimator's units.
#' @param se.type for raw input, a description of how \code{se} was computed.
#' @param vcov for \code{gee} fits, \code{"robust"} (default) or
#' \code{"naive"}.
#' @param allow.adjusted for \code{mmrm} fits with an adjusted coefficient
#' covariance, set \code{TRUE} to accept heuristic scaling of the adjusted SE.
#' @return An object of class \code{"effective.sd"}: a list with the pilot
#' type, counts and count basis, pilot allocation (two-arm), the target
#' description, units, point estimate (provenance only), SE, effective SD,
#' variance factor and its definition, covariance provenance, whether the
#' covariance was adjusted, the permitted extrapolation, and assumptions.
#' @seealso \code{\link{power.effective.sd}}, \code{vignette("effective-sd",
#' package = "longpower")}
#' @examples
#' # 100 placebo participants; SE of the one-arm estimator 0.2
#' e0 <- effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo",
#'                    count.basis = "analyzed")
#' e0
#' power.effective.sd(e0, n = 100, delta = 0.5)
#'
#' # Equivalent balanced two-arm pilot with 100 participants per arm
#' e2 <- effective.sd(se = sqrt(2) * 0.2, pilot.n = c(100, 100),
#'                    pilot = "two.arm", count.basis = "analyzed")
#' power.effective.sd(e2, n = 100, delta = 0.5)
#'
#' # Fitted two-arm pilot: the treatment difference in a linear model
#' fit <- lm(weight ~ group, data = PlantGrowth,
#'           subset = group %in% c("ctrl", "trt2"))
#' e <- effective.sd(fit, parameter = "grouptrt2", pilot.n = c(10, 10),
#'                   pilot = "two.arm", count.basis = "analyzed")
#' power.effective.sd(e, power = 0.9, delta = 0.5)
#' @export
effective.sd <- function(object = NULL, ...) UseMethod("effective.sd")

#' @rdname effective.sd
#' @method effective.sd default
#' @export
effective.sd.default <- function(object = NULL, se, pilot.n, pilot,
  count.basis, label = NULL, units = NULL, se.type = "user-supplied", ...)
{
  if (!is.null(object))
    stop("effective.sd() has no method for objects of class '",
         paste(class(object), collapse = "/"),
         "'; for a raw standard error use 'se = ' by name")
  if (length(list(...)))
    stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  if (missing(se)) stop("'se' is required when no fitted model is supplied")
  .longpower_esd_build(se = se, pilot = .longpower_arg(pilot, c("placebo", "two.arm"), "pilot"),
    pilot.n = pilot.n,
    count.basis = .longpower_arg(count.basis, c("randomized", "analyzed"), "count.basis"),
    estimate = NULL, label = label, units = units,
    covariance = se.type, model = "raw standard error", adjusted = NA,
    contrast = NULL)
}

#' @rdname effective.sd
#' @method effective.sd lm
#' @export
effective.sd.lm <- function(object, contrast = NULL, parameter = NULL,
  pilot.n, pilot, count.basis, label = NULL, units = NULL, ...)
{
  if (inherits(object, "glm")) {
    family <- stats::family(object)
    if (family$family != "gaussian" || family$link != "identity")
      stop("only Gaussian identity-link generalized linear models are supported")
  }
  if (length(list(...))) stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  .longpower_esd_fitted(beta = stats::coef(object), V = stats::vcov(object),
    contrast = contrast, parameter = parameter, pilot.n = pilot.n,
    pilot = pilot, count.basis = count.basis, label = label, units = units,
    covariance = if (!is.null(stats::weights(object)))
      "model-based (weighted least squares vcov)" else "model-based (least squares vcov)",
    model = class(object)[1], adjusted = FALSE,
    subjects = stats::nobs(object), rows = stats::nobs(object))
}

#' @rdname effective.sd
#' @method effective.sd merMod
#' @export
effective.sd.merMod <- function(object, contrast = NULL, parameter = NULL,
  pilot.n, pilot, count.basis, label = NULL, units = NULL, ...)
{
  if (!inherits(object, "lmerMod"))
    stop("only Gaussian linear mixed models fitted by lmer() are supported")
  if (length(list(...))) stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  groups <- lme4::ngrps(object)
  .longpower_esd_fitted(beta = lme4::fixef(object, add.dropped = TRUE),
    V = as.matrix(stats::vcov(object)),
    contrast = contrast, parameter = parameter, pilot.n = pilot.n,
    pilot = pilot, count.basis = count.basis, label = label, units = units,
    covariance = "model-based asymptotic fixed-effect covariance (lme4 vcov)",
    model = "lmerMod", adjusted = FALSE,
    subjects = if (length(groups) == 1L) unname(groups) else NULL,
    rows = stats::nobs(object))
}

#' @rdname effective.sd
#' @method effective.sd lme
#' @export
effective.sd.lme <- function(object, contrast = NULL, parameter = NULL,
  pilot.n, pilot, count.basis, label = NULL, units = NULL, ...)
{
  if (length(list(...))) stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  .longpower_esd_fitted(beta = nlme::fixef(object), V = stats::vcov(object),
    contrast = contrast, parameter = parameter, pilot.n = pilot.n,
    pilot = pilot, count.basis = count.basis, label = label, units = units,
    covariance = "model-based asymptotic fixed-effect covariance (nlme vcov)",
    model = "lme", adjusted = FALSE,
    subjects = length(unique(nlme::getGroups(object, level = 1))),
    rows = stats::nobs(object))
}

#' @rdname effective.sd
#' @method effective.sd gee
#' @export
effective.sd.gee <- function(object, contrast = NULL, parameter = NULL,
  pilot.n, pilot, count.basis, label = NULL, units = NULL,
  vcov = c("robust", "naive"), ...)
{
  vcov <- match.arg(vcov)
  if (object$family$family != "gaussian" || object$family$link != "identity")
    stop("only Gaussian identity-link GEE fits are supported")
  if (length(list(...))) stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  V <- if (vcov == "robust") object$robust.variance else object$naive.variance
  dimnames(V) <- list(names(object$coefficients), names(object$coefficients))
  .longpower_esd_fitted(beta = object$coefficients, V = V,
    contrast = contrast, parameter = parameter, pilot.n = pilot.n,
    pilot = pilot, count.basis = count.basis, label = label, units = units,
    covariance = if (vcov == "robust") "robust (sandwich) GEE covariance" else
      "model-based (naive) GEE covariance",
    model = "gee", adjusted = FALSE,
    subjects = length(unique(object$id)), rows = length(object$id))
}

#' @rdname effective.sd
#' @method effective.sd mmrm
#' @export
effective.sd.mmrm <- function(object, contrast = NULL, parameter = NULL,
  pilot.n, pilot, count.basis, label = NULL, units = NULL,
  allow.adjusted = FALSE, ...)
{
  if (!requireNamespace("mmrm", quietly = TRUE))
    stop("package 'mmrm' is required for fitted MMRM objects")
  if (length(list(...))) stop("unused arguments: ", paste(names(list(...)), collapse = ", "))
  if (mmrm::component(object, "convergence") != 0)
    stop("the fitted MMRM did not converge")
  type <- summary(object)$vcov
  if (!is.character(type) || length(type) != 1L) type <- "unknown"
  adjusted <- type != "Asymptotic"
  if (adjusted && !isTRUE(allow.adjusted))
    stop("the fit uses a '", type, "' coefficient covariance; refit with ",
         "vcov = \"Asymptotic\", or set allow.adjusted = TRUE to accept ",
         "heuristic 1/N scaling of the adjusted standard error")
  .longpower_esd_fitted(beta = mmrm::component(object, "beta_est_complete"),
    V = mmrm::component(object, "beta_vcov"),
    contrast = contrast, parameter = parameter, pilot.n = pilot.n,
    pilot = pilot, count.basis = count.basis, label = label, units = units,
    covariance = if (adjusted)
      paste0("mmrm '", type, "' adjusted coefficient covariance (heuristic scaling)") else
      "mmrm asymptotic coefficient covariance",
    model = "mmrm", adjusted = adjusted,
    subjects = mmrm::component(object, "n_subjects"),
    rows = mmrm::component(object, "n_obs"))
}

# Validate a required choice without a silent default.
.longpower_arg <- function(x, choices, name) {
  if (missing(x) || !is.character(x) || length(x) != 1L || !x %in% choices)
    stop("'", name, "' must be one of: ", paste0('"', choices, '"', collapse = ", "))
  x
}

.longpower_esd_fitted <- function(beta, V, contrast, parameter, pilot.n,
  pilot, count.basis, label, units, covariance, model, adjusted,
  subjects, rows)
{
  pilot <- .longpower_arg(pilot, c("placebo", "two.arm"), "pilot")
  count.basis <- .longpower_arg(count.basis, c("randomized", "analyzed"), "count.basis")
  if (!is.null(contrast) && !is.null(parameter))
    stop("supply only one of 'contrast' and 'parameter'")
  if (is.null(contrast) && is.null(parameter))
    stop("supply a named 'contrast' or a single coefficient name 'parameter'")
  names.beta <- names(beta)
  if (is.null(names.beta) || anyDuplicated(names.beta))
    stop("the model's coefficients must have unique names")
  if (!is.null(parameter)) {
    if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter))
      stop("'parameter' must be a single coefficient name")
    contrast <- stats::setNames(1, parameter)
  }
  if (!is.numeric(contrast) || length(contrast) < 1L || any(!is.finite(contrast)) ||
      is.null(names(contrast)) || any(names(contrast) == "") ||
      anyDuplicated(names(contrast)))
    stop("'contrast' must be a finite numeric vector with unique coefficient names")
  unknown <- setdiff(names(contrast), names.beta)
  if (length(unknown))
    stop("contrast names not among the model coefficients: ",
         paste(unknown, collapse = ", "), ". Available: ",
         paste(names.beta, collapse = ", "))
  if (all(contrast == 0)) stop("'contrast' must have a nonzero weight")
  weights <- stats::setNames(numeric(length(beta)), names.beta)
  weights[names(contrast)] <- contrast
  used <- names.beta[weights != 0]
  if (any(!is.finite(beta[used])))
    stop("the contrast puts weight on aliased or non-estimable coefficients: ",
         paste(used[!is.finite(beta[used])], collapse = ", "))
  V <- as.matrix(V)
  if (!all(used %in% rownames(V)) || !all(used %in% colnames(V)))
    stop("the coefficient covariance does not contain: ",
         paste(setdiff(used, intersect(rownames(V), colnames(V))), collapse = ", "))
  w <- weights[used]
  variance <- as.numeric(t(w) %*% V[used, used, drop = FALSE] %*% w)
  if (!is.finite(variance) || variance <= 0)
    stop("the contrast variance is not positive and finite")
  .longpower_esd_check_counts(pilot.n, count.basis, subjects, rows)
  if (is.null(label))
    label <- paste(paste0(format(w), " * ", used), collapse = " + ")
  .longpower_esd_build(se = sqrt(variance), pilot = pilot, pilot.n = pilot.n,
    count.basis = count.basis, estimate = sum(w * beta[used]), label = label,
    units = units, covariance = covariance, model = model, adjusted = adjusted,
    contrast = w)
}

.longpower_esd_check_counts <- function(pilot.n, count.basis, subjects, rows) {
  if (!is.numeric(pilot.n) || any(!is.finite(pilot.n))) return(invisible())
  total <- sum(pilot.n)
  if (!is.null(rows) && !is.null(subjects) && rows > subjects && total == rows)
    stop("'pilot.n' sums to the number of observation rows (", rows,
         "), not the number of subjects (", subjects, ")")
  if (is.null(subjects)) return(invisible())
  if (count.basis == "analyzed" && total != subjects)
    stop("analyzed 'pilot.n' (total ", total, ") must equal the ", subjects,
         " subjects in the fitted model")
  if (count.basis == "randomized" && total < subjects)
    stop("randomized 'pilot.n' (total ", total, ") is smaller than the ",
         subjects, " subjects in the fitted model")
  invisible()
}

.longpower_esd_build <- function(se, pilot, pilot.n, count.basis, estimate,
  label, units, covariance, model, adjusted, contrast)
{
  if (!is.numeric(se) || length(se) != 1L || !is.finite(se) || se <= 0)
    stop("'se' must be a positive finite numeric scalar")
  size <- if (pilot == "placebo") 1L else 2L
  if (!is.numeric(pilot.n) || length(pilot.n) != size || any(!is.finite(pilot.n)) ||
      any(pilot.n < 1) || any(abs(pilot.n - round(pilot.n)) > 1e-8))
    stop("'pilot.n' must be ", if (size == 1L) "one positive whole participant count" else
      "two positive whole participant counts c(n10, n20)", " for pilot = \"", pilot, "\"")
  se <- unname(se)
  pilot.n <- unname(pilot.n)
  if (pilot == "placebo") {
    factor <- pilot.n * se^2
    sd <- sqrt(factor)
    definition <- "a0 = m0 * se^2 (per-participant variance; future Var = a0 * (1/n1 + 1/n2))"
    allocation <- NULL
    extrapolation <- "any future allocation lambda = n1/n2, assuming equal per-participant precision in both arms"
  } else {
    factor <- sum(pilot.n) * se^2
    sd <- se / sqrt(sum(1 / pilot.n))
    definition <- "A0 = N0 * se^2 (total-sample factor; future Var = A0 / N at the pilot allocation)"
    allocation <- pilot.n[1] / pilot.n[2]
    extrapolation <- paste0("total sample size only, at the pilot allocation lambda = ",
                            format(allocation))
  }
  assumptions <- c(
    "variance proportional to 1/N under a comparable population, schedule, covariance, covariates, analysis, weights, and missingness",
    "counts are independent participants on the stated basis; projections use the same basis",
    "the pilot SE already reflects its missing-data pattern; do not apply further dropout inflation",
    "the SE is an estimate; examine sensitivity rather than treating it as known",
    if (pilot == "placebo")
      "the future contrast is the difference of two independently replicated one-arm estimators" else
      "a single contrast SE does not identify per-arm precision; allocation is fixed")
  structure(list(pilot = pilot, pilot.n = pilot.n, count.basis = count.basis,
    allocation = allocation, label = label, units = units, estimate = unname(estimate),
    contrast = contrast, se = se, sd = unname(sd), variance.factor = unname(factor),
    variance.definition = definition, covariance = covariance, model = model,
    adjusted = adjusted, extrapolation = extrapolation, assumptions = assumptions),
    class = "effective.sd")
}

#' @rdname effective.sd
#' @param x an \code{"effective.sd"} object.
#' @method print effective.sd
#' @export
print.effective.sd <- function(x, ...) {
  cat("\n     Effective-SD approximation (", if (x$pilot == "placebo")
    "placebo-only pilot" else "two-arm pilot", ")\n\n", sep = "")
  rows <- list(
    "pilot counts" = paste0(paste(x$pilot.n, collapse = ", "), " (", x$count.basis, ")"),
    "pilot allocation" = if (!is.null(x$allocation)) format(x$allocation),
    "target" = x$label, "units" = x$units,
    "pilot estimate" = if (!is.null(x$estimate))
      paste(format(x$estimate), "(provenance only; not the target effect)"),
    "SE" = format(x$se), "effective SD" = format(x$sd),
    "variance factor" = paste0(format(x$variance.factor), "  [", x$variance.definition, "]"),
    "source" = x$model, "covariance" = x$covariance,
    "extrapolation" = x$extrapolation)
  rows <- rows[!vapply(rows, is.null, logical(1))]
  cat(paste(format(names(rows), width = 17, justify = "right"), unlist(rows),
            sep = " = "), sep = "\n")
  cat("\n Assumptions:\n", paste0("  - ", x$assumptions, "\n"), sep = "")
  invisible(x)
}

#' Power and sample size from an effective-SD approximation
#'
#' Normal-approximation power, sample size, detectable effect, or
#' significance level for a two-arm comparison, using the variance scaling
#' defined by an \code{\link{effective.sd}} object.
#'
#' With group-1 size \eqn{n_1 = n}, \eqn{\lambda = n_1/n_2} and
#' \eqn{N = n_1 + n_2}, the projected variance of the treatment difference is
#' \eqn{a_0(1/n_1 + 1/n_2)} for a placebo-only pilot and \eqn{A_0/N} for a
#' two-arm pilot (see \code{\link{effective.sd}}). For a two-arm pilot,
#' \code{lambda} defaults to, and must equal, the pilot allocation.
#'
#' As elsewhere in the package, two-sided calculations use the dominant-tail
#' normal approximation (power \code{sig.level / 2} at zero effect), and
#' one-sided calculations use the effect magnitude. No finite-sample degrees
#' of freedom are used. \code{delta} is the target difference in the units of
#' the pilot estimator; the pilot point estimate is not used.
#'
#' @param object an \code{"effective.sd"} object.
#' @param n sample size in group 1. Planned sizes may be fractional.
#' @param delta target treatment difference, in the units of the estimator.
#' @param power power.
#' @param sig.level type I error.
#' @param lambda allocation ratio \code{n1/n2}. Defaults to 1 for a
#' placebo-only pilot and to the pilot allocation for a two-arm pilot.
#' @param alternative \code{"two.sided"} or \code{"one.sided"}.
#' @return An object of class \code{"power.longtest"} with total \code{N},
#' arm sizes \code{n}, \code{lambda}, \code{delta}, the effective SD, the
#' projected SE of the treatment difference at \code{N}, \code{sig.level},
#' and \code{power}. Exactly one of \code{n}, \code{delta}, \code{power}, and
#' \code{sig.level} must be \code{NULL}.
#' @seealso \code{\link{effective.sd}}
#' @examples
#' e0 <- effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo",
#'                    count.basis = "randomized")
#' power.effective.sd(e0, delta = 0.5, power = 0.8)
#' power.effective.sd(e0, delta = 0.5, power = 0.8, lambda = 2)
#' @export
power.effective.sd <- function(object, n = NULL, delta = NULL, power = NULL,
  sig.level = 0.05, lambda = NULL, alternative = c("two.sided", "one.sided"))
{
  if (!inherits(object, "effective.sd"))
    stop("'object' must be created by effective.sd()")
  if (sum(vapply(list(n, delta, power, sig.level), is.null, logical(1))) != 1L)
    stop("exactly one of 'n', 'delta', 'power', and 'sig.level' must be NULL")
  alternative <- match.arg(alternative)
  if (object$pilot == "two.arm") {
    if (is.null(lambda)) lambda <- object$allocation
    if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) ||
        abs(lambda / object$allocation - 1) > 1e-8)
      stop("a two-arm pilot contrast SE does not identify each arm's precision; ",
           "'lambda' must equal the pilot allocation (", format(object$allocation),
           "). Use a placebo-only route or a design-specific calculation to change allocation")
  } else if (is.null(lambda)) lambda <- 1
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda <= 0)
    stop("'lambda' must be a positive finite allocation ratio n1/n2")
  lambda <- unname(lambda)
  # Variance of the difference per group-1 participant: Var = V / n1.
  V <- if (object$pilot == "placebo") object$variance.factor * (1 + lambda) else
    object$variance.factor * lambda / (1 + lambda)
  calculated <- .longpower_normal(n, delta, power, sig.level, V, alternative)
  n1 <- calculated$n
  structure(list(N = n1 * (1 + lambda) / lambda, n = c(n1, n1 / lambda),
    lambda = lambda, delta = if (is.null(delta)) calculated$delta else unname(delta),
    sd = object$sd, se = sqrt(V / n1),
    sig.level = calculated$sig.level, power = calculated$power,
    alternative = alternative,
    note = paste0("N is total sample size and n gives the two arm sizes (",
      object$count.basis, " basis); se is the projected SE of the difference"),
    method = paste0("Effective-SD normal approximation (",
      if (object$pilot == "placebo") "placebo-only pilot, common per-arm precision" else
      "two-arm pilot, fixed allocation", ")")),
    class = "power.longtest")
}

#' Convert visit retention to last-visit pattern probabilities
#'
#' Under monotone dropout, the probability that a participant's last observed
#' visit is visit \eqn{j} is \eqn{p_j = r_j - r_{j+1}}, with \eqn{r_{J+1} = 0}.
#' \code{\link{power.mmrm}} takes retention \eqn{r}, while
#' \code{\link{edland.linear.power}}, \code{\link{cprm.power}}, and
#' \code{\link{hu.mackey.thomas.linear.power}} take \eqn{p}.
#'
#' Those three functions model the first visit as an observed baseline, so
#' \eqn{r_1 = 1} and \eqn{p} sums to 1. If \eqn{r_1 < 1} (for example when only
#' post-baseline visits are modeled), \eqn{p} sums to \eqn{r_1}; the remaining
#' \eqn{1 - r_1} have no observations and are returned as attribute
#' \code{"unobserved"}. They still count toward randomized sample size and
#' must not be renormalized away.
#'
#' @param retention visit retention probabilities: positive, nonincreasing,
#' and at most 1.
#' @return Numeric vector of last-visit probabilities, with attribute
#' \code{"unobserved"} when \code{retention[1] < 1}.
#' @examples
#' retention.to.pattern(c(1, 0.9, 0.8, 0.7))
#' @export
retention.to.pattern <- function(retention) {
  if (!is.numeric(retention) || length(retention) < 1L || any(!is.finite(retention)) ||
      any(retention <= 0 | retention > 1) || any(diff(retention) > 0))
    stop("'retention' must be positive, nonincreasing, and not exceed 1")
  p <- unname(retention - c(retention[-1], 0))
  if (retention[1] < 1) attr(p, "unobserved") <- 1 - retention[1]
  p
}

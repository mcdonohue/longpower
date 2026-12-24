# Use the public component API; coefficient vcov is not the repeated-measures
# covariance and must not be substituted for it.
.longpower_mmrm_covariance <- function(object, group = NULL) {
  if (!requireNamespace("mmrm", quietly = TRUE))
    stop("package 'mmrm' is required for fitted MMRM objects")
  if (!inherits(object, "mmrm_tmb"))
    stop("'object' must be a fitted model from the 'mmrm' package")
  if (mmrm::component(object, "convergence") != 0)
    stop("the fitted MMRM did not converge")
  # mmrm names spatial structures "sp_*" (e.g. sp_exp, sp_gau).
  if (startsWith(mmrm::component(object, "cov_type"), "sp_"))
    stop("spatial covariance structures are not supported; use a visit-factor model")
  covariance <- mmrm::component(object, "varcor")
  if (is.list(covariance)) {
    if (!is.character(group) || length(group) != 1L || is.na(group) ||
        !group %in% names(covariance))
      stop("specify 'group' (or 'groupb') as one of: ",
           paste(names(covariance), collapse = ", "))
    covariance <- covariance[[group]]
  } else if (!is.null(group)) {
    stop("'group' and 'groupb' are only used with grouped covariance models")
  }
  if (!is.matrix(covariance) || !is.numeric(covariance) ||
      nrow(covariance) < 1L || nrow(covariance) != ncol(covariance) ||
      any(!is.finite(covariance)))
    stop("the fitted residual covariance must be a finite square matrix")
  covariance
}

#' @rdname lmmpower
#' @param group covariance group label for an MMRM with grouped covariance.
#' @export
#' @method lmmpower mmrm
lmmpower.mmrm <- function(object,
  n = NULL, parameter = 2, pct.change = NULL, delta = NULL, t = NULL,
  sig.level = 0.05, power = NULL,
  alternative = c("two.sided", "one.sided"),
  beta = NULL, beta.CI = NULL, delta.CI = NULL, p = NULL,
  method = c("diggle", "liuliang"), tol = .Machine$double.eps^2,
  group = NULL, ...)
{
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  if (!is.null(p))
    stop("'p' is not supported for MMRM slope calculations; use power.mmrm() for an endpoint with dropout")
  covariance <- .longpower_mmrm_covariance(object, group)
  if (!is.numeric(t) || length(t) != nrow(covariance) || length(t) < 2L ||
      any(!is.finite(t)) || any(diff(t) <= 0))
    stop("'t' must contain increasing times for every fitted visit, in covariance-matrix order")
  if (!is.null(pct.change)) {
    coefficients <- stats::coef(object)
    if (is.numeric(parameter) && length(parameter) == 1L &&
        is.finite(parameter) && parameter == as.integer(parameter) &&
        parameter >= 1 && parameter <= length(coefficients))
      parameter <- names(coefficients)[parameter]
    if (!is.character(parameter) || length(parameter) != 1L ||
        is.na(parameter) || !parameter %in% names(coefficients) ||
        !is.finite(coefficients[parameter]))
      stop("'parameter' must select an estimable fixed effect")
    frame <- stats::model.frame(object)
    if (!parameter %in% names(frame) || !is.numeric(frame[[parameter]]))
      stop("'pct.change' requires a continuous time coefficient; use explicit 'delta' for a categorical-visit model")
    .longpower_mmrm_check_time(object, parameter, t, covariance)
    if (is.null(beta)) beta <- unname(coefficients[parameter])
    if (is.null(beta.CI)) {
      se <- sqrt(mmrm::component(object, "beta_vcov")[parameter, parameter])
      beta.CI <- unname(coefficients[parameter]) + c(-1, 1) * qnorm(0.975) * se
    }
  }
  lmmpower.default(n = n, parameter = parameter, pct.change = pct.change,
    delta = delta, t = t, sig.level = sig.level, power = power,
    alternative = alternative, beta = beta, beta.CI = beta.CI,
    delta.CI = delta.CI, R = covariance, method = method, tol = tol, ...)
}

# A numeric column is not necessarily a time variable. Compare its per-visit
# pilot means with 't' up to a common shift; the visit factor is identified by
# levels matching the covariance labels. Warn rather than stop, because actual
# assessment times may legitimately scatter around the nominal schedule.
.longpower_mmrm_check_time <- function(object, parameter, t, covariance) {
  frame <- tryCatch(mmrm::component(object, "full_frame"), error = function(e) NULL)
  visits <- rownames(covariance)
  if (is.null(frame) || is.null(visits) || !parameter %in% names(frame)) return(invisible())
  is_visit <- vapply(frame, function(x) is.factor(x) &&
    identical(levels(x), visits), logical(1))
  if (sum(is_visit) != 1L) return(invisible())
  means <- tapply(frame[[parameter]], frame[[which(is_visit)]], mean)
  if (anyNA(means)) return(invisible())
  offset <- as.numeric(means) - t
  if (max(abs(offset - mean(offset))) > 0.1 * diff(range(t)))
    warning("per-visit pilot means of '", parameter, "' (",
            paste(signif(means, 3), collapse = ", "),
            ") are not consistent with 't' up to a common shift; ",
            "check that 't' uses the same units and visit order as the coefficient")
  invisible()
}

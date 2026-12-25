#' Sample size calculations for linear mixed models of rate of change based on
#' lmer, lme, gee, or mmrm "placebo" pilot estimates.
#' 
#' These functions compute sample size for linear mixed models based on the
#' formula due to Diggle (2002) or Liu and Liang (1997).  These formulae are
#' expressed in terms of marginal model or Generalized Estimating Equations
#' (GEE) parameters.  These functions translate pilot mixed effect model
#' parameters (e.g. random intercept and/or slope, fixed effects, etc.)  into
#' marginal model parameters so that either formula can be applied to
#' equivalent effect. Pilot estimates are assumed to be from an appropriate
#' "placebo" group and the parameter of interest is assumed to be the rate of
#' change over time of the outcome.
#' 
#' Any parameters not explicitly stated are extracted from the fitted
#' \code{object}.
#'
#' With \code{pct.change}, pilot slope limits are multiplied by that fraction
#' and ordered to give \code{delta.CI}. Explicit \code{delta.CI} takes precedence.
#' These are transformed pilot-effect uncertainty ranges conditional on the fitted
#' covariance and design, not joint confidence intervals accounting for all
#' estimated variance components. When solving for a detectable \code{delta},
#' pilot slope uncertainty does not determine that design parameter, so no interval
#' is inferred from \code{beta.CI} alone. If an effect range contains zero, the
#' upper sample-size bound is infinite and the lower power bound is the
#' zero-effect power of the approximation. An unattainable significance-level
#' bound is returned as \code{NA} with a warning.
#'
#' The normal approximations use the dominant rejection tail for two-sided tests;
#' at zero effect they return \code{sig.level / 2}, rather than the exact
#' size of a two-sided test. One-sided calculations use effect magnitudes,
#' so the beneficial direction must be chosen by the user.
#'
#' For \code{mmrm} objects, the residual covariance is extracted using the
#' \code{mmrm::component()} interface. Supply \code{t} for every fitted visit in
#' the order of the covariance matrix; times must use the same units as the
#' selected slope. Only \code{diggle} and \code{liuliang} methods are supported,
#' with complete follow-up. A proportional effect requires a numeric continuous
#' time coefficient (e.g. \code{parameter = "time"}), not a visit-factor contrast,
#' interaction, or baseline covariate. A warning is given when the per-visit
#' means of that model-frame column, in the pilot data, are not consistent with
#' \code{t} up to a common shift (for example, different time units or visit
#' order). Default pilot limits use the fit's coefficient covariance
#' (\code{mmrm::component(object, "beta_vcov")}, which reflects the fit's
#' \code{vcov} adjustment) with a normal quantile.
#' Categorical-visit pilots can supply covariance for an explicitly specified
#' slope difference \code{delta}. For a last-visit endpoint with dropout use
#' \code{\link{power.mmrm}} instead. Spatial covariance structures are not
#' supported. With grouped covariance, select a covariance label using \code{group}.
#' 
#' @name lmmpower
#' @aliases lmmpower-methods lmmpower,ANY-method lmmpower,merMod-method lmmpower.default lmmpower.lme lmmpower.gee lmmpower.numeric lmmpower.double
#' @docType methods
#' @param object a fitted model from \code{lme4::lmer()}, \code{nlme::lme()},
#' \code{gee::gee()}, or \code{mmrm::mmrm()}, fitted to suitable pilot data.
#' Random-effects fits must have one grouping factor and a random intercept,
#' optionally with a random slope for the selected time parameter.
#' @param n sample size in group 1 (per group under equal allocation).
#' @param parameter the name or position
#' of the rate of change parameter of interest, e.g. (\code{"time"},
#' \code{"t"}, or \code{2} if it is the second specified fixed effect).
#' @param pct.change the fractional change (e.g. 0.30 for 30 percent)
#' in the pilot estimate of the parameter of interest (\code{beta}, the
#' placebo/null effect)
#' @param delta the change in the pilot estimate
#' of the parameter of interest, computed from \code{pct.change} if left
#' missing.
#' @param t vector of time points
#' @param sig.level Type I error
#' @param power power
#' @param alternative \code{"two.sided"} or \code{"one.sided"}
#' @param beta pilot estimate of the placebo
#' effect (slope or rate of change in the outcome)
#' @param beta.CI 95\% confidence limits of
#' the pilot estimate of beta
#' @param delta.CI 95\% confidence limits of
#' the effect size
#' @param sig2.i pilot estimate of variance
#' of random intercept
#' @param sig2.s pilot estimate of variance
#' of random slope
#' @param sig2.e pilot estimate of residual
#' variance
#' @param cov.s.i pilot estimate of
#' covariance of random slope and intercept
#' @param cor.s.i pilot estimate of
#' correlation of random slope and intercept
#' @param R marginal variance-covariance matrix (not a correlation matrix
#' unless the marginal variances are 1).
#' @param p proportion vector for both groups; if i indexes visits, p[i] = the 
#' proportion whose last visit was at visit i (p sums to 1)
#' @param method the formula to use. Defaults
#' to \code{"diggle"} for Diggle et al (2002). Alternatively \code{"liuliang"}
#' can be selected for Liu & Liang (1997), \code{"edland"} for Ard & Edland (2011), 
#' or \code{"hu"} for Hu, Mackey & Thomas (2021).
#' @param tol retained for compatibility with methods using root finding.
#' @param ... other arguments
#' @return An object of class \code{power.longtest} with total sample size
#' \code{N}, a two-element vector \code{n} of arm sizes, and the calculated
#' parameter. \code{n.CI} gives lower and upper bounds for group 1;
#' \code{power.CI} and \code{sig.level.CI} each contain two bounds.
#' @author Michael C. Donohue
#' @seealso \code{\link{liu.liang.linear.power}},
#' \code{\link{diggle.linear.power}}, \code{\link{edland.linear.power}},
#' \code{\link{hu.mackey.thomas.linear.power}}, \code{\link{effective.sd}}
#' @references Diggle P.J., Heagerty P.J., Liang K., Zeger S.L. (2002)
#' \emph{Analysis of longitudinal data}. Second Edition. Oxford Statistical
#' Science Series.
#' 
#' Liu, G., and Liang, K. Y. (1997) Sample size calculations for studies with
#' correlated observations. \emph{Biometrics}, 53(3), 937-47.
#' 
#' Ard, M.C. and Edland, S.D. (2011) Power calculations for clinical trials in Alzheimer's disease.
#' \emph{Journal of Alzheimer's Disease.} 26 Suppl 3:369-377.
#' 
#' Hu, N., Mackey, H., & Thomas, R. (2021). Power and sample size
#' for random coefficient regression models in randomized experiments with
#' monotone missing data. \emph{Biometrical Journal}, 63(4), 806-824.
#' 
#' @keywords power sample size mixed effects random effects marginal model methods
#' @examples
#' 
#' \dontrun{
#' browseVignettes(package = "longpower")
#' }
#' 
#' lmmpower(delta=1.5, t = seq(0,1.5,0.25),
#' 	sig2.i = 55, sig2.s = 24, sig2.e = 10, cov.s.i=0.8*sqrt(55)*sqrt(24), power = 0.80)
#' lmmpower(n=208, t = seq(0,1.5,0.25),
#' 	sig2.i = 55, sig2.s = 24, sig2.e = 10, cov.s.i=0.8*sqrt(55)*sqrt(24), power = 0.80)
#' lmmpower(beta = 5, pct.change = 0.30, t = seq(0,1.5,0.25),
#' 	sig2.i = 55, sig2.s = 24, sig2.e = 10, cov.s.i=0.8*sqrt(55)*sqrt(24), power = 0.80)
#' 
#' \dontrun{
#' library(lme4)
#' fm1 <- lmer(Reaction ~ Days + (Days|Subject), sleepstudy)
#' lmmpower(fm1, pct.change = 0.30, t = seq(0,9,1), power = 0.80)
#' 
#' library(nlme)
#' fm2 <- lme(Reaction ~ Days, random=~Days|Subject, sleepstudy)
#' lmmpower(fm2, pct.change = 0.30, t = seq(0,9,1), power = 0.80)
#' 
#' # random intercept only
#' fm3 <- lme(Reaction ~ Days, random=~1|Subject, sleepstudy)
#' lmmpower(fm3, pct.change = 0.30, t = seq(0,9,1), power = 0.80)
#' 
#' library(gee)
#' fm4 <- gee(Reaction ~ Days, id = Subject,
#'             data = sleepstudy,
#'             corstr = "exchangeable")
#' lmmpower(fm4, pct.change = 0.30, t = seq(0,9,1), power = 0.80)
#' }
#' 
#' @method lmmpower default
#' @export
lmmpower.default <- function(object=NULL,
  n=NULL,
  parameter = 2,
  pct.change = NULL,
  delta = NULL,
  t = NULL,
  sig.level = 0.05,
  power = NULL, 
  alternative = c("two.sided", "one.sided"),
  beta=NULL,
  beta.CI=NULL,
  delta.CI=NULL,
  sig2.i=NULL,
  sig2.s=NULL,
  sig2.e=NULL,
  cov.s.i=NULL,
  cor.s.i=NULL,
  R=NULL,
  p=NULL,
  method = c("diggle", "liuliang", "edland", "hu"),
  tol = .Machine$double.eps^2,
  ...)
{
  if (!is.null(object))
    stop("lmmpower() has no method for objects of class '",
         paste(class(object), collapse = "/"), "'")
  if(sum(!sapply(list(delta, pct.change), is.null))==2) 	
    stop("Only one of delta and pct.change must be specified.")
  if (!is.null(pct.change) && is.null(beta))
    stop("'beta' is required with 'pct.change'")
  if (!is.null(pct.change) && (!is.numeric(pct.change) || length(pct.change) != 1L ||
      !is.finite(pct.change))) stop("'pct.change' must be a finite numeric scalar")
  solving.delta <- is.null(delta) && is.null(pct.change)
  if(is.null(delta)&!is.null(beta)&!is.null(pct.change))
    delta<-pct.change*beta
  if (sum(sapply(list(n, delta, power, sig.level), is.null)) != 1) 
    stop("exactly one of 'n', 'delta', 'power', and 'sig.level' must be NULL")
  if (!is.null(sig.level) && !is.numeric(sig.level) || any(0 > 
      sig.level | sig.level > 1)) 
    stop("'sig.level' must be numeric in [0, 1]")
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  if (!is.numeric(t) || length(t) < 2L || any(!is.finite(t)) ||
      any(diff(t) <= 0))
    stop("'t' must contain at least two increasing finite times")

  if (!is.null(delta.CI)) {
    if (!is.numeric(delta.CI) || length(delta.CI) != 2L ||
        any(!is.finite(delta.CI)))
      stop("'delta.CI' must contain two finite numeric limits")
    delta.CI <- sort(delta.CI)
  }
  if (!is.null(beta.CI) && (!is.numeric(beta.CI) || length(beta.CI) != 2L ||
                          any(!is.finite(beta.CI))))
    stop("'beta.CI' must contain two finite numeric limits")

  if (is.null(cov.s.i)) {
    cov.s.i <- if (!is.null(cor.s.i)) cor.s.i * sqrt(sig2.i * sig2.s) else 0
  }
  if (is.null(cor.s.i) && !is.null(sig2.i) && !is.null(sig2.s))
    cor.s.i <- if (sig2.i == 0 || sig2.s == 0) 0 else
      cov.s.i / sqrt(sig2.i * sig2.s)
  if (method %in% c("diggle", "liuliang") && !is.null(p) &&
      any(p[-length(p)] != 0))
    stop("dropout via 'p' is supported only by methods 'edland' and 'hu'")
  m <- length(t)
  if(is.null(R) & method %in% c("diggle", "liuliang")){
    D <- matrix(c(sig2.i, cov.s.i, cov.s.i, sig2.s), nrow=2)
    R <- cbind(1,t)%*%D%*%rbind(1,t)  
    R <- R + diag(sig2.e, m, m)
  }
  
  if(method == "liuliang"){
    u <- list(u1 = t, u2 = rep(0,m))
    v <- list(v1 = cbind(1,1,t),
      v2 = cbind(1,0,t))
  }

  run_power <- function(n_val, delta_val, sig_level_val, power_val){
    allocation <- list(...)$Pi
    if (is.null(allocation)) allocation <- c(0.5, 0.5)
    N_val <- if (!is.null(n_val)) n_val / allocation[1] else NULL
    switch(method,
      hu = hu.mackey.thomas.linear.power(n=n_val, delta=delta_val, t=t,
        sig2.i=sig2.i, cor.s.i=cor.s.i, sig2.s=sig2.s, sig2.e=sig2.e,
        p=p, sig.level=sig_level_val, power=power_val,
        alternative=alternative, tol=tol, ...),
      edland = edland.linear.power(n=n_val, delta=delta_val, t=t,
        sig2.int=sig2.i, sig.b0b1=cov.s.i, sig2.s=sig2.s, sig2.e=sig2.e,
        p=p,
        sig.level=sig_level_val, power=power_val,
        alternative=alternative, tol=tol, ...),
      diggle = diggle.linear.power(n=n_val, delta=delta_val, t=t, R=R,
        sig.level=sig_level_val, power=power_val,
        alternative=alternative, tol=tol, ...),
      liuliang = liu.liang.linear.power(N=N_val, delta=delta_val, u=u, v=v, R=R,
        sig.level=sig_level_val, power=power_val,
        alternative=alternative, tol=tol, ...))
  }

  results <- run_power(n, delta, sig.level, power)

  # Pilot uncertainty applies to a specified proportional treatment effect.
  # A detectable effect solved from n and power does not depend on beta.
  if (!is.null(delta.CI)) {
    results$delta.CI <- delta.CI
  } else if (!is.null(pct.change) && !is.null(beta.CI)) {
    results$delta.CI <- sort(pct.change * beta.CI)
  }
  if(!is.null(beta)) results$beta <- beta
  if(!is.null(beta.CI)) results$beta.CI <- sort(beta.CI)

  if (!is.null(results$delta.CI) && !solving.delta) {
    # All four methods use |delta|. Include the interior extremum at zero.
    effects <- range(abs(results$delta.CI))
    if (prod(sign(results$delta.CI)) <= 0) effects[1] <- 0
    if (is.null(n)) {
      n.lower <- run_power(NULL, effects[2], sig.level, power)$n[1]
      n.upper <- if (effects[1] == 0) Inf else
        run_power(NULL, effects[1], sig.level, power)$n[1]
      # n.CI refers to group 1, just as the scalar input n does.
      results$n.CI <- c(n.lower, n.upper)
    } else if (is.null(power)) {
      at_effect <- function(d) {
        if (d == 0) sig.level / ifelse(alternative == "two.sided", 2, 1) else
          run_power(n, d, sig.level, NULL)$power
      }
      results$power.CI <- vapply(effects, at_effect, numeric(1))
    } else if (is.null(sig.level)) {
      # With a two-sided critical value the approximation cannot reach a
      # target power above 0.5 at delta = 0 for any alpha <= 1.
      at_effect <- function(d) {
        if (d == 0) {
          alpha <- power * ifelse(alternative == "two.sided", 2, 1)
          if (alpha > 1) NA_real_ else alpha
        } else {
          # Only an unattainable target maps to NA; other errors propagate.
          tryCatch(run_power(n, d, NULL, power)$sig.level,
                   error = function(e) {
                     if (grepl("unattainable", conditionMessage(e))) NA_real_
                     else stop(e)
                   })
        }
      }
      results$sig.level.CI <- sort(vapply(effects, at_effect, numeric(1)),
                                   na.last = TRUE)
      if (any(is.na(results$sig.level.CI)))
        warning("target power is unattainable for part of 'delta.CI'; ",
                "corresponding 'sig.level.CI' limit is NA")
    }
  }
  
  if(is.character(parameter)){
    names(results)[names(results) == "beta"] <- parameter
    names(results)[names(results) == "beta.CI"] <- paste(parameter, "CI")
  }
  results <- results[unlist(lapply(results, function(x) !is.null(x)))]
  structure(results, class = "power.longtest")
}

#' @export
#' @method lmmpower double
lmmpower.double <- lmmpower.default

#' @export
#' @method lmmpower numeric
lmmpower.numeric <- lmmpower.default

#' @export
lmmpower <- function(object, ...) UseMethod("lmmpower")
setGeneric("lmmpower")

#' @importFrom nlme getVarCov
#' @method lmmpower lme
#' @export 
lmmpower.lme <- function(object,
   n = NULL,
   parameter = 2,
   pct.change = NULL,
   delta = NULL,
   t = NULL,
   sig.level = 0.05,
   power = NULL, 
   alternative = c("two.sided", "one.sided"),
   beta=NULL,
   beta.CI=NULL,
   delta.CI=NULL,
   sig2.i=NULL,
   sig2.s=NULL,
   sig2.e=NULL,
   cov.s.i=NULL,
   cor.s.i=NULL,
   p=NULL,
   method = c("diggle", "liuliang", "edland", "hu"),
   tol = .Machine$double.eps^2,
   ...)
{
  if (!is.null(object$modelStruct$corStruct) || !is.null(object$modelStruct$varStruct))
    stop("correlated or heterogeneous lme residuals are not supported; supply a marginal covariance explicitly or use an mmrm fit")
	alternative <- match.arg(alternative)
  method <- match.arg(method)
  
	if(is.numeric(parameter)) parameter <- rownames(summary(object)$tTable)[parameter]
	
	tab <- getVarCov(object)

	if(nrow(tab)>2) stop("Too many random effects. Function is 
	  	equipped to handle at most a random intercept and slope.")

	if(is.null(beta))	
	  beta = summary(object)$tTable[parameter,'Value']
	if(is.null(beta.CI))	
	  beta.CI = rep(summary(object)$tTable[parameter,'Value'],2) + 
	    c(-1,1)*qnorm(0.025)*summary(object)$tTable[parameter,'Std.Error']
	if(beta.CI[1] > beta.CI[2]) beta.CI <- beta.CI[2:1]
  if (!"(Intercept)" %in% rownames(tab) ||
      (nrow(tab) == 2L && !identical(rownames(tab)[2], parameter)))
    stop("random effects must be an intercept and, optionally, the selected time slope")
	# var of random intercept
	if(is.null(sig2.i))
	  sig2.i = tab["(Intercept)", "(Intercept)"]
	# var of random slope
	if(is.null(sig2.s))
	  sig2.s = ifelse(nrow(tab)==1, 0, 
	         ifelse(nrow(tab)==2, tab[2, 2], NA))
	
	# residual var
	if(is.null(sig2.e))
	  sig2.e = object$sigma^2
	# covariance of slope and intercept
	if(is.null(cov.s.i))
	  cov.s.i = ifelse(nrow(tab)==1, 0, 
	          ifelse(nrow(tab)==2, tab[1, 2], NA))
	# correlation of slope and intercept
	if(is.null(cor.s.i))
	  cor.s.i = ifelse(nrow(tab)==1, 0, 
	    ifelse(nrow(tab)==2, tab[1, 2]/(sqrt(tab[1,1]) * sqrt(tab[2,2])), NA))
	
	lmmpower(object=NULL,
		n = n,
		parameter = parameter,
		pct.change = pct.change,
		delta = delta,
		t = t,
		sig.level = sig.level,
		power = power, 
		alternative = alternative,
		beta = beta,
		beta.CI = beta.CI,
		delta.CI = delta.CI,
		sig2.i = sig2.i,
		sig2.s = sig2.s,
		sig2.e = sig2.e,
		cov.s.i = cov.s.i, 
	  cor.s.i = cor.s.i, 
	  p = p,
	  method = method,
    tol=tol, ...)
}

#' @method lmmpower gee
#' @export
lmmpower.gee <- function(object,
   n = NULL,
   parameter = 2,
   pct.change = NULL,
   delta = NULL,
   t = NULL,
   sig.level = 0.05,
   power = NULL, 
   alternative = c("two.sided", "one.sided"),
   beta=NULL,
   beta.CI=NULL,
   delta.CI=NULL,
   p = NULL,
   method = c("diggle", "liuliang", "edland", "hu"),
   tol = .Machine$double.eps^2,
   ...)
{
	alternative <- match.arg(alternative)
  method <- match.arg(method)
  if (!method %in% c("diggle", "liuliang"))
    stop("GEE fits support only methods 'diggle' and 'liuliang'")
  
	if(is.numeric(parameter)) parameter <- rownames(summary(object)$coefficients)[parameter]
	
	if(is.null(beta))	
	  beta = summary(object)$coefficients[parameter,'Estimate']
	if(is.null(beta.CI))	
	  beta.CI = rep(summary(object)$coefficients[parameter,'Estimate'],2) + 
	    c(-1,1)*qnorm(0.025)*summary(object)$coefficients[parameter,'Robust S.E.']
	if(beta.CI[1] > beta.CI[2]) beta.CI <- beta.CI[2:1]
	
	R <- summary(object)$working.correlation * summary(object)$scale

	lmmpower(object=NULL,
		n = n,
		parameter = parameter,
		pct.change = pct.change,
		delta = delta,
		sig.level = sig.level,
		power = power, 
		alternative = alternative,
		sig2.e=1,
		sig2.s=0,
		beta=beta,
		beta.CI=beta.CI,
		delta.CI=delta.CI,
		R=R,
		t=t,
	  p=p,
		method=method,
    tol=tol, ...)
}

#' @importFrom lme4 VarCorr fixef getME
#' @importFrom methods new initialize
#' @export
setMethod("lmmpower", signature(object = "merMod"),
  function(object, 
   n = NULL, 
   parameter = 2,
   pct.change = NULL,
   delta = NULL,
   t = NULL,
   sig.level = 0.05,
   power = NULL, 
   alternative = c("two.sided", "one.sided"),
   beta=NULL,
   beta.CI=NULL,
   delta.CI=NULL,
   sig2.i=NULL,
   sig2.s=NULL,
   sig2.e=NULL,
   cov.s.i=NULL,
   cor.s.i=NULL,
   p=NULL,
   method = c("diggle", "liuliang", "edland", "hu"),
   tol = .Machine$double.eps^2,
   ...)
{
  if (!inherits(object, "lmerMod"))
    stop("only Gaussian linear models fitted by lmer() are supported")
  if (!(sum(sapply(list(n, delta, power, sig.level), is.null)) == 1 |
        sum(sapply(list(n, pct.change, power, sig.level), is.null)) == 1)) 
      stop("exactly one of 'n', 'delta' (or 'pct.change'), 'power', and 'sig.level' must be NULL")
  if (!is.null(sig.level) && !is.numeric(sig.level) || any(0 > 
      sig.level | sig.level > 1)) 
      stop("'sig.level' must be numeric in [0, 1]")
	alternative <- match.arg(alternative)
  method <- match.arg(method)
  
	if(is.numeric(parameter)) parameter <- rownames(coef(summary(object)))[parameter]
	
	tab <- VarCorr(object)
  # '(x || g)' has one variance per term: put them in one matrix, intercept first
  if (length(tab) > 1L && all(lengths(tab) == 1L) &&
      length(getME(object, "flist")) == 1L) {
    terms <- vapply(tab, rownames, "", USE.NAMES = FALSE)
    first <- order(terms != "(Intercept)")
    tab <- list(diag(unlist(tab)[first]))
    dimnames(tab[[1]]) <- list(terms[first], terms[first])
  }
	if(length(tab)>1) stop("Too many grouping levels. Function is 
	  	equipped to handle at most one grouping level.")
	tab <- tab[[1]]

	if(nrow(tab)>2) stop("Too many random effects. Function is
	  	equipped to handle at most a random intercept and slope.")
  m <- length(t)
	if(is.null(beta))	
	  beta = fixef(object)[parameter][[1]]
	if(is.null(beta.CI))	
	  beta.CI = rep(coef(summary(object))[parameter,"Estimate"],2) + 
	    c(-1,1)*qnorm(0.025)*coef(summary(object))[parameter,"Std. Error"]
	if(beta.CI[1] > beta.CI[2]) beta.CI <- beta.CI[2:1]

  if (!"(Intercept)" %in% rownames(tab) ||
      (nrow(tab) == 2L && !identical(rownames(tab)[2], parameter)))
    stop("random effects must be an intercept and, optionally, the selected time slope")
	# var of random intercept
	if(is.null(sig2.i))
	  sig2.i = tab[1, 1]
	# var of random slope
	if(is.null(sig2.s))
	  sig2.s = ifelse(nrow(tab)==1, 0, 
	         ifelse(nrow(tab)==2, tab[2 ,2], NA))
	# residual var
	if(is.null(sig2.e))
	  sig2.e = getME(object, "sigma")^2
	# covariance of slope and intercept
	if(is.null(cov.s.i))
    cov.s.i = ifelse(nrow(tab)==1, 0, 
            ifelse(nrow(tab)==2, tab[2, 1], NA))
  # cor of slope and intercept
  if(is.null(cor.s.i))
    cor.s.i = ifelse(nrow(tab)==1, 0, 
      ifelse(nrow(tab)==2, tab[2, 1]/(sqrt(tab[1, 1]) * sqrt(tab[2, 2])), NA))
  
	lmmpower(n=n, object=NULL,
		parameter = parameter,
		pct.change = pct.change,
		delta = delta,
		t = t,
		sig.level = sig.level,
		power = power, 
		alternative = alternative,
		beta=beta,
		beta.CI=beta.CI,
		delta.CI=delta.CI,
		sig2.i=sig2.i,
		sig2.s=sig2.s,
		sig2.e=sig2.e,
		cov.s.i=cov.s.i, 
	  cor.s.i=cor.s.i,
	  p=p,
	  method = method, 
    tol=tol, ...)
})

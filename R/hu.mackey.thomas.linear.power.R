#' Random coefficient regression models (RCRM) sample size calculations
#'
#' This function computes sample size and power needed for the random coefficient 
#' regression models (RCRM) based on the formula from Hu, Mackey, and Thomas (2021). 
#' The RCRM assumes that the experimental and control arms have the same 
#' population baseline value. 
#' 
#' See Hu, Mackey, and Thomas (2021) for parameter details.
#' @md
#'
#' @name hu.mackey.thomas.linear.power
#' @param n sample size, group 1. This formula can accommodate unbalanced
#' group allocation via `lambda`.
#' @param lambda allocation ratio (sample size group 1 divided by sample size group 2)
#' @param delta Effect size (absolute difference in rate of decline between tx and placebo)
#' @param t Vector of visit time points (including time 0)
#' @param sig2.i Variance of random intercept
#' @param cor.s.i Correlation between random intercept & slope
#' @param sig2.s Variance of random slope
#' @param sig2.e Variance of pure error
#' @param p proportion vector for both groups; if `i` indexes visits, `p[i]` = the 
#' proportion whose last visit was at visit `i` (`p` sums to 1)
#' @param sig.level type one error
#' @param power power
#' @param alternative one- or two-sided test
#' @param tol retained for compatibility; analytic inversions are used.
#' @return One of the number of subjects required per arm, the `power`, or
#' detectable effect size given `sig.level` and the other parameter estimates.
#'
#' @details See Equations (7) and (8) in Hu, Mackey, and Thomas (2021)
#' @author Monarch Shah
#' @seealso [`lmmpower`], [`diggle.linear.power`], [`liu.liang.linear.power`], [`edland.linear.power`],
#' [`retention.to.pattern`] to convert visit retention to `p`
#' @references Hu, N., Mackey, H., & Thomas, R. (2021). Power and sample size
#' for random coefficient regression models in randomized experiments with
#' monotone missing data. \emph{Biometrical Journal}, 63(4), 806-824.
#' @examples
#' 
#' \dontrun{
#' browseVignettes(package = "longpower")
#' }
#' # An Alzheimer's Disease example using ADAS-cog pilot estimates
#' t <- seq(0,1.5,0.25)
#' p <- c(rep(0, 6),1)
#' 
#' hu.mackey.thomas.linear.power(delta=1.5, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80)
#' hu.mackey.thomas.linear.power(n=180, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80)
#' hu.mackey.thomas.linear.power(n=180, delta=1.5, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p)
#' 
#' hu.mackey.thomas.linear.power(delta=1.5, t=t, lambda=2, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80)
#' hu.mackey.thomas.linear.power(n=270, t=t, lambda=2, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80)
#' hu.mackey.thomas.linear.power(n=270, delta=1.5, t=t, lambda=2, 
#'   sig2.s=24, sig2.e=10, p=p, cor.s.i=0.5)
#' 
#' hu.mackey.thomas.linear.power(delta=1.5, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80, alternative='one.sided')
#' hu.mackey.thomas.linear.power(n=142, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, power=0.80, alternative='one.sided')
#' hu.mackey.thomas.linear.power(n=142, delta=1.5, t=t, 
#'   sig2.s=24, sig2.e=10, cor.s.i=0.5, p=p, sig.level=0.05, alternative='one.sided')
#' 
#' @export hu.mackey.thomas.linear.power
hu.mackey.thomas.linear.power <-
  function(n = NULL,
    delta = NULL,
    power = NULL,
    t = NULL,
    lambda = 1,
    sig2.i = 0,
    cor.s.i = NULL,
    sig2.s   = 0,
    sig2.e = NULL,
    p = NULL,
    sig.level = 0.05,
    alternative = c("two.sided", "one.sided"),
    tol = .Machine$double.eps^2)
  {
    # adapted from https://github.com/nan-hu-personal/RCRM_power_size/blob/master/app.R
    # https://rcrm-power-size.shinyapps.io/
    if (sum(sapply(list(n, delta,  power), is.null)) != 1)
      stop("exactly one of 'n', 'delta', and 'power' must be NULL")
    
    if (!is.null(sig.level) && !is.numeric(sig.level) || any(0 >
        sig.level | sig.level > 1))
      stop("'sig.level' must be numeric in [0, 1]")
    
    if (!is.null(power) && !is.numeric(power) || any(0 >
        power | power > 1))
      stop("'power' must be numeric in [0, 1]")
    
    if (is.null(cor.s.i) | is.null(sig2.i) | is.null(sig2.s) |
        is.null(sig2.e) | is.null(t) | is.null(lambda) | is.null(p))
      stop("input values are required for each of t, p, lambda, cor.s.i, sig2.i, sig2.s and sig2.e")
    
    if (t[1] != 0)
      stop("t[1] must be 0")
    
    if (!is.numeric(t) || length(t) < 2L || any(!is.finite(t)) ||
        any(diff(t) <= 0))
      stop("'t' must contain at least two increasing finite times")
    if (!is.numeric(p) || length(p) != length(t) || any(!is.finite(p)) ||
        any(p < 0 | p > 1) || abs(sum(p) - 1) > 1e-8)
      stop("'p' must match 't' and contain probabilities summing to 1")
    if (!is.numeric(cor.s.i) || length(cor.s.i) != 1L ||
        !is.finite(cor.s.i) || abs(cor.s.i) > 1)
      stop("'cor.s.i' must be between -1 and 1")
    valid.variance <- function(x) is.numeric(x) && length(x) == 1L &&
      is.finite(x) && x >= 0
    if (!all(vapply(list(sig2.i, sig2.s, sig2.e), valid.variance, logical(1))) ||
        sig2.e == 0)
      stop("variances must be nonnegative, with positive 'sig2.e'")
    if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda <= 0)
      stop("'lambda' must be a positive finite allocation ratio")
    if (is.null(sig.level)) stop("solving for 'sig.level' is not supported by method 'hu'")

    alternative <-
      match.arg(alternative, c('two.sided', 'one.sided')) #defaults to 'two.sided'
    
    if (!is.null(n)){
      # Based on lambda (Sample Size allocation ratio between experimental group and control group)
      # and n (total sample size), compute sample size in each group.
      n_2 <- n/lambda
      N <- n + n_2
    }
    
    cumsumt <- cumsum(t)
    cumsumtsq <- cumsum(t ** 2)
    k <- seq(0, length(t) - 1)
    
    tbar <- rep(NA, length(t))
    tbarsq <- rep(NA, length(t))
    
    num <- rep(NA, length(t))
    deno <- rep(NA, length(t))
    cstar <- rep(NA, length(t))
    
    for (i in 1:length(t)) {
      tbar[i] <- 1 / (k[i] + 1) * cumsumt[i]
      tbarsq[i] <- 1 / (k[i] + 1) * cumsumtsq[i]
      
      # Denominator
      deno[i] <- sig2.e ** 2 +
        (k[i] + 1) * sig2.e * (sig2.s * tbarsq[i] + sig2.i + 2 * cor.s.i * sqrt(sig2.i) * sqrt(sig2.s) * tbar[i]) +
        (k[i] + 1) ** 2 * sig2.i * sig2.s * (1 - cor.s.i ** 2) * (tbarsq[i] - tbar[i] * tbar[i])
      
      # Numerator
      num[i] <-
        (k[i] + 1) * (sig2.e * tbarsq[i] + (k[i] + 1) * sig2.i * (tbarsq[i] - tbar[i] * tbar[i]))
      
      cstar[i] <- p[i] * (num[i] / deno[i])
      
    }
    
    calculated <- .longpower_normal(
      if (is.null(n)) NULL else N, delta, power, sig.level,
      (1 + lambda)^2 / (lambda * sum(cstar)), alternative)
    N <- calculated$n
    if (is.null(delta)) delta <- calculated$delta
    power <- calculated$power

    n <- lambda * N / (1 + lambda)
    n_2 <- N / (1 + lambda)
    
    structure(
      list(
        N = n + n_2,
        n = c(n, n_2),
        delta = delta,
        t = t,
        p = p,
        sig2.i = sig2.i  ,
        sig2.s  = sig2.s  ,
        sig2.e   = sig2.e,
        cor.s.i = cor.s.i,
        sig.level = sig.level,
        power = power,
        alternative = alternative,
        note = "N is *total* sample size and n is sample size in *each* group",
        method = "Random Coefficients Regression Model. Hu, Mackey & Thomas (2021)"
      ),
      class = "power.longtest"
    )
  }
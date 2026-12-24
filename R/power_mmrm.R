#' Linear mixed model sample size calculations.
#' 
#' This function performs the sample size calculation for a mixed model of
#' repeated measures with general correlation structure. See Lu, Luo, & Chen
#' (2008) for parameter definitions and other details. This function executes
#' Formula (3) on page 4.
#' 
#' See Lu, Luo, & Chen (2008).
#' 
#' The estimand is the difference between groups at the last modeled visit in
#' a model with separate visit means. Retention assumes monotone dropout, not
#' intermittent missingness; the target visit must have positive retention.
#' \code{lambda = n1/n2}. Each arm's endpoint variance scales its own information
#' term, including when \code{sigmaa} and \code{sigmab} differ.
#'
#' Alternatively, provide \code{object}, a model fitted with \code{mmrm::mmrm()}.
#' The residual covariance supplies the correlation matrix and last-visit SD.
#' No fixed-effect coefficient or treatment effect is inferred. Supply the target
#' \code{delta} and prospective retention explicitly. Retention vectors follow
#' the fitted covariance's row order; the last row is the target endpoint.
#' The schedule cannot be extended beyond the fitted visits. Baseline may be a
#' covariate in the pilot fit, but a baseline included as a repeated outcome is
#' not automatically converted into a baseline-adjusted or change-score estimand.
#' The calculation uses the fitted residual covariance for future unit-weight
#' observations, without replicating the pilot fixed-effects design, observation
#' weights, or Satterthwaite/Kenward-Roger degrees-of-freedom adjustments.
#' Spatial covariance structures are not supported.
#'
#' A common covariance fit is used for both arms by default. Use \code{objectb}
#' for a separate arm-b fit, or \code{group} and \code{groupb} to select covariance
#' labels from a grouped fit. Both extracted matrices must have the same visits
#' in the same order. Do not combine models with explicit correlation/SD inputs.
#'
#' The two-sided calculation retains the dominant-tail normal approximation;
#' at zero effect the calculated power is \code{sig.level / 2}. One-sided
#' calculations use effect magnitudes, so choose the beneficial direction explicitly.
#'
#' @param object optional fitted model from \code{mmrm::mmrm()} for arm a.
#' @param objectb optional separate fitted MMRM for arm b; defaults to \code{object}.
#' @param group covariance-group label for arm a in a grouped MMRM fit.
#' @param groupb covariance-group label for arm b; defaults to \code{group}.
#' @param N total sample size
#' @param Ra correlation matrix for group a
#' @param ra retention probabilities in group a, in visit order. Must be
#' positive, nonincreasing, and at most 1.
#' @param sigmaa standard deviation of observation of interest in group a
#' @param Rb correlation matrix for group b
#' @param rb retention in group b
#' @param sigmab standard deviation of observation of interest in group b. If
#' NULL, \code{sigmab} is assumed equal to \code{sigmaa}. Each group's
#' endpoint variance is used separately.
#' @param lambda allocation ratio (sample size group a divided by group b)
#' @param delta effect size
#' @param sig.level type one error
#' @param power power
#' @param alternative one- or two-sided test
#' @param tol numerical tolerance for root finding (used only when solving
#' for \code{rho} in \code{power.mmrm.ar1}).
#' @return An object of class \code{power.htest}, including total sample size
#' \code{N}, arm sizes \code{n1} and \code{n2}, and the calculated parameter.
#' @author Michael C. Donohue
#' @seealso \code{\link{power.mmrm.ar1}}, \code{\link{lmmpower}},
#' \code{\link{diggle.linear.power}}, \code{\link{effective.sd}} for an
#' approximation from a pilot standard error
#' @references Lu, K., Luo, X., Chen, P.-Y. (2008) Sample size estimation for
#' repeated measures analysis in randomized clinical trials with missing data.
#' \emph{International Journal of Biostatistics}, 4, (1)
#' @keywords power sample size mixed effects random effects
#' @examples
#' 
#' # reproduce Table 1 from Lu, Luo, & Chen (2008)
#' phi1 <- c(rep(1, 6), 2, 2)
#' phi2 <- c(1, 1, rep(2, 6))
#' lambda <- c(1, 2, sqrt(1/2), 1/2, 1, 2, 1, 2)
#' ztest <- ttest1 <- c()
#' for(i in 1:8){
#'   Na <- (phi1[i] + lambda[i] * phi2[i])*(qnorm(0.05/2) + qnorm(1-0.90))^2*(0.5^-2)
#'   Nb <- Na/lambda[i]
#'   ztest <- c(ztest, Na + Nb)
#'   v <- Na + Nb - 2
#'   Na <- (phi1[i] + lambda[i] * phi2[i])*(qt(0.05/2, df = v) + qt(1-0.90, df = v))^2*(0.5^-2)
#'   Nb <- Na/lambda[i]
#'   ttest1 <- c(ttest1, Na + Nb)
#' }
#' data.frame(phi1, phi2, lambda, ztest, ttest1)
#' 
#' Ra <- matrix(0.25, nrow = 4, ncol = 4)
#' diag(Ra) <- 1
#' ra <- c(1, 0.90, 0.80, 0.70)
#' sigmaa <- 1
#' power.mmrm(Ra = Ra, ra = ra, sigmaa = sigmaa, delta = 0.5, power = 0.80)
#' power.mmrm(N = 174, Ra = Ra, ra = ra, sigmaa = sigmaa, delta = 0.5)
#' power.mmrm(N = 174, Ra = Ra, ra = ra, sigmaa = sigmaa, power = 0.80)
#' 
#' power.mmrm(Ra = Ra, ra = ra, sigmaa = sigmaa, delta = 0.5, power = 0.80, lambda = 2)
#' power.mmrm(N = 174, Ra = Ra, ra = ra, sigmaa = sigmaa, delta = 0.5, lambda = 2)
#' power.mmrm(N = 174, Ra = Ra, ra = ra, sigmaa = sigmaa, power = 0.80, lambda = 2)
#' 
#' # Extracting parameters from gls objects with general correlation
#' 
#' # Create time index:
#' Orthodont$t.index <- as.numeric(factor(Orthodont$age, levels = c(8, 10, 12, 14)))
#' with(Orthodont, table(t.index, age))
#' 
#' fmOrth.corSym <- gls( distance ~ Sex * I(age - 11), 
#'   Orthodont,
#'   correlation = corSymm(form = ~ t.index | Subject),
#'   weights = varIdent(form = ~ 1 | age) )
#' summary(fmOrth.corSym)$tTable
#' 
#' C <- corMatrix(fmOrth.corSym$modelStruct$corStruct)[[1]]
#' sigmaa <- fmOrth.corSym$sigma * 
#'           coef(fmOrth.corSym$modelStruct$varStruct, unconstrained = FALSE)['14']
#' ra <- seq(1,0.80,length=nrow(C))
#' power.mmrm(N=100, Ra = C, ra = ra, sigmaa = sigmaa, power = 0.80)
#' 
#' # Extracting parameters from gls objects with compound symmetric correlation
#' 
#' fmOrth.corCompSymm <- gls( distance ~ Sex * I(age - 11), 
#'   Orthodont,
#'   correlation = corCompSymm(form = ~ t.index | Subject),
#'   weights = varIdent(form = ~ 1 | age) )
#' summary(fmOrth.corCompSymm)$tTable
#' 
#' C <- corMatrix(fmOrth.corCompSymm$modelStruct$corStruct)[[1]]
#' sigmaa <- fmOrth.corCompSymm$sigma *
#'           coef(fmOrth.corCompSymm$modelStruct$varStruct, unconstrained = FALSE)['14']
#' ra <- seq(1,0.80,length=nrow(C))
#' power.mmrm(N=100, Ra = C, ra = ra, sigmaa = sigmaa, power = 0.80)
#' 
#' # Extracting parameters from gls objects with AR1 correlation
#' 
#' fmOrth.corAR1 <- gls( distance ~ Sex * I(age - 11), 
#'   Orthodont,
#'   correlation = corAR1(form = ~ t.index | Subject),
#'   weights = varIdent(form = ~ 1 | age) )
#' summary(fmOrth.corAR1)$tTable
#' 
#' C <- corMatrix(fmOrth.corAR1$modelStruct$corStruct)[[1]]
#' sigmaa <- fmOrth.corAR1$sigma *
#'           coef(fmOrth.corAR1$modelStruct$varStruct, unconstrained = FALSE)['14']
#' ra <- seq(1,0.80,length=nrow(C))
#' power.mmrm(N=100, Ra = C, ra = ra, sigmaa = sigmaa, power = 0.80)
#' power.mmrm.ar1(N=100, rho = C[1,2], ra = ra, sigmaa = sigmaa, power = 0.80)
#' 
#' if (requireNamespace("mmrm", quietly = TRUE)) {
#'   fit <- mmrm::mmrm(
#'     FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | USUBJID),
#'     data = mmrm::fev_data)
#'   power.mmrm(object = fit, ra = c(1, 0.9, 0.8, 0.7),
#'     delta = 2, power = 0.8)
#' }
#'
#' @export power.mmrm
power.mmrm <- function(N = NULL, Ra = NULL, ra = NULL, sigmaa = NULL,
  Rb = NULL, rb = NULL, sigmab = NULL, lambda = 1,
  delta = NULL, sig.level = 0.05, power = NULL,
  alternative = c("two.sided", "one.sided"),
  tol = .Machine$double.eps^2,
  object = NULL, objectb = NULL, group = NULL, groupb = group)
{
  if (sum(vapply(list(N, delta, power, sig.level), is.null, logical(1))) != 1L)
    stop("exactly one of 'N', 'delta', 'power', and 'sig.level' must be NULL")
  alternative <- match.arg(alternative)
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda <= 0)
    stop("'lambda' must be a positive finite allocation ratio n1/n2")
  if (is.null(object) && (!is.null(objectb) || !is.null(group) || !is.null(groupb)))
    stop("'object' is required with 'objectb', 'group', or 'groupb'")
  if (!is.null(object)) {
    if (!is.null(Ra) || !is.null(sigmaa) || !is.null(Rb) || !is.null(sigmab))
      stop("supply either fitted models or explicit correlation/SD inputs")
    covariance.a <- .longpower_mmrm_covariance(object, group)
    covariance.b <- .longpower_mmrm_covariance(
      if (is.null(objectb)) object else objectb, groupb)
    if (!identical(dimnames(covariance.a), dimnames(covariance.b)))
      stop("fitted covariance matrices must have the same visits in the same order")
    Ra <- stats::cov2cor(covariance.a)
    Rb <- stats::cov2cor(covariance.b)
    sigmaa <- sqrt(covariance.a[nrow(covariance.a), nrow(covariance.a)])
    sigmab <- sqrt(covariance.b[nrow(covariance.b), nrow(covariance.b)])
  }
  valid.sd <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!valid.sd(sigmaa)) stop("'sigmaa' must be a positive finite standard deviation")
  if (is.null(sigmab)) sigmab <- sigmaa
  if (!valid.sd(sigmab)) stop("'sigmab' must be a positive finite standard deviation")
  if (is.null(rb)) rb <- ra
  if (is.null(Rb)) Rb <- Ra
  phia <- .longpower_visit_variance(Ra, ra, "Ra")
  phib <- .longpower_visit_variance(Rb, rb, "Rb")
  if (nrow(Ra) != nrow(Rb)) stop("Ra and Rb must have the same number of visits")
  # Each group's information is scaled by its own endpoint variance.
  variance <- (1 + 1 / lambda) *
    (phia * sigmaa^2 + lambda * phib * sigmab^2)
  calculated <- .longpower_normal(N, delta, power, sig.level, variance, alternative)
  N <- calculated$n
  if (is.null(delta)) delta <- calculated$delta
  structure(list(n1 = N * lambda / (1 + lambda), n2 = N / (1 + lambda), N = N,
    retention1 = ra, retention2 = rb, phi1 = phia, phi2 = phib,
    delta = delta, sig.level = calculated$sig.level,
    power = calculated$power, alternative = alternative,
    method = "Power for Mixed Model of Repeated Measures (Lu, Luo, & Chen, 2008)"),
    class = "power.htest")
}





#' Linear mixed model sample size calculations.
#' 
#' This function performs the sample size calculation for a mixed model of
#' repeated measures with AR(1) correlation structure. See Lu, Luo, & Chen
#' (2008) for parameter definitions and other details.
#' 
#' See Lu, Luo, & Chen (2008).
#' 
#' @param N total sample size
#' @param rho AR(1) correlation parameter strictly between -1 and 1. When
#' missing, root finding is restricted to the nonnegative branch; a solution
#' must be bracketed in that interval.
#' @param ra retention probabilities in group a, in visit order. Must be
#' positive, nonincreasing, and at most 1.
#' @param sigmaa standard deviation of observation of interest in group a
#' @param rb retention in group b (assumed same as \code{ra} if left blank)
#' @param sigmab standard deviation of observation of interest in group b. If
#' NULL, \code{sigmab} is assumed equal to \code{sigmaa}. Each group's
#' endpoint variance is used separately.
#' @param lambda allocation ratio (sample size group a divided by group b)
#' @param times strictly increasing observation times, in units of the AR(1)
#' lag. Negative \code{rho} requires integer time differences.
#' @param delta effect size
#' @param sig.level type one error
#' @param power power
#' @param alternative one- or two-sided test
#' @param tol numerical tolerance for root finding (used only when solving
#' for \code{rho} in \code{power.mmrm.ar1}).
#' @return An object of class \code{power.htest}, including total sample size
#' \code{N}, arm sizes \code{n1} and \code{n2}, and the calculated parameter.
#' @author Michael C. Donohue
#' @seealso \code{\link{power.mmrm}}, \code{\link{lmmpower}},
#' \code{\link{diggle.linear.power}}
#' @references Lu, K., Luo, X., Chen, P.-Y. (2008) Sample size estimation for
#' repeated measures analysis in randomized clinical trials with missing data.
#' \emph{International Journal of Biostatistics}, 4, (1)
#' @keywords power sample size mixed effects random effects
#' @examples
#' 
#' # reproduce Table 2 from Lu, Luo, & Chen (2008)
#' tab <- c()
#' for(J in c(2,4))
#' for(aJ in (1:4)/10)
#' for(p1J in c(0, c(1, 3, 5, 7, 9)/10)){
#'   rJ <- 1-aJ
#'   # constant attrition per interval: retention at visit j is rJ^((j-1)/(J-1))
#'   r <- rJ^((0:(J-1))/(J-1))
#'   # p1J = p^(J-1)
#'   tab <- c(tab, power.mmrm.ar1(rho = p1J^(1/(J-1)), ra = r, sigmaa = 1, 
#'     lambda = 1, times = 1:J,
#'     delta = 1, sig.level = 0.05, power = 0.80)$phi1)
#' }
#' matrix(tab, ncol = 6, byrow = TRUE)
#' 
#' # approximate simulation results from Table 5 from Lu, Luo, & Chen (2008)
#' ra <- c(100, 76, 63, 52)/100
#' rb <- c(100, 87, 81, 78)/100
#' 
#' power.mmrm.ar1(rho=0.6, ra=ra, sigmaa=1, rb = rb, 
#'                lambda = sqrt(1.25/1.75), power = 0.904, delta = 0.9)
#' power.mmrm.ar1(rho=0.6, ra=ra, sigmaa=1, rb = rb, 
#'                lambda = 1.25/1.75, power = 0.910, delta = 0.9)
#' power.mmrm.ar1(rho=0.6, ra=ra, sigmaa=1, rb = rb, 
#'                lambda = 1, power = 0.903, delta = 0.9)
#' power.mmrm.ar1(rho=0.6, ra=ra, sigmaa=1, rb = rb,
#'                lambda = 2, power = 0.904, delta = 0.9)
#' 
#' power.mmrm.ar1(N=81, ra=ra, sigmaa=1, rb = rb, 
#'                lambda = sqrt(1.25/1.75), power = 0.904, delta = 0.9)
#' power.mmrm.ar1(N=87, rho=0.6, ra=ra, sigmaa=1, rb = rb,
#'                lambda = 1.25/1.75, power = 0.910)
#' power.mmrm.ar1(N=80, rho=0.6, ra=ra, sigmaa=1, rb = rb, 
#'                lambda = 1, delta = 0.9)
#' power.mmrm.ar1(N=84, rho=0.6, ra=ra, sigmaa=1, rb = rb,
#'                lambda = 2, power = 0.904, delta = 0.9, sig.level = NULL)
#' 
#' # Extracting parameters from gls objects with AR1 correlation
#' 
#' # Create time index:
#' Orthodont$t.index <- as.numeric(factor(Orthodont$age, levels = c(8, 10, 12, 14)))
#' with(Orthodont, table(t.index, age))
#' 
#' fmOrth.corAR1 <- gls( distance ~ Sex * I(age - 11), 
#'   Orthodont,
#'   correlation = corAR1(form = ~ t.index | Subject),
#'   weights = varIdent(form = ~ 1 | age) )
#' summary(fmOrth.corAR1)$tTable
#' 
#' C <- corMatrix(fmOrth.corAR1$modelStruct$corStruct)[[1]]
#' sigmaa <- fmOrth.corAR1$sigma *
#'           coef(fmOrth.corAR1$modelStruct$varStruct, unconstrained = FALSE)['14']
#' ra <- seq(1,0.80,length=nrow(C))
#' power.mmrm(N=100, Ra = C, ra = ra, sigmaa = sigmaa, power = 0.80)
#' power.mmrm.ar1(N=100, rho = C[1,2], ra = ra, sigmaa = sigmaa, power = 0.80)
#' 
#' @export power.mmrm.ar1
power.mmrm.ar1 <- function(N = NULL, rho = NULL,
  ra = NULL, sigmaa = NULL, rb = NULL, sigmab = NULL,
  lambda = 1, times = seq_along(ra),
  delta = NULL, sig.level = 0.05, power = NULL,
  alternative = c("two.sided", "one.sided"),
  tol = .Machine$double.eps^2)
{
  if (sum(vapply(list(N, rho, delta, power, sig.level), is.null, logical(1))) != 1L)
    stop("exactly one of 'N', 'rho', 'delta', 'power', and 'sig.level' must be NULL")
  alternative <- match.arg(alternative)
  if (!is.numeric(times) || length(times) != length(ra) || length(times) < 1L ||
      any(!is.finite(times)) || any(diff(times) <= 0))
    stop("'times' must be finite, strictly increasing, and match 'ra'")
  if (is.null(rho) && length(times) < 2L)
    stop("at least two visits are required to solve for 'rho'")
  solving.rho <- is.null(rho)
  calculate <- function(r) {
    if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || abs(r) >= 1)
      stop("'rho' must be a finite scalar strictly between -1 and 1")
    distance <- abs(outer(times, times, "-"))
    if (r < 0 && any(abs(distance - round(distance)) > 1e-8))
      stop("negative 'rho' requires integer time differences")
    correlation <- r^distance
    power.mmrm(N = if (solving.rho) NULL else N,
      Ra = correlation, ra = ra, sigmaa = sigmaa,
      rb = rb, sigmab = sigmab, lambda = lambda, delta = delta,
      sig.level = sig.level, power = power, alternative = alternative, tol = tol)
  }
  if (is.null(rho)) {
    # Restrict the search to the conventional nonnegative AR(1) branch.
    difference <- function(r) calculate(r)$N - N
    limits <- c(0, 1 - 1e-8)
    ends <- vapply(limits, difference, numeric(1))
    if (prod(sign(ends)) > 0)
      stop("no AR(1) correlation in [0, 1) gives N = ", signif(N, 6),
           "; N ranges from ", signif(ends[2] + N, 6), " (rho near 1) to ",
           signif(ends[1] + N, 6), " (rho = 0) for these inputs")
    rho <- if (any(ends == 0)) limits[ends == 0][1] else
      uniroot(difference, limits, f.lower = ends[1], f.upper = ends[2],
              tol = tol)$root
  }
  result <- calculate(rho)
  result$rho <- rho
  result$times <- times
  result
}

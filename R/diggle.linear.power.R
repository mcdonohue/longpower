#' Sample size calculations for difference in slopes between two groups.
#' 
#' This function performs the sample size calculation for difference in slopes 
#' between two groups. See Diggle, et al (2002) and package vignette for more details.
#' 
#' @param n sample size per group
#' @param delta group difference in slopes
#' @param t the observation times
#' @param sigma2 the residual variance
#' @param R the working correlation matrix (or variance-covariance matrix if
#' \code{sigma2} is 1). If \code{R} is a scalar, an exchangeable working
#' correlation matrix will be assumed.
#' @param sig.level Type I error
#' @param power power
#' @param alternative one- or two-sided test
#' @param tol retained for compatibility; analytic inversions are used.
#' @return The number of subjects required per arm to attain the specified
#' \code{power} given \code{sig.level} and the other parameter estimates.
#' @author Michael C. Donohue, Steven D. Edland
#' @seealso \code{\link{lmmpower}}, \code{\link{diggle.linear.power}}
#' @references Diggle P.J., Heagerty P.J., Liang K., Zeger S.L. (2002)
#' \emph{Analysis of longitudinal data}. Second Edition. Oxford Statistical
#' Science Series.
#' @keywords power sample size mixed effects random effects
#' @examples
#' 
#' \dontrun{
#' browseVignettes(package = "longpower")
#' }
#' 
#' # Reproduces the table on page 29 of Diggle et al
#' n <- 3
#' t <- c(0,2,5)
#' rho <- c(0.2, 0.5, 0.8)
#' sigma2 <- c(100, 200, 300)
#' tab <- outer(rho, sigma2, 
#'       Vectorize(function(rho, sigma2){
#'         ceiling(diggle.linear.power(
#'           delta=0.5,
#'           t=t,
#'           sigma2=sigma2,
#'           R=rho,
#'           alternative="one.sided",
#'           power = 0.80)$n[1])}))
#' colnames(tab) <- paste("sigma2 =", sigma2)
#' rownames(tab) <- paste("rho =", rho)
#' tab
#' 
#' # An Alzheimer's Disease example using ADAS-cog pilot estimates
#' # var of random intercept
#' sig2.i <- 55
#' # var of random slope
#' sig2.s <- 24
#' # residual var
#' sig2.e <- 10
#' # covariance of slope and intercept
#' cov.s.i <- 0.8*sqrt(sig2.i)*sqrt(sig2.s)
#' 
#' cov.t <- function(t1, t2, sig2.i, sig2.s, cov.s.i){
#'         sig2.i + t1*t2*sig2.s + (t1+t2)*cov.s.i 
#' }
#' 
#' t <- seq(0,1.5,0.25)
#' n <- length(t)
#' R <- outer(t, t, function(x,y){cov.t(x,y, sig2.i, sig2.s, cov.s.i)})
#' R <- R + diag(sig2.e, n, n)
#' 
#' diggle.linear.power(delta=1.5, t=t, R=R, sig.level=0.05, power=0.80)
#' 
#' @importFrom stats coef qnorm pnorm uniroot
#' 
#' @export diggle.linear.power
diggle.linear.power <-
function(n=NULL, delta=NULL, t=NULL, sigma2=1, R=NULL, 
         sig.level=0.05, power=NULL,
         alternative=c("two.sided", "one.sided"),
         tol = .Machine$double.eps^2)
{
  if (sum(sapply(list(n, delta, sigma2, power, sig.level), is.null)) != 1) 
      stop("exactly one of 'n', 'delta', 'sigma2', 'power', and 'sig.level' must be NULL")
  if (!is.null(sig.level) && !is.numeric(sig.level) || any(0 > 
      sig.level | sig.level > 1)) 
      stop("'sig.level' must be numeric in [0, 1]")
  alternative <- match.arg(alternative)

  if(is.null(dim(R))) R = matrix(R, length(t), length(t)) + diag(1-R,length(t))
  
  xi <- solve(rbind(1, t) %*% solve(R) %*% cbind(1, t))[2, 2]
  if (is.null(sigma2)) {
    z <- qnorm(sig.level / ifelse(alternative == "two.sided", 2, 1), lower.tail = FALSE) +
      qnorm(power)
    if (z <= 0) stop("target power must exceed the zero-effect power")
    sigma2 <- n * delta^2 / (2 * xi * z^2)
  } else {
    calculated <- .longpower_normal(n, delta, power, sig.level,
                                   2 * sigma2 * xi, alternative)
    n <- calculated$n
    # Preserve the supplied sign; the calculation uses the effect magnitude.
    if (is.null(delta)) delta <- calculated$delta
    power <- calculated$power
    sig.level <- calculated$sig.level
  }

  METHOD <- "Longitudinal linear model slope power calculation (Diggle et al 2002, page 29)"
  structure(list(N=2*n, n = c(n,n), delta = delta, sigma2 = sigma2, R = R, sig.level = sig.level, 
        power = power, alternative = alternative, 
        note = "N is *total* sample size and n is sample size in *each* group",
        method = METHOD), class = "power.longtest")
}

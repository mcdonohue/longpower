# Invert the normal approximation used throughout the package. For two-sided
# tests this retains the historical dominant-tail approximation (alpha / 2 at
# zero effect), rather than silently changing the published sample sizes.
.longpower_normal <- function(n, delta, power, sig.level, variance,
                              alternative) {
  scalar <- function(x, name, lower, upper = Inf, strict = FALSE) {
    invalid <- !is.numeric(x) || length(x) != 1L || !is.finite(x)
    if (!invalid) invalid <- if (strict) x <= lower || x >= upper else
      x < lower || x > upper
    if (invalid)
      stop("'", name, "' must be a finite numeric scalar ",
           if (strict) "in (" else "in [", lower, ", ", upper,
           if (strict) ")" else "]")
  }
  scalar(variance, "variance", 0, strict = TRUE)
  if (!is.null(n)) scalar(n, "sample size", 0, strict = TRUE)
  if (!is.null(delta)) {
    scalar(delta, "delta", -Inf)
    delta <- abs(delta)
  }
  if (!is.null(power)) scalar(power, "power", 0, 1, strict = TRUE)
  if (!is.null(sig.level)) scalar(sig.level, "sig.level", 0, 1, strict = TRUE)
  sides <- if (alternative == "two.sided") 2 else 1
  if (is.null(sig.level)) {
    sig.level <- sides * pnorm(qnorm(power) - delta * sqrt(n / variance))
    if (sig.level > 1)
      stop("target power is unattainable for any 'sig.level' in [0, 1]")
  } else if (is.null(power)) {
    power <- pnorm(delta * sqrt(n / variance) - qnorm(sig.level / sides, lower.tail = FALSE))
  } else {
    z <- qnorm(sig.level / sides, lower.tail = FALSE) + qnorm(power)
    if (z < 0)
      stop("target power must be at least the zero-effect power")
    if (is.null(n)) {
      n <- if (delta == 0) Inf else variance * (z / delta)^2
    } else {
      delta <- z * sqrt(variance / n)
    }
  }
  # Scalars extracted from named covariance diagonals carry visit labels.
  # Keep result attributes independent of how the same numeric input was selected.
  lapply(list(n = n, delta = delta, power = power, sig.level = sig.level), unname)
}

# Information for a saturated vector of visit means under monotone dropout.
.longpower_visit_variance <- function(R, retention, name) {
  if (!is.matrix(R) || !is.numeric(R) || nrow(R) < 1L ||
      nrow(R) != ncol(R) || any(!is.finite(R)) ||
      !isTRUE(all.equal(unname(R), unname(t(R)), tolerance = 1e-8)) ||
      any(abs(diag(R) - 1) > 1e-8))
    stop("'", name, "' must be a symmetric correlation matrix with unit diagonal")
  tryCatch(chol(R), error = function(e)
    stop("'", name, "' must be positive definite"))
  if (!is.numeric(retention) || length(retention) != nrow(R) ||
      any(!is.finite(retention)) || any(retention <= 0 | retention > 1) ||
      any(diff(retention) > 0))
    stop("retention must match '", name,
         "', be positive and nonincreasing, and not exceed 1")
  probability <- -diff(c(retention, 0))
  information <- matrix(0, nrow(R), nrow(R))
  for (j in seq_len(nrow(R))) {
    if (probability[j] == 0) next
    index <- seq_len(j)
    information[index, index] <- information[index, index, drop = FALSE] +
      probability[j] * solve(R[index, index, drop = FALSE])
  }
  solve(information)[nrow(R), nrow(R)]
}

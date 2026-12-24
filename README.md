# longpower: Sample Size Calculations for Longitudinal Data

<!-- badges: start -->
[![R-CMD-check](https://github.com/mcdonohue/longpower/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mcdonohue/longpower/actions/workflows/R-CMD-check.yaml)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/longpower)](https://cran.r-project.org/package=longpower)
[![](https://cranlogs.r-pkg.org/badges/longpower)](https://cran.r-project.org/package=longpower)
<!-- badges: end -->


Compute power and sample size for linear models of longitudinal data. Supported models include mixed-effects models and models fit by generalized least squares and generalized estimating equations.

## To install via CRAN:

```r
install.packages("longpower")
```

## To install via github:

```r
# install.packages('remotes')
remotes::install_github("mcdonohue/longpower")
```

## Models fitted with mmrm

For a difference between arms at the last visit, supply a fitted `mmrm` model,
prospective retention, and an effect in outcome units:

```r
library(mmrm)
fit <- mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + us(AVISIT | USUBJID),
            data = fev_data)
longpower::power.mmrm(object = fit, ra = c(1, 0.9, 0.8, 0.7),
                     delta = 2, power = 0.8)
```

The residual covariance supplies correlations and the last-visit SD. Retention
follows the fitted covariance's visit order and assumes monotone dropout. A
separate fit can be supplied as `objectb`; grouped covariance models require
explicit `group` and `groupb` labels. Arm-specific SDs are used separately.

For a difference in slopes, `lmmpower(fit, parameter = "time", t = ...,
pct.change = 0.3, power = 0.8)` supports continuous-time pilot mean models with
`method = "diggle"` or `"liuliang"`. Categorical-visit pilot models can supply
covariance with an explicitly chosen slope difference `delta`. See
`vignette("mmrm", package = "longpower")` for examples and assumptions.

## Effective-SD approximations

When a pilot gives the standard error of the estimator the trial will use,
`effective.sd()` and `power.effective.sd()` scale its variance by 1/N:

```r
e <- longpower::effective.sd(se = 0.2, pilot.n = 100, pilot = "placebo",
                             count.basis = "randomized")
longpower::power.effective.sd(e, delta = 0.5, power = 0.8)
```

The target difference must be chosen explicitly; the pilot estimate is not
used. See `vignette("effective-sd", package = "longpower")` for assumptions,
fitted-model contrasts, and sensitivity scenarios, and
`vignette("power-curves", package = "longpower")` for a comparison of the
package's methods, including native versus naive attrition adjustments.

## Spline cLDA and simulation

`spline.clda.basis()`, `spline.clda.columns()`, and `spline.clda.contrast()`
support a natural-cubic-spline cLDA fitted with `mmrm` and unstructured
covariance; `design.information()` gives expected-information power for the
actual mean design under monotone dropout. See
`vignette("spline-clda", package = "longpower")` and
`vignette("simulation-planning", package = "longpower")`.
`longpower.spec()` and `power.simulate()` check any of the package's
analytic calculations by repeated refits.

Effect uncertainty ranges are conditional on the pilot covariance. If an effect
interval includes zero, its upper sample-size bound is infinite. The package
retains its dominant-tail normal approximation for two-sided power, which
returns `sig.level / 2` at zero effect; these are large-sample calculations,
without a Kenward-Roger or Satterthwaite adjustment.

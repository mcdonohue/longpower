# longpower 1.1.0

## New features

* Add support for models fitted with the optional `mmrm` package.
  `power.mmrm()` accepts fitted models for last-visit endpoint calculations,
  including separate arm-specific fits and grouped covariance structures.
* Add a `lmmpower.mmrm()` method for slope calculations using the Diggle and
  Liu-Liang methods. Proportional slope effects require a continuous-time
  coefficient; categorical-visit pilots can supply covariance for an explicit
  slope difference.
* Add effective-SD approximations. `effective.sd()` records the standard error
  of a specific scalar pilot estimator or linear contrast, from a raw value or
  from Gaussian `lm`, `lmer`, `lme`, `gee`, or `mmrm` fits, together with the
  participant counts, count basis, covariance provenance, and assumptions.
  `power.effective.sd()` gives normal-approximation power, sample size,
  detectable effect, or significance level for a two-arm trial, scaling the
  variance by 1/N. Placebo-only pilots may change allocation under a
  common-precision assumption; two-arm pilots keep the pilot allocation.
  Adjusted (for example Kenward-Roger) `mmrm` covariance is refused unless
  heuristic scaling is explicitly accepted.
* Add a natural-cubic-spline cLDA workflow (Donohue et al. 2023):
  `spline.clda.basis()` stores a prespecified basis centered at baseline,
  `spline.clda.columns()` gives numeric basis and treatment-product columns
  for `mmrm::mmrm()` with unstructured covariance, `spline.clda.contrast()`
  builds the final-time contrast from design-row differences, and
  `clda.design()` gives categorical or spline cLDA design rows.
* Add `design.information()` and `power.design.information()` for the
  expected-information variance of a scalar contrast under a fixed schedule,
  known or plug-in covariance, and monotone dropout, for any mean design
  (categorical cLDA, spline cLDA, baseline-adjusted MMRM).
* Add `longpower.spec()` and `power.simulate()` for repeated-refit
  simulation of any design covered by the analytic functions (Diggle,
  Liu-Liang, Edland, Hu-Mackey-Thomas, CPRM, `power.mmrm()`, AR(1), and
  categorical or spline cLDA) or a custom design. Specifications reproduce
  the analytic sample sizes exactly; `power.simulate()` refits known-covariance
  GLS, `mmrm`, `lmer`, baseline-adjusted MMRM, or a user function, supports
  misspecified means, outcome-dependent dropout, and off-schedule visits,
  and uses reproducible per-replicate streams, common random numbers,
  portable parallelism, resumable output, and failure accounting.
  `design.information()` also accepts a specification.
* The Hu, Mackey, and Thomas formula assumes a common intercept for both
  groups (documented in `longpower.spec()`); the Edland formula estimates
  one intercept per group.
* Add an installed scenario study (`inst/simulation/clda-scenarios.R`)
  comparing baseline-adjusted MMRM, categorical cLDA, and spline cLDA, with
  a stored bounded validation run (`inst/extdata`). With off-schedule
  visits it scores each analysis against both the exact-time and the
  nominal-visit estimand.
* Add vignettes `spline-clda` and `simulation-planning`, and extend
  `power-curves` with the endpoint analyses and simulation checks.
  Its figures now use ggplot2 (Suggests), with coincident curves drawn
  once, pilot curves shown as differences from the oracle, and simulation
  results shown as calibration dot plots.
* `vignette("simulation-planning")` shows how to check a pilot-based
  calculation by simulation: fit a mixed model, compute the sample size with
  `lmmpower()`, build the matching `longpower.spec()` from the fitted variance
  components, and simulate trials with `power.simulate()` (#2).
* Add `retention.to.pattern()` to convert monotone visit retention, as used by
  `power.mmrm()`, to the last-visit probabilities `p` used by Edland, Hu, and
  CPRM calculations.
* Add vignettes `effective-sd` (a tutorial on effective-SD approximations) and
  `power-curves` (power curves across the package's workflows, including a
  comparison of native monotone-attrition adjustments with naive
  final-completer deflation).

## Bug fixes

* The `power.mmrm.ar1()` example that reproduces Table 2 of Lu, Luo, and
  Chen (2008) used linear retention. The published table uses constant
  attrition per interval, with retention `(1 - aJ)^((j - 1)/(J - 1))` at
  visit `j`. The example now reproduces all 24 published cells, and the test
  compares against the published values rather than the previous output.
  `power.mmrm.ar1()` itself was correct (#8).

* Fix `lmmpower()` uncertainty calculations when sample size is fixed.
  Return bounds for the quantity being calculated, account for effect intervals
  containing zero, and order limits correctly for negative pilot slopes.
  `n.CI` now contains two bounds for group 1, rather than concatenated arm sizes.
* Stop inferring uncertainty in a detectable effect from pilot slope limits
  alone. Explicit effect limits continue to take precedence.
* Correct MMRM calculations with different endpoint SDs in the two arms by
  applying each arm's own variance. Include total sample size `N` in results.
* Forward intercept-slope covariance and dropout probabilities to the Edland
  method. Include baseline-only dropout patterns in Edland and CPRM information
  calculations, and use the correct second-arm variances in CPRM.
* Use analytic inversions of the existing normal approximations for Diggle,
  Liu-Liang, Hu, Edland, CPRM, and MMRM calculations, avoiding invalid
  root-selection branches. Edland and CPRM now reject a target power below the
  zero-effect power or outside (0, 1), instead of returning a sample size or
  effect that does not achieve it.
* `lmmpower(method = "edland")` no longer fails when intercept variance and
  intercept-slope covariance are omitted under complete follow-up, where they
  do not affect the slope variance. They remain required with dropout.
* `edland.linear.power()` and `cprm.power()` now default `sig2.int` and
  `sig.b0b1` to `NULL` rather than 0, so the documented requirement to supply
  them with dropout (`p` or `p_2`) is enforced. Previously a zero intercept
  variance and covariance were silently assumed. Results with complete
  follow-up are unchanged.
* Preserve group-1 sample size under unequal Liu-Liang allocation, expand scalar
  correlations using the number of observation rows, and forward explicit
  effects in the GEE method.
* Reject unsupported fitted-model structures and invalid covariance, retention,
  allocation, or Hu variance/probability inputs in the affected methods.
  `lmmpower()` now stops for objects of an unsupported class instead of
  silently ignoring them.
* `lmmpower()` for `mmrm` fits warns when the per-visit pilot means of the
  selected coefficient's column are inconsistent with `t` (for example,
  different time units or a baseline covariate), and spatial covariance
  structures are identified by their `sp_` type prefix.
* `power.mmrm.ar1()` gives an informative error when no nonnegative AR(1)
  correlation achieves the requested `N`.
* Remove incidental names from scalar calculation results and preserve the
  complete object returned invisibly by `print.power.longtest()`.

These corrections change some results for unequal-variance and dropout designs.

## Documentation and tests

* Compare baseline-adjusted change-score MMRM and raw-score cLDA explicitly in
  the power-curve vignette. Label the unadjusted raw-score endpoint as a
  reference, and use actual conditional baseline adjustment in the attrition
  comparisons. Use vector figures, a high-resolution bitmap fallback, and
  less crowded panel layouts for sharper HTML/RStudio viewing.

* Add a vignette for fitted `mmrm` models and effect uncertainty ranges; update
  the README and reference documentation, including sample-size conventions,
  endpoint effect units, approximation assumptions, and pilot-uncertainty limits.
* Expand regression and fitted-model integration tests, normalize rounded
  probabilities in the Hu reference fixture, and correct documentation tags,
  examples, and typographical errors. Tests that need the optional `gee`
  package are skipped when it is unavailable.
* Document that a vector `delta` in `liu.liang.linear.power()` gives a
  one-degree-of-freedom approximation, not an omnibus Wald test.
* Correct citation details for Diggle et al. (2002), Lu, Luo, and Chen (2008),
  Hu, Mackey, and Thomas (2021), and Ard and Edland (2011).

## Submission summary

This is a feature release (1.0.27 to 1.1.0). It adds natural-cubic-spline
cLDA power calculations, a general expected-information helper
(`design.information()`), and a simulation framework (`longpower.spec()`,
`power.simulate()`), along with bug fixes. See NEWS.md for details.

New dependencies are `splines` and `parallel` (base R) in Imports, and
`mmrm`, `emmeans`, and `ggplot2` in Suggests. Suggested packages are used
conditionally. Long-running simulations are skipped on CRAN, refit examples
are in `\donttest{}`, and vignettes read stored results, so the full check
takes about one minute.

## Test environments

* local macOS 27.2 (aarch64), R 4.5.2
* GitHub Actions: ubuntu-latest (R devel, release, oldrel-1),
  windows-latest (R release), macos-latest (R release)
* win-builder (R devel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.

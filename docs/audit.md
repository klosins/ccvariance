# Econometric and test audit

Audited 2026-11-09. This repository contains one R package, `ccvariance`, with
front-end design/fit functions and back-end graph, weight, and variance functions.
The user's existing interface work was retained.

## Findings and changes

The initial development suite passed 121 assertions, but `R CMD check` failed
before running tests: `tests/testthat.R` assumed a `--file` argument. The helper
also sourced every implementation file, masking the loaded namespace. Coverage
could not run with that harness. Tests now use the installed package through
`test_check()`, or the package namespace loaded by `test_local()`.

Fixed the following issues:

- Joint probability matrices could violate marginal probability bounds. Both
  interfaces now reject these inputs, along with non-finite outcomes,
  denominators and tolerances, invalid component labels, ambiguous identifiers,
  duplicate probability names, and empty simulated designs.
- Small positive joint probabilities were silently rounded to zero at `1e-12`,
  changing the unobservability graph. Supplied probabilities now retain positive
  values, including the `1e-14` regression example. For permutation designs,
  impossible events are identified from integer footprint sizes and period
  capacities rather than a probability cutoff. This also prevents positive
  roundoff from turning an impossible event into an observable pair.
- Combinatorial counts could overflow in large permutation designs. Ratios now
  use log combinations and only iterate over feasible intersection sizes.
  A 1,040-storm regression test checks the resulting probabilities against
  elementary closed forms.
- A fit could use a different treatment column from its design, or an observed
  treatment pair that the design declares impossible. These now raise errors.
- Custom components could split jointly unobservable cells, invalidating the
  CC slack construction. Such component specifications now raise errors.
- Summaries clamped negative variances for standard errors, but default
  confidence intervals returned NaNs. A `confint.cc_fit` method now applies the
  same convention; the raw variance remains available from `vcov()`.
- Installed help pages were missing, and a Unicode error string produced a
  portability warning. Generated the Rd documentation, preserved optional
  generic registration, and corrected the string. Build exclusions keep local
  analysis outputs out of the source package.

The cycle simulation script has a self-contained fixture under
`tests/testthat/scripts/` so its regression tests also run on the installed
package. Keep that fixture synchronized when changing `scripts/neyman_jackknife_cycle.R`.

## Econometric checks

The mathematical reference is Klosin and Roth, *Simple Standard Errors for
Complicated (Quasi-)Experimental Designs*, [Sections 3 and 6.1](https://arxiv.org/html/2610.12674v1).

The backend implements `V_kl = pi_kl / (pi_k pi_l) - 1`, slack equal to one
within components and `-1/(C-1)` between components, and the observable-pair
inverse-probability quadratic form. The two-arm encoding uses signed outcomes
and denominator N, whereas the generic finite-population mean defaults to K.

Independent tests establish the following on finite assignment distributions:

- HT is unbiased with heterogeneous treatment probabilities and effects.
- Its expected CC variance minus its true variance equals the analytic slack
  `C/(C-1) sum_c (T_c - mean(T))^2 / N^2`, where T denotes the component effect
  totals. Existing sharp-null and cycle-exposure checks remain in place.
- Under complete randomization with three treated and three controls, all
  three estimators reduce to difference in means and the variance equals
  `s1^2/n1 + s0^2/n0` for every assignment.
- Hájek equals inverse-probability WLS and OLS equals unweighted regression.
  Both variance inputs match a separate scalar implementation of the
  estimating equations with unequal probabilities. Adding a constant preserves
  both estimates and variances; scaling outcomes scales variances quadratically.
- Chunked variance calculations agree with the scalar implementation and their
  probability-weighted expectation equals the population quadratic form.
- Formula-based probabilities agree with exhaustive storm permutations,
  including overlapping footprints, unequal period capacities and an empty
  period. Structural zero patterns are checked exactly, since approximate
  equality alone would miss graph errors.
- Long-draw input with omitted untreated rows agrees with complete input.
  Data row order, sparse probability input, optional model integrations, and
  standard model methods are exercised.

## Interpretation and remaining limits

For HT with valid known design probabilities, the CC variance is unbiased for
an upper bound. This does not imply exact normal confidence-interval coverage.
Hájek and OLS use fitted residuals in a first-order linearization. Their
plug-in variances can be downward biased in finite samples; the paper discusses
this issue explicitly. Documentation now distinguishes these claims. OLS
usually targets probability-weighted arm means rather than the population ATE.
Dropping zero/one-probability units changes the target to the retained population;
it does not imply those excluded units have zero causal effects.

Coverage measures exercised R expressions/lines, not all branches, all possible
designs, or statistical coverage of confidence intervals. The simulations here
do not establish uniform confidence-interval coverage across designs. In
particular, normal inference still needs an appropriate central limit theorem.
Empirical draws may misclassify rare events as impossible, and pairwise bounds
do not certify that an arbitrary supplied matrix corresponds to a globally
realizable assignment distribution. Users must supply a valid design. The
implementation uses dense matrices even when input probabilities are sparse,
so large panels remain limited by quadratic memory use.

## Reproduction

```r
testthat::test_local()
x <- covr::package_coverage()
print(x)
covr::zero_coverage(x)
```

```sh
R CMD build . --no-build-vignettes --no-manual
R CMD check ccvariance_0.0.0.9000.tar.gz --no-manual --no-build-vignettes
```

Final validation: 497 passing assertions, no failures, warnings or skips,
and 100% measured coverage in every R source file, with no uncovered expressions. `R CMD check` passed with no errors, warnings or notes.
The environment could not reach the CRAN index; installed dependencies were
sufficient for every check and optional integration test.

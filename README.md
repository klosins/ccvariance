
# ccvariance

## Standard errors for when treatment is correlated across units

- `ccvariance` provides standard errors for regression estimates when
  treatments are correlated across units, following Klosin & Roth,
  *Simple Standard Errors for Complicated (Quasi-)Experimental Designs*.

- In quasi-experimental designs, treatment is often not assigned to
  units independently of one another, and treatment assignment may be a
  function of unit characteristics.

- For example, a huurican can hit many neighbouring counties, and so the
  treatment of being hit by a hurricane is not independent between
  groups. In addition, certain counties closest to the ocean are most
  likely to be hit by a hurricane.

- Estimating standard errors by clustering by unit can miss the
  underlying assignment of treatment across units. This causes
  misestimated standard errors and misstated precision of the treatment
  estimate.

- This package supplies standard errors that take into account the
  underlying treatment assignment across units, ensuring correctly
  stated precision of treatment effects.

- The standard error estimates can work with previously estimated models
  `fixest::feols()` or `lm()`

## Installion

- Install the package from GitHub

``` r
pak::pak("klosins/ccvariance")
library(ccvariance)
```

## Estimate CC standard errors for an estimated model

- Take the example of the effect of a large storm on county-level
  employment.
- Storms can exhibit complex dependence across units.
  - First, a single storm can hit multiple counties at the same time
  - Second, some counties that are closer to the coast, are more likely
    to be hit by a storm in any given year
- Using the `ccvariance::simulate_storms`, we can generate data on the
  effect of a storm on county-level employment
- Explain the DGP and underlying model

``` r
set.seed(1)

panel <- simulate_storms(n_counties = 40, n_years = 15, tau = -2)
head(panel)
#>   county year           storm hit employment
#> 1      1    1         storm_1   1   48.24893
#> 2      2    1         storm_1   1   50.49931
#> 3      3    1 storm_1;storm_3   1   50.95185
#> 4      4    1         storm_1   1   50.99166
#> 5      5    1         storm_1   1   52.37828
#> 6      6    1         storm_1   1   51.84993
```

- Fit the

``` r
library(fixest)

fit <- feols(employment ~ hit | county + year, data = panel,
             vcov = ~county)
```

- To calculate the CC standard errors, we need to provide the treatment
  assignment process so that the package can construct the treatment
  dependence structure

- That is, how was treatment assigned across units? A design states
  which other treatment assignments could have happened, and their joint
  probabilities across the units

- For our storm example, we might assume that any given storm could
  occur in any year, but would always hit the same counties. This means
  that storms are exchangeible across years

- We would specify this with `cc_design`, where we specify, the data,
  the design approach, and the other units in the design

- The key approach is specifying a formula of the design approach with
  general `treatment ~ across | together`.

- For the storms, our design process is `hit ~ year | storm`. This says
  that the `hit` variable is the treatment whose dependence we need to
  establish, the treatment is exchangeible across year, and the
  footprint of the `storm`, which can affect multiple counties, is the
  underlying driver of any unit-level treatment.

- It is because of this underlying depdence that a storm can affect
  multiple counties that clustered standard errors can misstate the
  estimate precision

- So we would provide our design process as

``` r
des <- cc_design(panel, hit ~ year | storm, unit = "county")
```

- For additional details on different designs see [Describing the
  design](guide/designs.md)

- By specifying the treatment design as a formula, the package will
  evaluate the joint treatment probabilities from the dataset itself.
  For other methods of inputting the method see: [Design
  input](guide/design_input.md)

- Now that we’ve specified the design, `cc_summary(fit, des)` reports
  the regression’s coefficients with CC standard errors, p-values, and
  confidence sets.

``` r
cc_summary(fit, des)
#> Regression coefficients with CC (restricted residuals, design bread) standard errors
#> 
#>     Estimate Std. Error 95% low 95% high z value Pr(>|z|)    
#> hit  -2.0277     0.3219 -2.2216  -1.8344  -6.298 3.01e-10 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> N = 600  CC components = 288 
#> Std. errors, z-stats and p-values test against the null of zero. Confidence intervals are from test inversion.
```

- The standard error estimates default to using restricited residuals.
- This means that the confidence intervals may not be symmetric, and are
  found through test inversion
- For other options of standard error estimation, please see
  [Standard-error options](guide/standard-errors.md)

## Testing the coverage with the sharp null test

- A 95% confidence set should contain its target in about 95% of
  repeated treatment assignments

- We can test whether the CC confidence intervals achieve this coverage
  with the sharp null test

- The sharp null test uses a hypothesis that the treatment effect is
  zero, and the treated outcome is the same as the untreated outcome for
  every unit

- Under the sharp null hypothesis, the outcome would be unchanged under
  every permutation of the treatment assignment

- Across redrawing of the treatment, we measure when the CC confidence
  intervals contain the

- In our example, this means that we can hold employment fixed, while
  resampling treatment draws with our treatment design.

- Each draw we estimate the confidence interval for the treatment
  effect, and count if the null treatment estimate of zero is within
  each draw’s confidence interval.

- In the example below, we do this over 500 bootstrap draws

- We compare against conifdence intervals from clustered standard errors
  at the county level

``` r
set.seed(1)
cc_sharp_null(fit, des, B = 500, compare = \(f) vcov(f, vcov = ~county))
#> Sharp-null check: outcomes fixed, treatment redrawn from the design
#> 500 assignments, CC with restricted residuals, design bread
#> 
#> Calibration (nominal coverage 95%)
#>  term     method null_mean    sd    bias coverage reject_zero
#>   hit         CC   0.00165 0.182  0.0576    0.950       0.052
#>   hit comparison   0.00165 0.182 -0.4339    0.854       0.146
```

- `coverage` shows the fraction of confidence sets containing
  `null_mean`. We see that CC coverage of 0.95 alongside
  county-clustered coverage of 0.85 would mean that CC confidence sets
  contain their target in about 95 out of 100 assignments, while
  county-clustered sets do so in only 85. This would support using CC
  inference for this design under the sharp null
- `bias`: the mean estimated variance evaluated at `null_mean`, divided
  by the variance of coefficients across redraws, minus one. A value
  close to zero is desirable; -0.40 means estimated variance is 40% too
  small on average.
- `sd`: the standard deviation of coefficients across redraws
- `null_mean`: the mean coefficient across redraws. Under the sharp
  null, this is expected to be close to zero
- `reject_zero`: the fraction of redraws rejecting a zero coefficient. A
  well-calibrated 5% test should reject about 5% of the time when the
  sharp-null coefficient target is zero.

## Using `modelsummary`

- Pass `cc_summary()` directly to `modelsummary()` to display CC
  inference confidence intervals

``` r
library(modelsummary)

modelsummary(
    list("CC" = cc_summary(fit, des), "Clustered by county" = fit),
    statistic = "conf.int",
    gof_map = c("nobs", "vcov.type"),
    output = "markdown"
)
```

|            | CC                                      | Clustered by county |
|------------|-----------------------------------------|---------------------|
| hit        | -2.028                                  | -2.028              |
|            | \[-2.222, -1.834\]                      | \[-2.207, -1.848\]  |
| Num.Obs.   | 600                                     | 600                 |
| Std.Errors | CC (restricted residuals, design bread) | by: county          |

## Further details

- [Describing the design](guide/designs.md): each way of stating how
  treatment was assigned
- [Inputting the design](guide/design_input.md): Other methods of
  inputting the treatment design
- [Standard-error options](guide/standard-errors.md): residual and bread
  choices, restricted-test confidence sets, and variance-matrix
  interfaces
- [Estimators using the design](guide/estimators.md): This package
  provides functions to estimate treatment effects, weighting the data
  the treatment propensities

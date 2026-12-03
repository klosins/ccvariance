
# ccvariance

## Standard errors for when treatment is correlated across units

`ccvariance` provides standard errors for regression estimates when
treatments are correlated across units, following Klosin & Roth, *Simple
Standard Errors for Complicated (Quasi-)Experimental Designs*.

In many empirical applications, researchers have a model of how treatment was randomly or quasi-randomly assigned. In simple settings, such as individually randomized or cluster-randomized experiments, conventional heteroskedasticity-robust or clustered standard errors provide familiar approaches to inference. However, in settings with more complicated assignment mechanisms, it is often unclear how to construct appropriate standard errors.

For example, when studying the economic effects of hurricanes, treatment assignments may be correlated across counties because a single hurricane can affect multiple locations. Clustering standard errors at the county level may fail to capture the dependence induced by the treatment assignment process.

The ccvariance package allows researchers to directly incorporate their assumptions about the treatment assignment mechanism into the construction of standard errors. The approach generalizes familiar variance estimators from simple experimental designs to settings with more complicated patterns of treatment dependence.

To use this package you need to have:

1.  A linear model that estimates the effect of a binary treatment. This
    package currently works with models estimated with `fixest::feols()`
    or `lm()`, and implements the estimators of Hájek and
    Horvitz-Thompson ([more details](guide/estimators.md)).
2.  A way to specify the design of the treatment assignment.

With those two things, this package supplies standard errors that take
into account the underlying treatment assignment across units, ensuring
correctly stated precision of treatment effects.

## Installation

Install the latest version of the package from GitHub

``` r
pak::pak("klosins/ccvariance")
library(ccvariance)
```

## Estimate CC standard errors for an estimated model

As an example, suppose we are interested in estimating the effect of
large, destructive storms on county-level employment. Storms can exhibit
complex dependence across units because a single storm can hit multiple
counties at the same time and counties that are closer to the coast are
more likely to be hit by a storm in any given year.

Suppose we have a panel dataset like the following, where `county` and
`year` are the group and time units, respectively, `storm` is the name
the large storms that hit each county, `hit` indicates treatment when a
county is hit by a storm in that year, and `employment` is the
percentage employment rate in that county-year ([see more on the example
data generating process](guide/DGP.md)).

    #>   county year           storm hit employment
    #> 1      1    1         storm_1   1   48.24893
    #> 2      2    1         storm_1   1   50.49931
    #> 3      3    1 storm_1;storm_3   1   50.95185
    #> 4      4    1         storm_1   1   50.99166
    #> 5      5    1         storm_1   1   52.37828
    #> 6      6    1         storm_1   1   51.84993

First, estimate the treatment effect as you normally would. For example,
we estimate the treatment effect of being hit by a large storm on county
employment with a two-way fixed effects model using the `fixest`
package:

``` r
library(fixest)

fit <- feols(employment ~ hit | county + year, data = panel)
```

The second piece you need to provide is the treatment assignment process
so that the package can construct the treatment dependence structure. We
often consider that the treatment is assigned \`randomly’, but for this
package, you need to be able to articulate the process of how treatment
was assigned across units.

For our storm example, we might consider that storms are assigned
randomly in that that any given storm could occur in any year, but would
always hit the same counties. This means in our treatment design, storms
are exchangeable across years.

### Specifying the treatment assignment in `ccvariance`

We now use the first function from this package, `cc_design`, where we
specify the treatment design, as well as the data and the other units in
the estimation.

The primary way to specify the treatment design is by providing a
formula of the design approach. For the storms example where storms are
exchangeable across years, our design process is specified as
`hit ~ year | storm`. This says that the `hit` variable is the treatment
whose dependence we need to establish, the treatment is exchangeable
across years, and the footprint of the `storm`, which can affect
multiple counties, is the underlying driver of any unit-level treatment.
It is because of this underlying dependence that a storm can affect
multiple counties that clustered standard errors can misstate the
estimate precision.

So we would provide our design process as:

``` r
des <- cc_design(data = panel, formula = hit ~ year | storm, unit = "county")
```

For additional details on specifying different designs see: [Describing
the design](guide/designs.md). For other methods of inputting the method
see: [Design input](guide/design_input.md).

### Estimating standard errors in `ccvariance`

Now that we’ve specified the design, `cc_summary(fit, des)` reports the
regression’s coefficients with CC standard errors, p-values, and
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

The default method of standard error estimation uses restricted
residuals. This means that the confidence intervals may not be symmetric
and are found through test inversion. For other options of standard
error estimation, see: [Standard-error
options](guide/standard-errors.md).

## Using `modelsummary`

You can pass `cc_summary()` directly to `modelsummary()` to produce
publication-ready regression tables with CC standard errors and confidence
intervals alongside other approaches to inference. Tables can be exported
in LaTeX, HTML, Word, and other formats supported by `modelsummary`.

In the example below, we use `modelsummary()` to report the same regression
estimates with CC and county-clustered standard errors and confidence
intervals side by side.

``` r
library(modelsummary)

modelsummary(
    list("CC" = cc_summary(fit, des), "Clustered by county" = fit),
    statistic = c("std.error", "conf.int"),
    gof_map = c("nobs", "vcov.type"),
    output = "markdown"
)
```

|            | CC                                      | Clustered by county |
|------------|-----------------------------------------|---------------------|
| hit        | -2.028                                  | -2.028              |
|            | (0.322)                                 | (0.089)             |
|            | \[-2.222, -1.834\]                      | \[-2.207, -1.848\]  |
| Num.Obs.   | 600                                     | 600                 |
| Std.Errors | CC (restricted residuals, design bread) | by: county          |

## Optional: A diagnostic check for standard errors

In addition to computing CC standard errors, ccvariance provides a simple diagnostic for evaluating and comparing the performance of different standard error estimators under a given research design.

By repeatedly redrawing treatment assignments while holding observed outcomes fixed, researchers can assess the calibration of standard errors under the sharp null of no treatment effects. This provides a useful check of whether different approaches to inference adequately account for the dependence induced by the treatment assignment mechanism.

This diagnostic can be used independently of the CC variance estimator, including by researchers who simply wish to assess the performance of their existing approach to inference.

### Implementation
Returning to our storm example, we can evaluate the performance of CC and county-clustered standard errors by holding employment fixed and reassigning storms across years. The function `cc_sharp_null()` implements this exercise using the treatment assignment mechanism we specified earlier.

Below, we compare the two variance estimators over 500 draws from the assignment distribution.

``` r
set.seed(1)
cc_sharp_null(fit, des, B = 500, compare = list("Clustered by county" = \(f) vcov(f, vcov = ~county)))
#> Sharp-null check: outcomes fixed, treatment redrawn from the design
#> 500 assignments, CC with restricted residuals, design bread
#> 
#> Calibration (nominal coverage 95%)
#>  term              method null_mean    sd    bias coverage reject_zero
#>   hit                  CC   0.00165 0.182  0.0576    0.950       0.052
#>   hit Clustered by county   0.00165 0.182 -0.4339    0.854       0.146
```
### Interpreting the results

Two particularly useful statistics are `coverage` and `bias`:

- **`coverage`** reports the fraction of confidence intervals that contain zero. For well-calibrated 95% confidence intervals, this number should be close to 0.95. In our example, CC achieves 95% coverage, while county-clustered standard errors achieve only 85.4% coverage.

- **`bias`** measures how much the variance estimator overstates or understates the true variance, approximated by the empirical variance of the treatment coefficient across repeated assignments. A value of zero indicates no bias. In our example, the CC variance estimator overestimates the variance by approximately 6%, while the county-clustered variance estimator underestimates it by approximately 43%.

The remaining output reports the mean treatment coefficient across assignments (`null_mean`), its empirical standard deviation (`sd`), and the fraction of tests that reject a zero treatment effect (`reject_zero`).

In this example, the diagnostic suggests that clustering at the county level does not adequately account for the dependence induced by the treatment assignment mechanism, whereas CC standard errors are well calibrated under the sharp null.

## Further details

There are many options for estimating standard errors and describing the
treatment design available in `ccvariance`. Please see the following
documentation:

- [Treatment design](guide/designs.md): Each way of stating how
  treatment was assigned under the permutation approach.
- [Inputting the design](guide/design_input.md): Other methods of
  inputting the treatment design
- [Standard-error options](guide/standard-errors.md): Residual and bread
  choices, restricted-test confidence sets, and variance-matrix
  interfaces.
- [Estimators using the design](guide/estimators.md): This package also
  provides functions to estimate treatment effects, weighting the data
  by the treatment propensities following Hájek and Horvitz-Thompson.

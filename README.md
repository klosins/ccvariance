
# ccvariance

## Standard errors for when treatment is correlated across units

The `ccvariance` package provides standard errors for regression estimates when
treatments are correlated across units, following Klosin & Roth, *Simple
Standard Errors for Complicated (Quasi-)Experimental Designs*.

In many empirical applications, researchers have a model of how treatment was randomly or quasi-randomly assigned. In simple settings, such as individually randomized or cluster-randomized experiments, conventional heteroskedasticity-robust or clustered standard errors provide familiar approaches to inference. However, in settings with more complicated assignment mechanisms, it is often unclear how to construct appropriate standard errors.

For example, consider the effect of rainfall on political participation, as in Madestam et al. (2013). A single rainstorm can affect multiple counties, so clustering standard errors by county may miss dependence across counties.

The ccvariance package allows researchers to directly incorporate their assumptions about the treatment assignment mechanism into the construction of standard errors. The approach generalizes familiar variance estimators from simple experimental designs to settings with more complicated patterns of treatment dependence.

## Getting started
Computing CC standard errors involves three steps:

1. **Estimate your regression model** as you normally would, using
   `fixest::feols()` or `lm()` or with a Hájek 
    Horvitz-Thompson estimator ([more details](guide/estimators.md)).
2. **Specify your treatment assignment mechanism** using `cc_design()`.
3. **Compute CC standard errors** using `cc_summary()`.

The basic workflow is:

``` r
fit <- feols(...)
des <- cc_design(...)
cc_summary(fit, des)
```
The package provides several ways to specify the treatment assignment
mechanism, including built-in formulas for common assignment schemes,
user-provided draws of counterfactual treatment assignments, and
directly supplied treatment probabilities.

## Installation

Install the latest version of the package from GitHub

``` r
pak::pak("klosins/ccvariance")
library(ccvariance)
```

## Worked example: Rainstorms and political rally attendance

Inspired by Madestam et al. (2013), we use a fully synthetic county-year panel to estimate the effect of rainstorms on attendance at political rallies.

This setting illustrates why conventional clustered standard errors may
be inappropriate: a single storm can affect multiple counties, and
different storms may affect overlapping sets of counties, making it
unclear at what level to cluster.

### Data
Suppose we have a panel dataset with one observation per county-year
and the following variables:

- `county`: County identifier.
- `year`: Year identifier.
- `storm`: Identifier(s) of the storms that hit the county in that year.
- `hit`: An indicator for whether the county was hit by a storm.
- `attendance`: An index of political rally attendance in the county.



```text
  county year           storm hit attendance
1      1    1         storm_1   1   48.24893
2      2    1         storm_1   1   50.49931
3      3    1 storm_1;storm_3   1   50.95185
4      4    1         storm_1   1   50.99166
5      5    1         storm_1   1   52.37828
6      6    1         storm_1   1   51.84993
```

  [see more on the example data generating process](guide/DGP.md)

### Step 1: Estimate your regression model

First, estimate the treatment effect as you normally would. For example,
we estimate the treatment effect of being hit by a rainstorm on rally
attendance with a two-way fixed effects model using the `fixest` package:

``` r
library(fixest)

fit <- feols(attendance ~ hit | county + year, data = panel)
```

No changes to the regression specification are needed to compute
CC standard errors.

### Step 2: Specify your treatment assignment mechanism

Rather than specifying a level of clustering, CC standard errors
require researchers to specify how treatment was assigned.

In randomized experiments, the assignment mechanism is known from
the randomization protocol. In quasi-experimental settings,
researchers can describe how they would generate counterfactual
treatment assignments, just as they would for a permutation test.

The `cc_design()` function constructs the design object needed
to compute CC standard errors.

Researchers can specify their assignment mechanism in three ways:

- A formula describing an exchangeable treatment assignment scheme.
- A set of simulated counterfactual treatment assignments.
- A matrix of marginal and joint treatment probabilities.

In our storm example, we assume that storms are exchangeable across
years, holding their geographic footprints fixed. That is, a storm
could have occurred in a different year but would have affected
the same set of counties.

The package has built-in support for this assignment mechanism,
so we can specify our design using a simple formula:

``` r
des <- cc_design(data = panel, formula = hit ~ year | storm, unit = "county")
```
The formula `hit ~ year | storm` tells the package that:

- `hit` is the treatment exposure of interest.
- `year` is the dimension across which storms are exchangeable.
- `storm` identifies the events whose geographic footprints are held fixed.

The package uses this information to construct the dependence
structure of treatment exposures across county-years. Researchers
do not need to manually simulate counterfactual assignments or
compute joint treatment probabilities.

**How do I specify my own research design?**

- For other exchangeable assignment schemes, including complete,
  stratified, and cluster randomization, see
  [Exchangeable treatment designs](guide/designs.md).
- For more general assignment schemes, see
  [Methods of specifying treatment design](guide/design_input.md),
  which describes how to provide simulated assignments or treatment
  probabilities directly.

### Step 3: Compute CC standard errors

Having estimated our regression model (`fit`) and specified our
treatment assignment mechanism (`des`), we can now compute CC
standard errors:

``` r
cc_summary(fit, des)
```
The function reports the regression estimates, CC standard errors,
p-values, and confidence intervals.

``` r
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

The coefficient estimate is unchanged from our original regression.
The standard errors and confidence intervals now account for the
treatment assignment mechanism specified in Step 2.

The output also reports the number of connected components (CC). The CC estimator performs well when the number of connected components is large. As a rule of thumb, we recommend exercising caution when there are fewer than 40 connected components. In our example, there are 288 connected components.

By default, the package uses restricted residuals and constructs
confidence intervals through test inversion. As a result, confidence
intervals need not be symmetric around the point estimate.
For alternative options, see
[Standard-error options](guide/standard-errors.md).

## Additional functionality

### Exporting regression tables with `modelsummary`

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

### An optional diagnostic check for standard errors

In addition to computing CC standard errors, ccvariance provides a simple diagnostic for evaluating and comparing the performance of different standard error estimators under a given research design.

By repeatedly redrawing treatment assignments while holding observed outcomes fixed, researchers can assess the calibration of standard errors under the sharp null of no treatment effects. This provides a useful check of whether different approaches to inference adequately account for the dependence induced by the treatment assignment mechanism.

This diagnostic can be used independently of the CC variance estimator, including by researchers who simply wish to assess the performance of their existing approach to inference.

#### Implementation
Returning to our storm example, we can evaluate the performance of CC and county-clustered standard errors by holding attendance fixed and reassigning storms across years. The function `cc_sharp_null()` implements this exercise using the treatment assignment mechanism we specified earlier.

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
#### Interpreting the results

Two particularly useful statistics are `coverage` and `bias`:

- **`coverage`** reports the fraction of confidence intervals that contain zero. For well-calibrated 95% confidence intervals, this number should be close to 0.95. In our example, CC achieves 95% coverage, while county-clustered standard errors achieve only 85.4% coverage.

- **`bias`** measures how much the variance estimator overstates or understates the true variance, approximated by the empirical variance of the treatment coefficient across repeated assignments. A value of zero indicates no bias. In our example, the CC variance estimator overestimates the variance by approximately 6%, while the county-clustered variance estimator underestimates it by approximately 43%.

The remaining output reports the mean treatment coefficient across assignments (`null_mean`), its empirical standard deviation (`sd`), and the fraction of tests that reject a zero treatment effect (`reject_zero`).

In this example, the diagnostic suggests that clustering at the county level does not adequately account for the dependence induced by the treatment assignment mechanism, whereas CC standard errors are well calibrated under the sharp null.

## Further documentation

- **How do I specify my research design?**
  [Exchangeable treatment designs](guide/designs.md) provides examples
  of built-in assignment mechanisms, including complete, stratified,
  and cluster randomization.

- **What if my assignment mechanism is not built into the package?**
  [Methods of specifying treatment design](guide/design_input.md)
  describes how to provide your own simulated treatment assignments
  or treatment probabilities.

- **What options are available for computing CC standard errors?**
  [Standard-error options](guide/standard-errors.md) describes
  alternative residual and bread choices, confidence interval
  construction, and how to obtain the estimated variance matrix.

- **Can I use CC standard errors with other treatment effect estimators?**
  [Estimators using the design](guide/estimators.md) describes how
  to estimate treatment effects using the Hájek and Horvitz-Thompson
  estimators.

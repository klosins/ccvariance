
# ccvariance

## Design-based standard errors with connected components

This package implements standard errors for estimates of casusal
estimates where the distribution of treatment exposures but may exhibit
dependence across units as per Klosin & Roth, Simple Standard Errors for
Complicated (Quasi-)Experimental Designs. This allows for standard
errors for general experimental designs.

## Installation

You can install the latest version of the package from github.

`r eval=FALSE # Install the latest version on github pak::pak("klosins/ccvariance")`

## Usage

``` r
library(ccvariance)
```

The following shows example usage of ccvariance in the context of
estimating the effect of a storm on county-level employment. For county
$i$ and year $t$, we have that county-year employment follows the
function:

$$\text{employment}_{it} = \alpha_{i} + \gamma_{t} + \tau \, \text{hit}_{it} + \varepsilon_{it}$$

Where $\alpha_{i}$ and $\gamma_{t}$ and county and year fixed effects,
respecitively, $hit_{it}$ equal 1 if it is hit by a storm and other
otherwise, and $\tau = -2$ is the percentage point reduction on
employment from being hit by a storm.

In this example, the probability of being hit by a storm is higher in
counties with lower employment. We assume that the underlying design
means that storms are exchangeable across years - that is, `storm_1`
could have occurred in any year and have affected the same counties.

The following shows the simulation off this model using the
`ccvariance::simulate_storms` data generating process function, and the
estimation of this model and standard errors.

``` r
set.seed(42)

panel <- simulate_storms(n_counties = 40, n_years = 15, tau = -2)
head(panel)
#>   county year   storm hit employment
#> 1      1    1    <NA>   0   52.47311
#> 2      2    1    <NA>   0   51.10482
#> 3      3    1    <NA>   0   52.73135
#> 4      4    1    <NA>   0   53.97211
#> 5      5    1 storm_2   1   49.97021
#> 6      6    1    <NA>   0   52.72020
```

### 1. Describe the design

The first step in the process is to describe the treatment design for
the package using function `cc_design`. The main way is to design the
process as a function about how the treatment is exchangeable. For our
example year storms are exchangeable across years, we would specify the
design formula as `hit ~ year | storm`. We input the design, also
specifying the `county` variable as the unit.

``` r
des <- cc_design(panel, hit ~ year | storm, unit = "county")
#> Warning: 15 unit-period(s) are treated with probability 0 or 1 and are dropped.
des
#> CC treatment design
#> 
#> Input:       permutation
#> Unit-periods: 585 used, 15 dropped (treated with probability 0 or 1)
#> CC components: 286
```

### 2. Estimate the effect

Then, you can estimate the effect with `cc_estimate`, which uses Hájek’s
inverse-probability weighted arm means as default, also supplying the
treatment design.

The default standard errors that are produced by `cc_estiamte` are the
Connected Components standard errors, which use the specified treatment
design.

``` r
fit_hajek <- cc_estimate(employment ~ hit, data = panel, design = des)

summary(fit_hajek)
#> Design-based treatment effect with CC standard errors
#> 
#> Call:
#> cc_estimate(formula = employment ~ hit, data = panel, design = des)
#> 
#> Estimator: Hajek 
#> 
#>     Estimate Std. Error z value Pr(>|z|)    
#> hit  -1.9549     0.1713  -11.41   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> N = 585  CC components = 286  design: permutation
```

The package also implements Horvitz-Thompson and OLS estimation.

``` r
fit_ht <- cc_estimate(employment ~ hit, data = panel, design = des, estimator = "ht")

summary(fit_ht)
#> Design-based treatment effect with CC standard errors
#> 
#> Call:
#> cc_estimate(formula = employment ~ hit, data = panel, design = des, 
#>     estimator = "ht")
#> 
#> Estimator: Horvitz-Thompson 
#> 
#>     Estimate Std. Error z value Pr(>|z|)
#> hit    1.214      2.585    0.47    0.639
#> 
#> N = 585  CC components = 286  design: permutation
```

The OLS estimation ignores the treatment design for the estimation of
the effect.

``` r
fit_ols <- cc_estimate(employment ~ hit, data = panel, design = des, estimator = "ols")

summary(fit_ols)
#> Design-based treatment effect with CC standard errors
#> 
#> Call:
#> cc_estimate(formula = employment ~ hit, data = panel, design = des, 
#>     estimator = "ols")
#> 
#> Estimator: OLS (difference in means) 
#> 
#>     Estimate Std. Error z value Pr(>|z|)    
#> hit   -6.372      1.159  -5.499 3.83e-08 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> N = 585  CC components = 286  design: permutation
```

### S3 methods

Standard model summary functions using the connected components are
provided.

Returning the estimated coefficients:

``` r
coef(fit_hajek)
#>       hit 
#> -1.954919
```

Returning the variance matrix on the estimated effect:

``` r
vcovCC(fit_hajek)
#>            hit
#> hit 0.02935411
```

Confidence intervals, which use the connected-components variance:

``` r
confint(fit_hajek, level = 0.90)
#>           5 %      95 %
#> hit -2.236732 -1.673105
```

The number of observations:

``` r
nobs(fit_hajek)
#> [1] 585
```

Coefficient testing:

``` r
lmtest::coeftest(fit_hajek, vcov. = vcovCC)
#> 
#> z test of coefficients:
#> 
#>     Estimate Std. Error z value  Pr(>|z|)    
#> hit -1.95492    0.17133  -11.41 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

### broom / modelsummary

The package also has methods to interface with the `broom` and
`modelsummary` packages.

Create a tidy version of the estimated effect and standard errors:

``` r
library(broom)

tidy(fit_hajek, conf.int = TRUE, conf.level = 0.95)
#>   term  estimate std.error statistic      p.value conf.low conf.high
#> 1  hit -1.954919 0.1713304 -11.41022 3.717686e-30 -2.29072 -1.619117
```

`glance` shows other model information, like number of observations:

``` r
glance(fit_hajek)
#>   estimator nobs components      design draws
#> 1     hajek  585        286 permutation    NA
```

And producing results tables with `modelsummary`:

``` r
library(modelsummary)

modelsummary(
    list(Hajek = fit_hajek, HT = fit_ht, OLS = fit_ols),
    output = "markdown"
)
```

|            | Hajek       | HT          | OLS         |
|------------|-------------|-------------|-------------|
| hit        | -1.955      | 1.214       | -6.372      |
|            | (0.171)     | (2.585)     | (1.159)     |
| Num.Obs.   | 585         | 585         | 585         |
| components | 286         | 286         | 286         |
| design     | permutation | permutation | permutation |

### Other ways to describe the design

The package also for two other methods of describing the design.

**Simulated draws**

If the treatment design can be replicated through external simulation,
eg, by a weather simulator, provide a data frame with each rowing being
a unit-time draw:

``` r
draws
#>   draw county year hit
#> 1    1      1    1   0
#> 2    1      2    1   1
#> 3    1      3    1   1
#> 4    1      1    2   1
#> 5    1      2    2   0
#> 6    1      3    2   0
#> 7    2      1    1   1
#> 8    2      2    1   0
#> ...

des <- cc_design(draws = draws, unit = "county", period = "year", treatment = "hit")
```

**Probabilities**

You can also supply a joint treatment probability matrix `P` with
diagonal = Pr(hit) and off-diagonal = Pr(both hit). Row and column names
should be `unit:time`. This can be provided as a dense matrix or sparse
`Matrix`.

``` r
# 6 counties x 2 years, so P is 12 by 12. First five rows and columns:
P[1:5, 1:5]
#>       1:1   2:1   3:1   4:1   5:1
#> 1:1 0.500 0.167 0.167 0.167 0.500
#> 2:1 0.167 0.500 0.167 0.167 0.167
#> 3:1 0.167 0.167 0.500 0.167 0.167
#> 4:1 0.167 0.167 0.167 0.500 0.167
#> 5:1 0.500 0.167 0.167 0.167 0.500

des <- cc_design(probs = P, unit = "county", period = "year")
```

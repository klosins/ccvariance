

# Horvitz-Thompson and Hájek estimators

In addition to estimating CC standard errors for a regression coefficient, this package can use the treatment design to estimate a treatment effect. This is useful when some units are more likely to be treated than others, and the effect of treatment may differ across units.

For our storm example in the [`README`](../README.md), counties near the coast may be more likely to be hit by a storm. An OLS regression does not use the treatment probabilities from the design to give each county-year equal weight in the treatment effect estimate, skewing the weight to units with more variation.

The Hájek and Horvitz-Thompson estimators use inverse treatment probabilities to account for these differences. A treated observation is weighted by the inverse of its probability of treatment, and an untreated observation by the inverse of its probability of remaining untreated. So a county-year that is rarely hit receives more weight when it is hit, because it represents county-years that are usually untreated.

## Using the regression and treatment design

As in the [README](../README.md), suppose we have estimated the effect of storms on attendance and specified how storms could have been assigned across years. First, estimate the model with `fixest::feols()` or `lm()`, as our package leverages the internal workings of these regression tools.


``` r
fit <- fixest::feols(attendance ~ hit | county + year, data = panel)
des <- cc_design(panel, hit ~ year | storm, unit = "county")
```

We can then pass the fitted model and design to `cc_estimate()`:


``` r
fit_hajek <- cc_estimate(fit, des)
cc_summary(fit_hajek)
#> Hajek treatment effect with CC standard errors
#> 
#>     Estimate Std. Error  95% low 95% high z value Pr(>|z|)    
#> hit -2.02216    0.07907 -2.17715 -1.86718  -25.57   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> N = 600  CC components = 288
```

By default, `cc_estimate()` uses the Hájek estimator. This calculates the weighted mean residual separately for treated and untreated observations, dividing each by the sum of the weights in that group.

We can instead use the Horvitz-Thompson estimator, which uses the number of observations in the target average, $N$, to normalise the residual adjustment:


``` r
fit_ht <- cc_estimate(fit, des, estimator = "ht")
cc_summary(fit_ht)
#> Horvitz-Thompson treatment effect with CC standard errors
#> 
#>     Estimate Std. Error  95% low 95% high z value Pr(>|z|)    
#> hit -2.02174    0.07934 -2.17725 -1.86623  -25.48   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> N = 600  CC components = 288
```

## Trimmed propensities

By default, `cc_estimate()` drops rows with a treatment probability below 5% and refits the regression on the remaining rows. We can change this cutoff with `trim`, or use `trim = 0` to retain every row in the regression. See [trimming low treatment probabilities](standard-errors.md#trimming-low-treatment-probabilities) for more details.

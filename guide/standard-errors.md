# Standard-error options

The CC variance estimate $\hat{V}$ for a contrast of the coefficients, $\theta$ has a sandwich form:

$$
\hat{V} =  \hat{\Gamma}^{-1} \hat{\Omega} \hat{\Gamma}^{-1},
$$

with $\hat{\Gamma}^{-1}$ being the bread, the inverse cross-product of the regressors, and $\hat{\Omega}$ being the meat, the cross-products of the regressors times residuals, summed over pairs of observations with weights from the treatment design.

There are many ways to calculate the CC standard errors, by changing how the components of the variance sandwich estimator are calculated, through the `residual` and `bread` arguments.

## Residual choices

By default, $\hat{\Omega}$ is calculated using residuals from imposing a candidate treatment effect and refitting the other coefficients and fixed effects, `residual = "restricted"`. The reported standard errors and p-values test a zero effect. Confidence sets are found by testing alternative values and keeping those that are not rejected, which may not be symmetric around the estimate.

```r
cc_summary(fit, des, residual = "restricted")
```

With `residual = "plugin"`, we use the fitted regression's own residuals. This gives conventional confidence intervals, but can understate uncertainty when fitting the regression makes the residuals too small.

```r
cc_summary(fit, des, residual = "plugin")
```

With `residual = "leaveout"`, each observation's prediction comes from a regression omitting its entire connected component. Depending on the structure of the treatment dependence, this may remove all treated or untreated units and may not be estimable in all settings.

## Bread choices

The 'bread', $\hat{\Gamma}^{-1}$, determines how each observation's residual contributes to uncertainty about the regression coefficients. The default, `bread = "design"`, uses expected regressor cross-products under the treatment design to account for the other regressors. 

```r
cc_summary(fit, des, residual = "restricted", bread = "design")
```

With `bread = "sample"`, we instead use the observed cross-products, as in conventional regression standard errors.

```r
cc_summary(fit, des, residual = "restricted", bread = "sample")
```

## Trimming low treatment probabilities

By default, rows with less than a 5% chance of treatment are dropped, including rows that are never treated. This helps with numerical stability when otherwise inverse propensity scores may explode when treatment probabilities are low.

We can change the cutoff with `trim`, or use `trim = 0` to keep every row:

```r
cc_summary(fit, des, trim = 0.1)
cc_summary(fit, des, trim = 0)
```

The same trim default is also used in `vcovCC()`, `cc_confint()`, `cc_sharp_null()` and `cc_estimate()`.

## Using the variance matrix directly

`vcovCC()` returns the variance matrix directly, and can be used, for example, in `lmtest::coeftest`.

```r
s <- cc_summary(fit, des)
lmtest::coeftest(s$fit, vcov. = vcovCC(s$fit, des), df = Inf)
```

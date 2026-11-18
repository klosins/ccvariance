# Standard-error options

## CC variance estimates and assignment weights

- The function `vcovCC(fit, design)` returns the estimated variance matrix, which takes the sandwich matrix form $V=L'AL$
- Each row of $L$ contains an observation's residual times its `bread' contribution to each coefficient
- [Explain why these choices matter]

## Residual and bread choices

- `residual` choices `"restricted"`, `"plugin"`, or `"leaveout"`
- `bread` choices `"design"` or `"sample"`.
- The default is `residual = "restricted", bread = "design"`.

- `residual = "restricted"` uses the residuals from imposing a proposed value on the coefficient being tested and refitting the other coefficients and fixed effects.
- [explain restricted residuals]


- `residual = "plugin"` uses the unrestricted fitted regression's residuals, which can overfit in finite samples and reduce estimated uncertainty.
- [Explain plugin]

- `residual = "leaveout"` uses prediction errors from regressions omitting the observation's entire CC component.
- [explain leaveout]

- `bread = "design"` uses the design expectation of the Gram matrix to partial out regressors, with coefficient-specific rescaling to the sample normalization used in the implementation.
- [Explain]

- `bread = "sample"` uses the usual realized-regressor Gram matrix $(X'WX)^{-1}$ after absorbing fixed effects, where $W$ contains regression weights.
- [Explain]

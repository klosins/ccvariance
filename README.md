# ccvariance

`ccvariance` gives design-based standard errors for causal estimates from a
known, possibly complicated assignment mechanism. It is for settings where
assignments or exposures are dependent across people, places, or other units:
network-spillover experiments, spatial treatments, clustered assignments,
centralized allocation, and simulated randomization designs.

The package implements the connected-components (CC) variance estimator of
Klosin and Roth (2026). In an ordinary completely randomized experiment it
reduces to the familiar Neyman variance estimator; in a cluster-randomized
experiment it reduces to a cluster-robust/Neyman estimator based on cluster
means.

## Is this package for my study?

Use `ccvariance` when all three statements hold:

1. You can state the randomization or quasi-random assignment rule.
2. You can obtain the probability of each relevant outcome being observed and
   each *pair* being observed together—either analytically or by simulating
   the design many times.
3. You have a discrete exposure definition (for example, untreated/treated,
   or direct/indirect/control) that you are prepared to use for the causal
   question.

The package does **not** estimate an exposure mapping, construct assignment
probabilities, or estimate a treatment effect for you. It takes those
design-specific inputs and returns the CC variance estimate. That separation
is deliberate: the design is the scientific part of the analysis, and the
variance calculation should be transparent and auditable.

## The idea, without the paper notation

Imagine estimating the effect of a nearby grocery store on restaurant foot
traffic, as in the spatial-treatment application of Pollmann (2026). Candidate
grocery-store sites are assigned treatment according to known probabilities;
a restaurant is "exposed" when one or more treated sites are nearby. Nearby
restaurants can share candidate sites, so their exposures are dependent.

To estimate a treated-versus-unexposed contrast, make one **cell** for every
restaurant under each exposure in the contrast. A cell means “this restaurant
under this exposure,” not an observed row in the data. The randomization tells
us:

- how likely each cell is to be observed; and
- how likely each pair of cells is to be observed together.

Some pairs are impossible: a restaurant cannot be both exposed and unexposed
in the same draw, and spatial or network constraints can make additional pairs
impossible. The CC estimator uses this pattern of impossibilities to form a
valid, typically less conservative, design-based variance estimate.

The paper's `EZZ` is simply the second bullet written as a matrix:

```text
EZZ[k, l] = Pr(cell k and cell l are both observed under the assignment design)
```

Its diagonal contains the usual one-cell observation probabilities:
`EZZ[k, k] = Pr(cell k is observed)`. A zero off the diagonal means the two
cells can never be observed together. You do not need to interpret the
intermediate graph or matrix algebra to use the main function.

## Quick start: a two-exposure average treatment effect

This is the usual workflow for a contrast between exposure A and exposure B.
For each of `N` analysis units, create two cells, ordered as all A cells then
all B cells. Thus `EZZ` is a `2N` by `2N` matrix in precisely that same order.

```r
# Install from a local clone while the package is under development.
devtools::install_local(".")

library(ccvariance)

# Inputs you construct from your design:
#
#   outcome[i]       observed outcome for unit i
#   exposure[i]      realized exposure: "A", "B", or another value
#   EZZ              2N x 2N joint-observation-probability matrix
#                    ordered (unit 1 under A, ..., unit N under A,
#                             unit 1 under B, ..., unit N under B)

y_obs <- c(
  ifelse(exposure == "A",  outcome, 0),
  ifelse(exposure == "B", -outcome, 0)
)

vhat <- cc_ate_variance(
  y_obs = y_obs,
  EZZ = EZZ,
  y_convention = "signed_unscaled"
)

se <- sqrt(max(vhat, 0))
```

Here `y_obs` deliberately has zeros for cells not realized in this assignment.
The signs encode the A-minus-B contrast. `vhat` is the estimated variance of
the corresponding Horvitz--Thompson ATE; `se` is its standard error.

The input `EZZ` must be numeric, square, symmetric, have positive diagonal
entries, and use the same cell ordering as `y_obs`. Its entries are assignment
probabilities, not correlations or a covariance matrix.

If you instead encode the two potential-outcome cells as `+2 * outcome` and
`-2 * outcome` and use the finite-population-mean convention, set
`y_convention = "finite_population_mean"`. Both conventions give the same
answer when used consistently.

## Worked example: hurricane timing under exchangeability

The hurricane design in the accompanying weather-methods work illustrates why
the joint probabilities matter. The assignment draw permutes complete
**storms** across calendar years. A storm carries its full geographic footprint
with it; treatment is then derived, with a county treated in year `X` if the
storm assigned to year `X` hits that county. Do not permute county treatment
histories separately: that would destroy the spatial dependence caused by the
same storm hitting several counties.

For example, to study an outcome in year 2, one can compare counties on the
paths `10` (hit in year 1, not year 2) and `01` (not hit in year 1, hit in
year 2). Enumerate the storm permutations for a short window or simulate many
of them for a longer one, derive county paths on each draw, then set
`EZZ[k, l]` to the share of draws in which the two county-path cells are both
realized.

A complete, runnable template is in
[examples/hurricane_exchangeability_example.R](examples/hurricane_exchangeability_example.R).
It uses four storm footprints, six counties, and two storm slots in each of
two years. It enumerates all 24 assignments of storms to slots, derives `EZZ`
from the resulting county-path cells, and calculates the A-minus-B
Horvitz--Thompson estimate and CC standard error. The connected components
emerge from that `EZZ`; they are not a user-supplied clustering choice. The
toy outcomes impose the sharp null, so the script also enumerates the full
design distribution and verifies that the expected CC variance equals the true
design variance. The example's central pattern is the one to retain for real
data:

```r
# For each permuted assignment of complete storms to years, create one vector of
# cell-observation indicators W_draw.  Rows are design draws; columns are
# county-path cells in the same order used by y_obs.
EZZ <- crossprod(W) / nrow(W)

vhat_cc <- cc_ate_variance(y_obs, EZZ,
                            y_convention = "signed_unscaled")
```

The example conditions on observed storm footprints and uses exchangeability as
the assignment assumption. Whether CC is available is determined by the joint
unobservability graph implied by the actual storm-permutation design; multiple
components can arise naturally. An alternative is to draw complete storm paths
from a climate model conditional on initial conditions; the CC step is
unchanged, but `W` and therefore `EZZ` come from those climate-model draws.

## How this maps to Pollmann's spatial application

The preceding code is the final variance-calculation step, not a complete
implementation of Pollmann's estimator. In that application, the estimand is
a weighted marginal effect of a grocery store in a distance band on restaurant
foot traffic. The point estimator is Hájek-style and is first-order equivalent
to a Horvitz--Thompson estimator over restaurant/site/exposure-score cells.

For the feasible CC version in the paper, the applied workflow is:

1. Choose the distance band and the maximum interference radius.
2. From the site-assignment design, enumerate or simulate the possible
   restaurant exposure states and their joint probabilities.
3. Construct leave-out influence scores for the Hájek estimator. These scores
   are the `Y_k` values passed into the generic CC interface; leaving out the
   cell's connected component avoids own-observation overfitting.
4. Form `y_obs = W_k * Y_k` and the matching `EZZ` matrix, then call
   `cc_variance_from_ezz(y_obs, EZZ, denom = K)`.

In the paper's public synthetic Pollmann data, the relevant restaurant graph
has 89--121 connected components across the four distance bands. The
leave-out CC standard errors were roughly one-third of the corresponding
Pollmann-bound standard errors. That comparison is application-specific, not
a guarantee for a new study.

## Generic interface

For any Horvitz--Thompson estimand of the form

```text
estimate = (1 / K) * sum_k W_k * Y_k / Pr(W_k = 1),
```

use:

```r
vhat <- cc_variance_from_ezz(y_obs, EZZ, denom = K)
```

where `y_obs[k]` is `W_k * Y_k`. For a repeated simulation using fixed design
probabilities, precompute the fixed objects once:

```r
prepared <- prepare_cc_estimator(EZZ)

# One realized assignment
vhat <- cc_variance_one_draw(y_obs, prepared, denom = K)

# Many realized assignments: one y_obs vector per column of Y
Q <- cc_observable_pair_weights(prepared)
vhat_many <- cc_variance_chunked(Y, Q, denom = K)
```

`prepare_cc_estimator()` requires at least two connected components. This is
not merely a software restriction: the paper shows that the sharp-null-exact
quadratic-form solution is uninformative when the joint-unobservability graph
is fully connected. Inspect this before relying on the package:

```r
prepared$n_components
table(prepared$components)
```

By default, only *exact* zero joint probabilities define an impossible pair
(`tol = 0`). Do not use a positive tolerance to discard small probabilities
unless that threshold is part of a separately justified analysis choice.

## Advanced: paper objects and diagnostics

The package exposes the construction for users who need to audit or extend
it:

```r
prepared <- prepare_cc_estimator(EZZ)

prepared$first_order_probabilities       # Pr(W_k = 1)
prepared$joint_unobservability_graph     # TRUE where a pair is impossible
prepared$components                      # component membership for each cell
prepared$slack_matrix                    # CC adjustment S
prepared$cc_weight_matrix                # HT covariance weights + S
```

The estimator is upward-biased for the design-based variance, not generally
unbiased. Its expected conservativeness is proportional to heterogeneity in
causal-effect sums across the connected components. It is exactly unbiased
when those component sums are the same—hence under the sharp null—and is not
guaranteed to be close to exact when effects differ substantially across
components.

## Development checks

Run the package tests with:

```r
testthat::test_local()
```

The Panel D audit and Monte Carlo validation scripts are described in
[scripts/README.md](scripts/README.md). They reproduce the package calculation
against saved inputs from the network-interference application; they are not a
general data-analysis workflow.

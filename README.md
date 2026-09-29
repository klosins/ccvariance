# ccvariance

ccvariance helps analyze experiments and natural experiments in which one
treatment event can affect several places at once. It estimates a treatment
effect with inverse-probability weighting and gives it a connected-components
(CC) design-based standard error.

The idea is simple: if you can plausibly re-create the random process that
generated treatment—for example, where a grocery store could have opened or
which year each hurricane occurred—you can use those re-creations to learn the
probabilities needed for estimation and inference.

## A running example: nearby grocery stores and restaurant traffic

Suppose you want to estimate whether a restaurant gets more foot traffic when
there is a grocery store within 0.1 miles. This is the spatial-treatment
setting studied by Pollmann (2026).

For each restaurant, define two exposure states:

- near: at least one nearby candidate grocery-store site is active;
- none: no nearby candidate site is active.

The causal question is the average difference in foot traffic between those
two states. Restaurants can share nearby candidate sites, so one active site
can make several restaurants near together. Ordinary independent-observation
standard errors do not reflect that shared exposure.

The analysis has one source of design information: draws from the assignment
process. A draw can come from known site probabilities, a randomization
protocol, or a scientifically defensible simulation of the assignment process.
For each draw, record every restaurant's exposure. The same draws supply both
the point-estimation probabilities and the pair probabilities for the CC
standard error.

## Step 1: simulate the exposure design

Make exposure_draws a matrix with one row per plausible assignment draw and
one column per restaurant. Its entries are the exposure labels that would
result under that draw.

~~~r
# B rows = simulated site-assignment draws; N columns = restaurants.
# exposure_draws[b, i] is "near", "none", or another exposure for
# restaurant i in draw b. Construct it from your candidate-site design.
B <- nrow(exposure_draws)
N <- ncol(exposure_draws)

# Observed exposure and outcome in the realized assignment.
exposure <- observed_exposure
outcome <- restaurant_foot_traffic
~~~

If candidate sites are independently active with known probabilities, each row
is one draw of all sites followed by your exposure rule. If the design is more
complicated, use its actual randomization algorithm instead.

## Step 2: estimate the effect

The simulated draws give the probability that each restaurant is in each
comparison exposure:

~~~r
prob_near <- colMeans(exposure_draws == "near")
prob_none <- colMeans(exposure_draws == "none")
~~~

Feed those probabilities, observed outcomes, and observed exposure labels
directly to the point estimators:

~~~r
library(ccvariance)

# Finite-design-unbiased Horvitz--Thompson estimate.
estimate_ht <- ht_ate(
  outcome, exposure,
  probability_a = prob_near,
  probability_b = prob_none,
  exposure_a = "near",
  exposure_b = "none"
)

# Usually more stable normalized (Hájek) estimate.
estimate_hajek <- hajek_ate(
  outcome, exposure,
  probability_a = prob_near,
  probability_b = prob_none,
  exposure_a = "near",
  exposure_b = "none"
)
~~~

Both estimates are near minus none. HT divides each observed outcome by its
own chance of appearing in that exposure. Hájek does the same reweighting and
then normalizes each exposure group's weights.

For Pollmann's full weighted marginal-effect estimand, the point estimate is
Hájek-style but uses application-specific site weights and influence scores.
The workflow below is unchanged: construct the relevant observed score vector
and its design probabilities, then use the generic CC variance function.

## Step 3: turn the same draws into a CC standard error

For the standard error, make two cells per restaurant, in a fixed order:

1. restaurant 1 under near, through restaurant N under near;
2. restaurant 1 under none, through restaurant N under none.

~~~r
# One row per design draw; one column per restaurant-exposure cell.
cell_draws <- cbind(
  exposure_draws == "near",
  exposure_draws == "none"
)

# EZZ[k, l] is the chance that cells k and l occur together.
EZZ <- crossprod(cell_draws) / B

# Matching observed cell outcomes. Zeros mean the cell was not realized;
# signs encode near minus none.
y_obs <- c(
  ifelse(exposure == "near", outcome, 0),
  ifelse(exposure == "none", -outcome, 0)
)

variance_ht <- cc_ate_variance(
  y_obs, EZZ, y_convention = "signed_unscaled"
)
se_ht <- sqrt(max(variance_ht, 0))
~~~

EZZ is just a compact record of what your simulated assignments say can
happen together. Its diagonal is c(prob_near, prob_none); off-diagonal
entries are joint probabilities. A zero means impossible together under the
design, which is exactly the information CC uses.

Use enough draws that you can distinguish a genuinely impossible pair from a
rare pair missed by simulation. When probabilities are known analytically, use
them directly. By default, ccvariance treats only exact zeros as impossible.

The variance above corresponds exactly to estimate_ht. A CC standard error for
a Hájek estimator is an asymptotic influence-score calculation. For the full
Pollmann estimator, construct its plug-in or leave-out score vector as
described in the paper and use:

~~~r
cc_variance_from_ezz(y_obs = observed_scores, EZZ = EZZ_scores, denom = K)
~~~

## Step 4: check the design before reporting CC inference

~~~r
prepared <- prepare_cc_estimator(EZZ)
prepared$n_components
table(prepared$components)
~~~

CC needs at least two connected components in the graph of impossible
restaurant-exposure pairs. These components are determined by the design; they
are not clusters you choose. In the paper's public synthetic Pollmann data,
they arise naturally from overlapping candidate-store catchment areas.

## The same workflow for hurricanes

For hurricanes, the random objects are complete storms. A storm keeps its
geographic footprint when it is assigned to another year. A county's treatment
in year X is whether at least one storm assigned to year X hits it.

The workflow is the same:

1. Generate draws by permuting complete storms across observed year slots, or
   simulate storm paths from a climate model conditional on initial conditions.
2. Derive each county's treatment history or event-time exposure on each draw.
3. Use draw frequencies for the probability vectors in ht_ate or hajek_ate.
4. Stack comparison cells across draws, form EZZ, and pass it with matching
   signed y_obs to cc_ate_variance.

[examples/hurricane_exchangeability_example.R](examples/hurricane_exchangeability_example.R)
is a complete small example. It has multiple storms per year, permutes storm
paths across year slots, naturally obtains four CC components, and verifies
that CC is unbiased in expectation under a sharp null.

## What CC guarantees

CC is a variance estimator, not a claim that effects are homogeneous. In
general it estimates an upper bound on the design-based variance of the HT
estimate. It is exactly unbiased when causal-effect sums are the same across
connected components, including under the sharp null of no effects.

## Installation and advanced use

~~~r
remotes::install_github("klosins/ccvariance")
~~~

For repeated simulations, create prepared <- prepare_cc_estimator(EZZ) once
and use cc_variance_one_draw or cc_variance_chunked. The returned object
exposes the graph, components, and CC weight matrices for auditing.

Run local checks with:

~~~r
testthat::test_local()
~~~

# ccvariance

ccvariance gives design-based standard errors for causal estimates when the
treatment assignment process is known, but can create dependence across people
or places. Examples include spillovers in networks, spatial treatments, and
hurricanes that can hit several counties at once.

The package's main job is the connected-components (CC) variance estimator.
It also includes familiar Horvitz--Thompson (HT) and Hájek treatment-effect
estimators, so you can estimate an effect and its design-based uncertainty in
one place.

## Is this for my study?

Use ccvariance when:

1. You can describe how treatment was assigned, or a credible random process
   that could have assigned it.
2. You can simulate that process many times.
3. You can define a small set of treatment exposures that answer your question,
   such as near/not near, treated/control, or direct/indirect exposure.

You do not need a separate formula for every probability. The simulations do
that work for you.

## Example: does a nearby grocery store change restaurant traffic?

Suppose each restaurant is either:

- near: at least one nearby candidate grocery-store site is active; or
- none: no nearby candidate site is active.

For restaurant i, imagine two potential foot-traffic outcomes:

~~~text
Y_i(near) = traffic if a nearby store is active
Y_i(none) = traffic if no nearby store is active
~~~

We observe only one of them. The question is the average difference,
Y_i(near) minus Y_i(none), across restaurants.

Nearby restaurants can share candidate sites. One active site may therefore
change several restaurants' exposures together. That is why ordinary standard
errors that treat restaurants as independent are not appropriate.

### 1. Re-create the assignment process

Simulate the candidate-site assignment process. For every simulated assignment,
apply your exposure rule to each restaurant and save the resulting exposures.

~~~r
# One row per simulated assignment; one column per restaurant.
# Each entry is "near", "none", or another exposure label.
# Create this matrix with your design-specific simulation code.
exposure_draws <- your_simulated_exposures

# What actually happened in the observed data.
exposure <- observed_exposure
outcome <- restaurant_foot_traffic
~~~

If sites are independently active with known probabilities, one simulated row
is simply a draw of all sites followed by your near/not-near rule. If the
design is more complicated, use its actual assignment algorithm.

### 2. Estimate the treatment effect

The simulated draws tell us how likely each restaurant was to be in each
exposure.

~~~r
prob_near <- colMeans(exposure_draws == "near")
prob_none <- colMeans(exposure_draws == "none")
~~~

Now estimate the effect:

~~~r
library(ccvariance)

# HT is unbiased under the assignment design.
estimate_ht <- ht_ate(
  outcome, exposure,
  probability_a = prob_near,
  probability_b = prob_none,
  exposure_a = "near",
  exposure_b = "none"
)

# Hájek is a normalized version that is often more stable in practice.
estimate_hajek <- hajek_ate(
  outcome, exposure,
  probability_a = prob_near,
  probability_b = prob_none,
  exposure_a = "near",
  exposure_b = "none"
)
~~~

A positive estimate means that restaurants have higher traffic when they are
near an active grocery store.

### 3. Get a CC standard error for the HT estimate

The same simulations tell us which restaurant exposures can happen together.
For each simulated assignment, create one yes/no column for every restaurant
under near, followed by every restaurant under none.

~~~r
# Each row is a simulated assignment. A 1 means the corresponding
# restaurant/exposure outcome would be observed in that assignment.
observed_in_draw <- 1L * cbind(
  exposure_draws == "near",
  exposure_draws == "none"
)

# joint_probabilities[k, l] is the share of simulated assignments in which
# both restaurant/exposure outcomes k and l would be observed.
joint_probabilities <- crossprod(observed_in_draw) / nrow(observed_in_draw)

# Outcomes in the same order: all near outcomes, then all none outcomes.
# A zero says that outcome was not observed in the realized assignment.
observed_outcomes <- c(
  ifelse(exposure == "near", outcome, 0),
  ifelse(exposure == "none", -outcome, 0)
)

variance_ht <- cc_ate_variance(
  observed_outcomes,
  joint_probabilities,
  y_convention = "signed_unscaled"
)
se_ht <- sqrt(max(variance_ht, 0))
~~~

That is the complete basic workflow. The first input to cc_ate_variance is
what you observed. The second is what your simulated assignment process says
could have been observed together.

Use enough simulations that a pair missing from the simulation is genuinely
impossible, rather than merely rare. If you know the probabilities exactly,
use those exact values instead.

### 4. One quick diagnostic

~~~r
prepared <- prepare_cc_estimator(joint_probabilities)
prepared$n_components
~~~

CC needs this number to be at least two. The components come from the
assignment design; they are not clusters you choose.

## Hurricanes work the same way

For hurricanes, simulate or permute complete storms across year slots. A storm
keeps its geographic footprint when it moves to another year. Then determine,
in each simulated world, whether each county was hit in the year of interest.

From there, use exactly the same four steps:

1. save county exposures from each storm draw;
2. calculate exposure probabilities and estimate HT or Hájek effects;
3. calculate joint probabilities from the same draws;
4. pass observed outcomes and joint probabilities to cc_ate_variance.

[examples/hurricane_exchangeability_example.R](examples/hurricane_exchangeability_example.R)
is a runnable small example with multiple storms per year. It naturally
produces four CC components and verifies that the CC variance estimator is
unbiased in expectation under a sharp null.

## A note on the full Pollmann estimator

The example above is a simple two-exposure HT analysis. Pollmann's full
weighted marginal-effect estimator is Hájek-style and uses site weights and
influence scores. The same principle applies, but its observed outcomes are
those scores rather than raw traffic. Use cc_variance_from_ezz with the score
vector and its joint-probability matrix after constructing them.

## What CC guarantees

For an HT estimate, CC estimates an upper bound on its design-based variance.
It is exactly unbiased when causal-effect sums are the same across connected
components, including under the sharp null of no effects.

## Installation

~~~r
remotes::install_github("klosins/ccvariance")
~~~

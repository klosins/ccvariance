# ccvariance

`ccvariance` is a small R implementation of the connected-components (CC)
variance estimator in the paper. It is designed to make the paper's objects
visible in the code rather than hide them behind generic matrix names.

## Start Here

The paper's construction is:

```text
EZZ
  -> joint unobservability graph
  -> connected components K_1, ..., K_C
  -> slack matrix S
  -> CC weight matrix B = V + S
  -> CC variance estimate
```

The key point is that the graph is a graph of **potential-outcome cells**, not
the original student or friendship network. Its nodes are `k = 1, ..., K`. An
edge between `k` and `l` means `EZZ[k, l] = 0`: those two cells can never be
observed together under the design.

## Paper-To-Code Map

| Paper object | Meaning | R name |
|---|---|---|
| `pi_kl` | Joint probability that cells `k` and `l` are observed | `EZZ[k, l]` |
| `pi_k` | First-order observation probability | `diag(EZZ)` |
| Joint unobservability graph | Edges where `pi_kl = 0` | `joint_unobservability_graph(EZZ)` |
| `K_1, ..., K_C` | Connected components of that graph | `joint_unobservability_components(EZZ)` |
| `C` | Number of components | `prepared$n_components` |
| `v_kl` | HT covariance weight | `prepared$ht_covariance_weights` |
| `s_kl` | CC slack term | `prepared$slack_matrix` |
| `b_kl = v_kl + s_kl` | CC weight | `prepared$cc_weight_matrix` |
| `(v_kl + s_kl) / pi_kl` | Weight on an observable outcome pair | `cc_observable_pair_weights(prepared)` |
| `W_k Y_k` | Observed outcome vector for one assignment draw | `y_obs` |

The paper's estimator is:

```text
Vhat_CC = denom^-2 * sum over observable pairs (k, l) of
          (v_kl + s_kl) * W_k W_l Y_k Y_l / pi_kl
```

For the ordinary finite-population mean formulation, `denom = K`. For the
Panel D signed two-exposure encoding `(+Y(3), -Y(0))`, `denom = N = K / 2`.
Those encodings produce the same estimator when outcomes and denominator are
scaled consistently.

## One Draw

Use this path when checking the formula for one realized assignment. It is the
most direct correspondence to the displayed pairwise sum in the paper.

```r
prepared <- prepare_cc_estimator(EZZ, tol = 0)
vhat_cc <- cc_variance_one_draw(y_obs, prepared, denom = K)
```

`tol = 0` is the paper's estimator: only exact zeros in `EZZ` form graph
edges. The saved Panel D EZZ has already applied the separate `0.005`
first-order-probability retention rule before it reaches this package.

## Many Draws

For a simulation, `EZZ`, the graph, components, `S`, and `B` stay fixed. Only
the realized vector `W_k Y_k` changes from draw to draw. Make one column per
draw in a matrix `Y`:

```r
prepared <- prepare_cc_estimator(EZZ, tol = 0)
Q <- cc_observable_pair_weights(prepared)
vhat_cc <- cc_variance_chunked(Y, Q, denom = K)
```

`cc_variance_chunked()` computes:

```r
colSums(Y * (Q %*% Y)) / K^2
```

This is the same CC pairwise sum as the one-draw function, evaluated for all
columns of `Y` together.

## Public Functions

- `joint_unobservability_graph()` constructs the paper's graph.
- `connected_components()` partitions any adjacency matrix into components.
- `joint_unobservability_components()` performs both preceding steps for EZZ.
- `ht_covariance_weights()` returns `V`.
- `cc_slack_matrix()` returns `S`.
- `prepare_cc_estimator()` creates the named paper objects used repeatedly.
- `cc_weight_matrix()` returns `B = V + S` only.
- `cc_observable_pair_weights()` returns `Q = B / EZZ` on observable pairs.
- `cc_variance_one_draw()` evaluates one CC variance estimate from prepared objects.
- `cc_variance_chunked()` evaluates many draws at once.
- `cc_variance_from_ezz()` is a convenience one-draw function that prepares
  the paper objects internally.
- `cc_ate_variance()` is the two-exposure ATE convenience wrapper.

## Panel D Scripts

The scripts that use the package are documented separately in
[scripts/README.md](scripts/README.md). Start with `audit_one_panel_d_draw.R`
to compare Julia and R on the same draw, then use
`check_panel_d_monte_carlo.R` for a Monte Carlo check.

# Panel D scripts

Created: 2026-08-31.

This folder contains scripts for checking the new R `ccvariance` package
against the saved inputs used for Table 1, Panel D (Synthetic Linear). These
scripts read the existing Harshaw/Jon files in `harshaw-et-al-replication-files`;
they do not overwrite the saved `EZZ` file, outcomes, Julia code, or table
outputs.

## `audit_one_panel_d_draw.R`

This is the first correctness check to run. Julia generates one concrete
assignment and exposure vector `Z`, and both Julia and R evaluate the HT point
estimate and CC variance estimator on that exact same input.

A successful run shows that the R CC calculation agrees with the Julia CC
calculation once `EZZ`, outcomes, and `Z` are held fixed. It does not validate
the R Monte Carlo assignment generator and it does not reproduce a Table 1
summary statistic.

Example:

```bash
cd '/Users/klosins/Library/CloudStorage/Dropbox/harshaw-et-al-jasa-analysis'
Rscript r-ccvariance/scripts/audit_one_panel_d_draw.R \
  --julia_bin /Users/klosins/.juliaup/bin/julia \
  --output_file r-ccvariance/panel-d-one-draw-audit.csv
```

Arguments:

- `--seed`: Julia random seed for the one draw; defaults to `12345`.
- `--julia_bin`: Julia executable or Julia bin directory.
- `--output_file`: where to write the one-row audit CSV.

## `check_panel_d_monte_carlo.R`

This runs an R Monte Carlo simulation for Panel D. It reads the saved `EZZ`
probabilities and Linear outcome vector through JuliaCall, constructs the
paper's joint unobservability graph, connected components, slack matrix, and
CC weight matrix in R, generates many new assignments in R, and summarizes the
CC variance estimates.

For speed, it creates the fixed observable-pair weight matrix once and then
evaluates the same CC formula for a chunk of draws at a time. Before simulation,
it builds `Q[k,l] = (v[k,l] + s[k,l]) / pi[k,l]` for jointly observable pairs
and zero otherwise. For a chunk of realized outcome vectors in the columns of
`Y`, it calculates `colSums(Y * (Q %*% Y)) / N^2`. This is exactly the CC
pairwise sum, but evaluates every draw in the chunk together.

The script draws all school assignments before student assignments, matching
the ordering of Jon's Julia simulation. Therefore `--chunk_size` changes only
batching, memory use, and speed; it does not change the simulated assignments
or results for a fixed R seed.

The output columns are `true_tau`, the simulated variance of the HT estimator,
mean CC variance estimate, relative bias, precision, coverage, and relative
interval width. The variance quantities are on the `Var(tau_hat)` scale; the
relative statistics can be compared directly with Table 1.

R and Julia use different random-number generators, so the same seed does not
mean this script will reproduce Jon's exact sequence of assignments. In
particular, a small run such as 100 draws is a smoke test, not evidence that
the Table 1 relative bias has been replicated. Table 1 used 100,000 draws.

Example smoke test:

```bash
cd '/Users/klosins/Library/CloudStorage/Dropbox/harshaw-et-al-jasa-analysis'
Rscript r-ccvariance/scripts/check_panel_d_monte_carlo.R \
  --julia_bin /Users/klosins/.juliaup/bin/julia \
  --draws 100 \
  --chunk_size 50 \
  --output_file r-ccvariance/panel-d-monte-carlo-check-smoke.csv
```

Arguments:

- `--draws`: number of Monte Carlo draws; defaults to `1000`.
- `--chunk_size`: assignments processed at a time; defaults to `100`.
- `--seed`: R random seed; defaults to `12345`.
- `--julia_bin`: Julia executable or Julia bin directory.
- `--output_file`: where to write the one-row simulation-summary CSV.

## Requirements

Both scripts require R with the `JuliaCall` package and a working Julia
installation. JuliaCall loads the existing Julia project at
`harshaw-et-al-replication-files`, including the `JLD2` package needed to read
the saved inputs.

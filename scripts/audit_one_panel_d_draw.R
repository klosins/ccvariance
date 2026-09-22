# One-draw cross-language audit for Table 1, Panel D (Synthetic Linear).
#
# Created: 2026-08-31.
#
# Purpose: verify that the new R `ccvariance` implementation computes the
# same HT point estimate and connected-component (CC) variance estimate as
# Jon's Julia implementation when both receive the exact same realized
# assignment/exposure vector Z, saved EZZ probabilities, and outcomes.
#
# This script deliberately asks Julia to generate the one assignment draw,
# then passes that concrete draw to R. R and Julia have different random
# number generators, so using the same seed independently in both languages
# would not create the same draw. A passing audit validates the estimator
# calculation, but it does not by itself validate the full R Monte Carlo
# assignment generator or reproduce the 100,000-draw Table 1 summary.

args <- commandArgs(trailingOnly = TRUE)

get_script_path <- function() {
  flag <- "--file="
  script_arg <- commandArgs(FALSE)
  script_arg <- script_arg[startsWith(script_arg, flag)]
  normalizePath(sub(flag, "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
}

parse_args <- function(args) {
  defaults <- list(
    output_file = NULL,
    seed = 12345L,
    julia_bin = Sys.getenv("R_CCVARIANCE_JULIA", unset = "julia")
  )
  if (length(args) %% 2L != 0L) {
    stop("Arguments must be supplied as --name value pairs.", call. = FALSE)
  }
  i <- 1L
  while (i <= length(args)) {
    name <- sub("^--", "", args[[i]])
    if (!name %in% names(defaults)) stop("Unknown argument: ", args[[i]], call. = FALSE)
    defaults[[name]] <- args[[i + 1L]]
    i <- i + 2L
  }
  defaults$seed <- as.integer(defaults$seed)
  defaults
}

script_path <- get_script_path()
package_dir <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
analysis_root <- normalizePath(file.path(package_dir, ".."), winslash = "/", mustWork = TRUE)
replication_dir <- file.path(analysis_root, "harshaw-et-al-replication-files")
invisible(lapply(sort(list.files(file.path(package_dir, "R"), full.names = TRUE)), source))
opts <- parse_args(args)

if (is.null(opts$output_file)) {
  opts$output_file <- file.path(package_dir, "panel-d-one-draw-audit.csv")
}
if (!requireNamespace("JuliaCall", quietly = TRUE)) {
  stop("Install the R package `JuliaCall` before running this audit.", call. = FALSE)
}

julia_home <- opts$julia_bin
if (file.exists(julia_home) && !dir.exists(julia_home)) julia_home <- dirname(julia_home)
julia_depot <- file.path(replication_dir, ".julia_depot")
if (dir.exists(julia_depot)) Sys.setenv(JULIA_DEPOT_PATH = julia_depot)
Sys.setenv(JULIA_PROJECT = replication_dir)

JuliaCall::julia_setup(JULIA_HOME = julia_home, installJulia = FALSE)
julia_run <- function(code) {
  invisible(JuliaCall::julia_command(paste0("begin\n", code, "\nnothing\nend")))
}
JuliaCall::julia_assign("replication_dir", normalizePath(replication_dir, winslash = "/", mustWork = TRUE))
JuliaCall::julia_assign("audit_seed", opts$seed)
julia_run("import Pkg; Pkg.activate(replication_dir); using Serialization, JLD2, Random, DelimitedFiles")
julia_run("include(joinpath(replication_dir, \"cc-ht-variance.jl\")); using .ConnectedComponentHTVariance")
julia_draw_lines <- c(
  'payload = Serialization.deserialize(joinpath(replication_dir, "tmp", "ezz-30-tr-5m-min0p005.jls"))',
  'outcomes = JLD2.load(joinpath(replication_dir, "tmp", "outcomes.jld2"), "outcomes")',
  "data, header = readdlm(joinpath(replication_dir, \"data\", \"cleaned-data.csv\"), ',', header=true)",
  'names = vec(String.(header))',
  'column(name) = data[:, findfirst(==(name), names)]',
  'schid = Int.(column("SCHID"))',
  'schrb = Int.(column("SCHRB"))',
  'strb = Int.(column("STRB"))',
  'n_all = length(schid)',
  'school_rows = sort(unique(schid))',
  'school_blocks = [schrb[findfirst(==(s), schid)] for s in school_rows]',
  'run_lengths(x) = begin lengths = Int[]; current = x[1]; count = 0; for value in x; if value == current; count += 1 else; push!(lengths, count); current = value; count = 1 end; end; push!(lengths, count); lengths end',
  'draw_blocks(block_sizes) = vcat([randperm(size) .<= div(size, 2) for size in block_sizes]...)',
  "edges, edge_header = readdlm(joinpath(replication_dir, \"data\", \"adja-mat-tr.csv\"), ',', header=true)",
  'edge_names = vec(String.(edge_header))',
  'edge_col(name) = Int.(edges[:, findfirst(==(name), edge_names)])',
  'edge_rows, edge_cols = edge_col("row"), edge_col("col")',
  'Random.seed!(audit_seed)',
  'school_by_school = draw_blocks(run_lengths(school_blocks))',
  'school_assign = school_by_school[schid]',
  'student_draws = draw_blocks(run_lengths(strb))',
  'st_assign = school_assign .& student_draws',
  'ind_assign = falses(n_all)',
  'for edge in eachindex(edge_rows); ind_assign[edge_rows[edge]] |= st_assign[edge_cols[edge]]; end',
  'pos = Vector{Bool}(payload[:pos])',
  'exposure_a = st_assign[pos] .& .!ind_assign[pos]',
  'exposure_b = .!school_assign[pos]',
  'audit_Z = vcat(exposure_a, exposure_b)',
  'audit_EZZ = Matrix{Float64}(payload[:EZZ])',
  'audit_EZ = Vector{Float64}(payload[:EZ])',
  'audit_linear = Vector{Float64}(outcomes["Linear"][vcat(pos, pos)])',
  'audit_observed_y = Float64.(audit_Z) .* vcat(audit_linear[1:end ÷ 2], -audit_linear[(end ÷ 2 + 1):end])',
  'audit_julia = cc_ht_ate_variance(audit_EZZ, audit_observed_y; y_convention=:signed_unscaled, joint_zero_threshold=0.0)',
  'nothing'
)
invisible(lapply(julia_draw_lines, julia_run))

EZZ <- JuliaCall::julia_eval("audit_EZZ")
EZ <- JuliaCall::julia_eval("audit_EZ")
linear <- JuliaCall::julia_eval("audit_linear")
Z <- as.logical(JuliaCall::julia_eval("Vector{Bool}(audit_Z)"))
julia_tau <- as.numeric(JuliaCall::julia_eval("audit_julia.tau_hat"))
julia_vhat <- as.numeric(JuliaCall::julia_eval("audit_julia.variance"))
julia_components <- as.integer(JuliaCall::julia_eval("audit_julia.n_components"))

N <- length(linear) / 2L
signed_outcome <- c(linear[seq_len(N)], -linear[N + seq_len(N)])
observed_y <- as.numeric(Z) * signed_outcome
prepared_cc <- prepare_cc_estimator(EZZ, tol = 0)
r_tau <- sum(observed_y / EZ) / N
r_vhat <- cc_variance_one_draw(observed_y, prepared_cc, denom = N)
observable_pair_weights <- cc_observable_pair_weights(prepared_cc)
r_vhat_chunked <- cc_variance_chunked(
  matrix(observed_y, ncol = 1L),
  observable_pair_weights,
  denom = N
)[[1L]]

result <- data.frame(
  seed = opts$seed,
  observed_cells = sum(Z),
  julia_tau_hat = julia_tau,
  r_tau_hat = r_tau,
  tau_difference = r_tau - julia_tau,
  julia_vhat_cc = julia_vhat,
  r_vhat_cc = r_vhat,
  vhat_difference = r_vhat - julia_vhat,
  r_vhat_cc_chunked = r_vhat_chunked,
  chunked_vhat_difference = r_vhat_chunked - julia_vhat,
  julia_components = julia_components,
  r_components = prepared_cc$n_components
)
write.csv(result, opts$output_file, row.names = FALSE)
print(result)

if (
  abs(result$tau_difference) > 1e-10 ||
  abs(result$vhat_difference) > 1e-10 ||
  abs(result$chunked_vhat_difference) > 1e-10 ||
  result$julia_components != result$r_components
) {
  stop("The one-draw audit failed: the R and Julia calculations differ.", call. = FALSE)
}
message("One-draw audit passed. Julia exit.")

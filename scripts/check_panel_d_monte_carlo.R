# Table 1, Panel D: Monte Carlo check using the R CC implementation.
#
# This script is a readable, smaller-scale check of the Panel D simulation.
# It reads the saved 5M-draw EZZ probabilities and saved Synthetic Linear
# potential outcomes through JuliaCall, then simulates new assignments in R.
#
# It does not rerun Harshaw's 5M EZZ calculation and does not overwrite Jon's
# Julia code, saved EZZ object, outcomes, or Table 1 outputs. It writes only
# the one-row CSV named by --output_file.
#
# Paper sequence implemented below:
#   EZZ -> joint unobservability graph -> components -> slack matrix S
#       -> CC weight matrix V + S -> repeated assignments Z -> Vhat_CC.
#
# Important: R and Julia use different random-number generators. A 100-draw
# run is a smoke test, not an exact reproduction of Jon's 100,000-draw Table 1
# simulation.

# =============================================================================
# 1. Command-line options and project locations
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

get_script_path <- function() {
  flag <- "--file="
  script_arg <- commandArgs(FALSE)
  script_arg <- script_arg[startsWith(script_arg, flag)]
  normalizePath(sub(flag, "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
}

# Read options such as --draws 100 and --output_file results.csv.
parse_args <- function(args) {
  defaults <- list(
    output_file = NULL,
    draws = 1000L,
    chunk_size = 100L,
    seed = 12345L,
    julia_bin = Sys.getenv("R_CCVARIANCE_JULIA", unset = "julia")
  )

  if (length(args) %% 2L != 0L) {
    stop("Arguments must be supplied as --name value pairs.", call. = FALSE)
  }

  parsed <- defaults
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    value <- args[[i + 1L]]
    if (!startsWith(key, "--")) {
      stop("Unknown argument format: ", key, call. = FALSE)
    }
    name <- sub("^--", "", key)
    if (!name %in% names(parsed)) {
      stop("Unknown argument: ", key, call. = FALSE)
    }
    parsed[[name]] <- value
    i <- i + 2L
  }

  parsed$draws <- as.integer(parsed$draws)
  parsed$chunk_size <- as.integer(parsed$chunk_size)
  parsed$seed <- as.integer(parsed$seed)
  parsed
}

# Locate this package and the separate folder containing Jon's replication
# inputs. These paths are derived from the script location, not the terminal's
# current working directory.
script_path <- get_script_path()
package_dir <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
analysis_root <- normalizePath(file.path(package_dir, ".."), winslash = "/", mustWork = TRUE)
replication_dir <- file.path(analysis_root, "harshaw-et-al-replication-files")

# Load the R CC functions from this package folder. The package need not be
# installed for this script to run.
r_files <- sort(list.files(file.path(package_dir, "R"), full.names = TRUE))
invisible(lapply(r_files, source))

opts <- parse_args(args)
if (is.null(opts$output_file)) {
  opts$output_file <- file.path(package_dir, "panel-d-monte-carlo-check.csv")
}

if (!requireNamespace("JuliaCall", quietly = TRUE)) {
  stop(
    "The `JuliaCall` package is required for the in-memory Julia bridge.\n",
    "Install it in R with `install.packages(\"JuliaCall\")` and rerun this script.",
    call. = FALSE
  )
}

# =============================================================================
# 2. Assignment and exposure rules
# =============================================================================

# Within each randomization block, assign half the entries to TRUE.
draw_half_block <- function(block_size) {
  sample.int(block_size) <= floor(block_size / 2)
}

# Repeat block randomization for several simulation draws. Rows are units and
# columns are draws.
draw_block_assignments <- function(block_sizes, ndraws) {
  total <- sum(block_sizes)
  out <- matrix(FALSE, nrow = total, ncol = ndraws)
  for (draw in seq_len(ndraws)) {
    offset <- 0L
    for (block_size in block_sizes) {
      index <- (offset + 1L):(offset + block_size)
      out[index, draw] <- draw_half_block(block_size)
      offset <- offset + block_size
    }
  }
  out
}

# Translate school, student, and indirect-treatment indicators into one
# exposure indicator. Panel D compares exposure "3" against exposure "0".
fill_exposure <- function(code, sch_assign, st_assign, ind_assign) {
  if (code == "0") {
    !sch_assign
  } else if (code == "2") {
    (!st_assign) & ind_assign
  } else if (code == "3") {
    st_assign & (!ind_assign)
  } else {
    stop("Unsupported exposure code: ", code, call. = FALSE)
  }
}

# =============================================================================
# 3. Load the fixed Panel D inputs saved by the Julia workflow
# =============================================================================

# EZZ is saved in Julia's serialized format, so JuliaCall reads it directly
# into R memory. This function returns only the Panel D ingredients needed
# below: EZZ, its diagonal EZ, retained-row indicator pos, and Linear outcomes.
load_panel_d_inputs_julia <- function(replication_dir, julia_bin) {
  julia_home <- julia_bin
  if (file.exists(julia_bin) && !dir.exists(julia_bin)) {
    julia_home <- dirname(julia_bin)
  }

  julia_depot <- file.path(replication_dir, ".julia_depot")
  if (dir.exists(julia_depot)) {
    Sys.setenv(JULIA_DEPOT_PATH = julia_depot)
  }
  Sys.setenv(JULIA_PROJECT = replication_dir)

  JuliaCall::julia_setup(JULIA_HOME = julia_home, installJulia = FALSE)
  JuliaCall::julia_command("import Pkg; nothing")
  JuliaCall::julia_assign("replication_dir", normalizePath(replication_dir, winslash = "/", mustWork = TRUE))
  JuliaCall::julia_command("Pkg.activate(replication_dir); nothing")
  JuliaCall::julia_library("Serialization")
  JuliaCall::julia_library("JLD2")

  ezz_path <- file.path(replication_dir, "tmp", "ezz-30-tr-5m-min0p005.jls")
  outcomes_path <- file.path(replication_dir, "tmp", "outcomes.jld2")

  JuliaCall::julia_assign("ezz_path", normalizePath(ezz_path, winslash = "/", mustWork = TRUE))
  JuliaCall::julia_assign("outcomes_path", normalizePath(outcomes_path, winslash = "/", mustWork = TRUE))
  # Keep these Julia objects in memory; `nothing` prevents printing the large
  # saved dictionaries to the terminal.
  JuliaCall::julia_command("payload = Serialization.deserialize(ezz_path); nothing")
  JuliaCall::julia_command("outcomes = JLD2.load(outcomes_path, \"outcomes\"); nothing")

  pos <- as.logical(JuliaCall::julia_eval("Vector{Bool}(payload[:pos])"))
  EZZ <- JuliaCall::julia_eval("Matrix{Float64}(payload[:EZZ])")
  EZ <- JuliaCall::julia_eval("Vector{Float64}(payload[:EZ])")
  linear <- JuliaCall::julia_eval("Vector{Float64}(outcomes[\"Linear\"][vcat(payload[:pos], payload[:pos])])")

  list(
    EZZ = EZZ,
    EZ = EZ,
    pos = pos,
    linear = linear,
    expA = JuliaCall::julia_eval("string(payload[:expA])"),
    expB = JuliaCall::julia_eval("string(payload[:expB])")
  )
}

# =============================================================================
# 4. Prepare quantities that are fixed across every Monte Carlo draw
# =============================================================================

panel_d <- load_panel_d_inputs_julia(replication_dir, opts$julia_bin)

# EZZ[k, l] = P(cell k and cell l are jointly observed). There are two
# potential-outcome cells per retained person: exposure 3 first, exposure 0
# second. Thus K = 2N.
EZZ <- panel_d$EZZ
K <- nrow(EZZ)
N <- K / 2
pi <- panel_d$EZ                 # EZ is diag(EZZ): P(cell k is observed).
linear_outcome <- panel_d$linear
pos <- panel_d$pos               # Retained people after the 0.005 EZ filter.

if (length(linear_outcome) != K) {
  stop("Julia-loaded linear outcome length does not match K.", call. = FALSE)
}

# This happens once, not once per draw. `tol = 0` means the graph has edges
# only for exactly-zero joint probabilities, as in the paper and Jon's CC run.
prepared_cc <- prepare_cc_estimator(EZZ, tol = 0)

# -----------------------------------------------------------------------------
# The paper's CC construction, written out explicitly
# -----------------------------------------------------------------------------
#
# 1. The joint unobservability graph has K = 5812 nodes, one for each
#    person-exposure potential-outcome cell. It is NOT the student friendship
#    network loaded below. An edge k--l means the design makes cells k and l
#    impossible to observe together: EZZ[k, l] = 0.
#
# 2. `component_membership[k]` says which connected component K_c contains
#    cell k. For Panel D there are 56 components.
#
# 3. The slack matrix S has value 1 for two cells in the same component and
#    -1 / (C - 1) for cells in different components. The paper adds S to the
#    ordinary HT covariance weights V. Their sum B = V + S is the CC weight
#    matrix used in the variance estimator.
#
# These objects are fixed by EZZ. They do not change across simulation draws.
joint_unobservability_graph_matrix <- prepared_cc$joint_unobservability_graph
component_membership <- prepared_cc$components
number_of_components <- prepared_cc$n_components
ht_covariance_weight_matrix <- prepared_cc$ht_covariance_weights
slack_matrix <- prepared_cc$slack_matrix
cc_weight_matrix <- prepared_cc$cc_weight_matrix

# Q[k, l] is the complete fixed coefficient multiplying Y_k Y_l in the paper's
# CC formula: (v_kl + s_kl) / pi_kl for observable pairs, and zero otherwise.
# In the notation above, Q = B / EZZ for observable pairs. It is built once
# and reused for every simulation chunk.
observable_pair_weights <- cc_observable_pair_weights(prepared_cc)

# Encode the 3-versus-0 contrast as +Y_i(3) followed by -Y_i(0). With this
# convention the HT estimand and the CC variance estimator use denom = N.
signed_outcome <- c(linear_outcome[seq_len(N)], -linear_outcome[N + seq_len(N)])
unsigned_outcome <- linear_outcome
true_tau <- mean(linear_outcome[seq_len(N)] - linear_outcome[N + seq_len(N)])

# Aronow-Samii is included only as the width benchmark reported in Table 1.
# Its 0.002 second-order-probability cutoff is separate from CC's tol = 0.
EZ_signed <- pi
EZ_signed[(N + 1L):K] <- -EZ_signed[(N + 1L):K]
invpi_signed <- 1 / EZ_signed
ht_cov <- (EZZ - outer(pi, pi)) * outer(invpi_signed, invpi_signed)
as_vbound <- ht_cov
constrained <- which(EZZ < 0.002 & row(EZZ) < col(EZZ), arr.ind = TRUE)
if (nrow(constrained) > 0L) {
  for (edge_index in seq_len(nrow(constrained))) {
    i <- constrained[edge_index, 1L]
    j <- constrained[edge_index, 2L]
    value <- abs(as_vbound[i, j])
    as_vbound[i, j] <- 0
    as_vbound[j, i] <- 0
    as_vbound[i, i] <- as_vbound[i, i] + value
    as_vbound[j, j] <- as_vbound[j, j] + value
  }
}
as_matrix <- as_vbound
as_matrix[EZZ < 0.002] <- 0
as_matrix <- as_matrix / EZZ / N
as_matrix[!is.finite(as_matrix)] <- 0

# =============================================================================
# 5. Load the randomization design used to generate assignments
# =============================================================================

design_df <- read.csv(file.path(replication_dir, "data", "cleaned-data.csv"), check.names = FALSE)
edges <- read.csv(file.path(replication_dir, "data", "adja-mat-tr.csv"), check.names = FALSE)

schid <- design_df$SCHID
schrb <- design_df$SCHRB
strb <- design_df$STRB
n_units_all <- nrow(design_df)

school_df <- design_df[!duplicated(design_df$SCHID), c("SCHID", "SCHRB")]
school_df <- school_df[order(school_df$SCHID), ]
school_blocks <- school_df$SCHRB
school_block_sizes <- rle(school_blocks)$lengths
student_block_sizes <- rle(strb)$lengths

# `adjacency[i, j] = 1` means j's student treatment contributes to i's
# indirect-treatment indicator.
adjacency <- matrix(0, nrow = n_units_all, ncol = n_units_all)
adjacency[cbind(edges$row, edges$col)] <- 1

# =============================================================================
# 6. Simulate assignments, point estimates, and variance estimates
# =============================================================================

set.seed(opts$seed)
taus <- numeric(0)
vhat_cc <- numeric(0)
vhat_as <- numeric(0)

# Draw every school assignment before drawing any student assignment. This is
# the ordering in Jon's Julia simulation. It also makes the random assignment
# sequence independent of `chunk_size`: changing chunk size now changes only
# how much work is processed at once, never which draws are generated.
school_assignments_all_by_school <- draw_block_assignments(
  school_block_sizes,
  opts$draws
)

draws_done <- 0L
while (draws_done < opts$draws) {
  chunk_draws <- min(opts$chunk_size, opts$draws - draws_done)
  chunk_columns <- (draws_done + 1L):(draws_done + chunk_draws)

  # Schools were randomized above. Students are randomized within blocks here.
  # A student receives direct treatment only when both indicators are TRUE.
  school_assign_by_school <- school_assignments_all_by_school[, chunk_columns, drop = FALSE]
  school_assign <- school_assign_by_school[schid, , drop = FALSE]
  student_draws <- draw_block_assignments(student_block_sizes, chunk_draws)
  st_assign <- school_assign & student_draws
  ind_assign <- (adjacency %*% st_assign) > 0  # Any treated neighbor?

  # Z has K rows. Its first N rows indicate exposure 3; its last N rows
  # indicate exposure 0. This is the realized W vector in the paper.
  exposure_a <- fill_exposure("3", school_assign[pos, , drop = FALSE], st_assign[pos, , drop = FALSE], ind_assign[pos, , drop = FALSE])
  exposure_b <- fill_exposure("0", school_assign[pos, , drop = FALSE], st_assign[pos, , drop = FALSE], ind_assign[pos, , drop = FALSE])
  Z <- rbind(exposure_a, exposure_b)

  # Each column is W_k * Y_k for one draw. Multiplication by Z turns every
  # unobserved potential-outcome cell into zero.
  observed_y_by_draw <- Z * signed_outcome
  observed_unsigned_by_draw <- Z * unsigned_outcome

  # These calculations replace the former per-draw loop. They are exactly the
  # same formulas, evaluated for all `chunk_draws` columns at once.
  tau_hat_chunk <- colSums(observed_y_by_draw / pi) / N
  vhat_cc_chunk <- cc_variance_chunked(
    observed_y_by_draw,
    observable_pair_weights,
    denom = N
  )

  # Separate Aronow-Samii estimate, retained only to calculate relative width.
  as_var_fig_chunk <- colSums(
    observed_unsigned_by_draw * (as_matrix %*% observed_unsigned_by_draw)
  )
  as_radius_chunk <- 1.959964 * sqrt(pmax(as_var_fig_chunk / N, 0))

  taus <- c(taus, tau_hat_chunk)
  vhat_cc <- c(vhat_cc, vhat_cc_chunk)
  vhat_as <- c(vhat_as, (as_radius_chunk / 1.959964) ^ 2)
  draws_done <- draws_done + chunk_draws
}

# =============================================================================
# 7. Summarize the simulated draws and write one result row
# =============================================================================

# All variance quantities here are on the Var(tau_hat) scale. Jon's Julia
# table stores N * Var(tau_hat), but the relative statistics below are the same
# on either scale.
true_var <- stats::var(taus)
bias <- (mean(vhat_cc) - true_var) / true_var  # Relative bias, not absolute bias.
precision <- stats::sd(vhat_cc) / true_var
radius <- 1.959964 * sqrt(pmax(vhat_cc, 0))
coverage <- mean(abs(taus - true_tau) <= radius)
width_relative_as <- mean(radius) / mean(1.959964 * sqrt(pmax(vhat_as, 0)))

results <- data.frame(
  draws = opts$draws,
  true_tau = true_tau,
  true_variance = true_var,
  mean_vhat_cc = mean(vhat_cc),
  bias = bias,
  precision = precision,
  coverage95 = coverage,
  width_relative_as = width_relative_as
)

write.csv(results, opts$output_file, row.names = FALSE)
print(results)

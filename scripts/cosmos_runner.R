#!/usr/bin/env Rscript
# ============================================================
# cosmos_runner.R
# Runs a COSMOS analysis from the command line.
#
# Usage:
#   Rscript cosmos_runner.R \
#       --rna       <path_to_RNA_CSV> \
#       --metab     <path_to_metabolite_CSV> \
#       --direction <signaling_to_metabolism | metabolism_to_signaling> \
#       --outdir    <output_directory> \
#       [--max_nodes <integer, default 50>] \
#       [--solver    <lpSolve, default lpSolve>]
#
# Input file formats:
#   RNA CSV:        Two columns – "gene" and "t_value" (or any numeric score)
#   Metabolite CSV: Two columns – "metabolite" and "score"
#
# Outputs are written as CSV files into --outdir.
# ============================================================

suppressPackageStartupMessages({
    library(cosmosR)
    library(dorothea)
    library(progeny)
})

# ---- Parse command-line arguments --------------------------
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
    idx <- which(args == flag)
    if (length(idx) == 0) return(default)
    return(args[idx + 1])
}

rna_path   <- get_arg("--rna")
metab_path <- get_arg("--metab")
direction  <- get_arg("--direction", "signaling_to_metabolism")
outdir     <- get_arg("--outdir", "data/cosmos_output")
max_nodes  <- as.integer(get_arg("--max_nodes", "50"))
solver     <- get_arg("--solver", "lpSolve")
csv_sep    <- get_arg("--sep", ",")

# ---- Validate inputs --------------------------------------
if (is.null(rna_path) || is.null(metab_path)) {
    stop("Both --rna and --metab arguments are required.")
}
if (!file.exists(rna_path))   stop(paste("RNA file not found:", rna_path))
if (!file.exists(metab_path)) stop(paste("Metabolite file not found:", metab_path))

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat("=== COSMOS Runner ===\n")
cat("RNA file       :", rna_path, "\n")
cat("Metabolite file:", metab_path, "\n")
cat("Direction      :", direction, "\n")
cat("Output dir     :", outdir, "\n")
cat("Max nodes      :", max_nodes, "\n")
cat("Solver         :", solver, "\n")
cat("CSV separator  :", csv_sep, "\n")
cat("=====================\n\n")

# ---- Load data --------------------------------------------
cat("Loading RNA data...\n")
rna_df <- read.csv(rna_path, stringsAsFactors = FALSE, sep = csv_sep)
# Expect columns: gene, t_value
sig_input <- setNames(rna_df[[2]], rna_df[[1]])

cat("Loading metabolite data...\n")
metab_df <- read.csv(metab_path, stringsAsFactors = FALSE, sep = csv_sep)
# Expect columns: metabolite, score
metab_input <- setNames(metab_df[[2]], metab_df[[1]])

# ---- Estimate TF and pathway activities --------------------
cat("Estimating TF activities (dorothea)...\n")
tf_activities <- cosmosR::estimate_TF_activities(
    sig_input
)

cat("Estimating pathway activities (progeny)...\n")
pathway_activities <- cosmosR::estimate_pathway_activities(
    sig_input
)

# ---- Run COSMOS -------------------------------------------
cat("Running COSMOS (", direction, ")...\n")

tryCatch({
    if (direction == "signaling_to_metabolism") {
        cosmos_result <- cosmosR::run_COSMOS_signaling_to_metabolism(
            data = list(
                signaling      = sig_input,
                metabolomic    = metab_input,
                tf_activities  = tf_activities,
                pathway_scores = pathway_activities
            ),
            max_nodes = max_nodes,
            solver    = solver
        )
    } else {
        cosmos_result <- cosmosR::run_COSMOS_metabolism_to_signaling(
            data = list(
                signaling      = sig_input,
                metabolomic    = metab_input,
                tf_activities  = tf_activities,
                pathway_scores = pathway_activities
            ),
            max_nodes = max_nodes,
            solver    = solver
        )
    }

    # ---- Write outputs ----------------------------------------
    cat("Writing results...\n")

    # Network edges
    if (!is.null(cosmos_result$network)) {
        edges_file <- file.path(outdir, "cosmos_network_edges.csv")
        write.csv(cosmos_result$network, edges_file, row.names = FALSE)
        cat("  -> ", edges_file, "\n")
    }

    # Node activities
    if (!is.null(cosmos_result$node_activities)) {
        nodes_file <- file.path(outdir, "cosmos_node_activities.csv")
        write.csv(cosmos_result$node_activities, nodes_file, row.names = FALSE)
        cat("  -> ", nodes_file, "\n")
    }

    # Full result as RDS (for advanced R users)
    rds_file <- file.path(outdir, "cosmos_result.rds")
    saveRDS(cosmos_result, rds_file)
    cat("  -> ", rds_file, "\n")

    cat("\n=== COSMOS analysis completed successfully ===\n")

}, error = function(e) {
    cat("\n=== ERROR during COSMOS analysis ===\n")
    cat(conditionMessage(e), "\n")
    quit(status = 1)
})


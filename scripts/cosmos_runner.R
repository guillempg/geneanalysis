#!/usr/bin/env Rscript
# ============================================================================
# cosmos_runner.R — COSMOS-R pipeline entry point & orchestrator
# ----------------------------------------------------------------------------
# Scaffold implementing the COSMOS-R workflow diagram. Each box in the diagram
# is one file under scripts/cosmos/ (stage01..stage08); this file parses the
# CLI, sources the stages, and wires the two decision gates:
#
#   OMICs ──> [gate 1: sample size?] ──> MOFA (>=15)   ─┐
#                                    └─> (direct, <15) ─┤
#                                                       v
#                                            Footprint ─> Dataset plots
#                                                       v
#                                             Pre-processing / Pruning
#                                                       v
#                              [gate 2: used MOFA?] ─> MOON (yes)
#                                                   └─> CARNIVAL (no)
#                                                       v
#                                              Network plots + CSV outputs
#
# ---------------------------------------------------------------------------
# Usage (backward compatible with scripts/subapps/app_cosmos.py):
#   Rscript cosmos_runner.R \
#       --rna   <RNA_CSV>            (required)
#       --metab <METABOLITE_CSV>     (required)
#       [--prot    <PROTEOMICS_CSV>]        (future / MOON+CARNIVAL)
#       [--phospho <PHOSPHOPROTEOMICS_CSV>] (future / kinase footprint)
#       [--outdir    <dir>            default data/cosmos_output]
#       [--direction <signaling_to_metabolism | metabolism_to_signaling>]
#       [--max_nodes <int>           default 50]
#       [--solver    <lpSolve|cbc>   default lpSolve]
#       [--sep       <, | ; | \t>    default ,]
#       [--mode      <matrix|logfc>  default logfc]
#       [--n_samples <int>           sample count for gate 1 (matrix mode)]
#       [--use_mofa  <auto|yes|no>   override for gate 1, default auto]
#       [--n_factors <int>           MOFA factors, default 10]
#       [--pkn       <meta_network.RData>]
#       [--ligand_receptor]          enable LIANA ligand-receptor footprint
#
# STATUS: stages 01-08 implemented. Kinase/phosphatase and ligand-receptor
# footprint sub-analyses remain stubs (need OmnipathR KSN / LIANA) and log
# [STUB] at runtime; everything else runs end to end.
# ============================================================================

# ---- Source the stage modules relative to this script ---------------------
.here <- local({
    all_args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", all_args, value = TRUE)
    if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
})
source(file.path(.here, "cosmos", "utils.R"))
for (stage in sprintf("stage%02d", 1:8)) {
    f <- list.files(file.path(.here, "cosmos"), pattern = sprintf("^%s_.*\\.R$", stage), full.names = TRUE)
    if (length(f)) source(f[1])
}

# ---- Parse CLI into an `opts` list -----------------------------------------
parse_opts <- function(args) {
    opts <- list(
        rna       = cosmos_get_arg(args, "--rna"),
        metab     = cosmos_get_arg(args, "--metab"),
        prot      = cosmos_get_arg(args, "--prot"),
        phospho   = cosmos_get_arg(args, "--phospho"),
        outdir    = cosmos_get_arg(args, "--outdir", "data/cosmos_output"),
        direction = cosmos_get_arg(args, "--direction", "signaling_to_metabolism"),
        max_nodes = as.integer(cosmos_get_arg(args, "--max_nodes", "50")),
        solver    = cosmos_get_arg(args, "--solver", "lpSolve"),
        sep       = cosmos_get_arg(args, "--sep", ","),
        mode      = cosmos_get_arg(args, "--mode", "logfc"),
        n_samples = as.integer(cosmos_get_arg(args, "--n_samples", "0")),
        use_mofa  = cosmos_get_arg(args, "--use_mofa", "auto"),
        n_factors = as.integer(cosmos_get_arg(args, "--n_factors", "10")),
        pkn       = cosmos_get_arg(args, "--pkn"),
        max_depth = as.integer(cosmos_get_arg(args, "--max_depth", "6")),
        tf_pval   = as.numeric(cosmos_get_arg(args, "--tf_pval", "0.05")),
        max_signaling = as.integer(cosmos_get_arg(args, "--max_signaling", "0")),
        prune_unexpressed = !("--no_prune_unexpressed" %in% args),
        ligand_receptor = "--ligand_receptor" %in% args
    )
    if (is.null(opts$rna) || is.null(opts$metab)) {
        stop("Both --rna and --metab arguments are required.")
    }
    opts
}

#' First decision gate: do we run MOFA?
#' auto => sample-driven (matrix mode with n_samples >= threshold); the
#' --use_mofa flag forces yes/no.
should_use_mofa <- function(omics, opts) {
    switch(opts$use_mofa,
        yes = TRUE,
        no  = FALSE,
        # auto:
        omics$mode == "matrix" && omics$n_samples >= COSMOS_SAMPLE_SIZE_THRESHOLD
    )
}

# ---- Orchestrate -----------------------------------------------------------
run_pipeline <- function(opts) {
    cat("=== COSMOS-R pipeline ===\n")
    cat(sprintf("outdir=%s direction=%s solver=%s mode=%s\n",
                opts$outdir, opts$direction, opts$solver, opts$mode))
    dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)

    # Stage 01 — load omics
    omics <- cosmos_load_omics(opts)

    # Gate 1 — sample size -> MOFA or direct
    used_mofa <- should_use_mofa(omics, opts)
    cosmos_log("\n[gate 1] sample size => %s",
               if (used_mofa) "MOFA path (>= 15 samples)" else "direct footprint (< 15 samples)")

    mofa <- NULL
    if (used_mofa) {
        mofa <- cosmos_run_mofa(omics, opts)             # Stage 02
        footprint_input <- mofa$W
    } else {
        footprint_input <- omics$layers$rna              # logFC/t-stat table
    }

    footprint <- cosmos_run_footprint(footprint_input, used_mofa, omics, opts)  # Stage 03
    cosmos_plot_dataset(footprint, opts)                                        # Stage 04
    meta_network <- cosmos_preprocess_prune(footprint, omics, opts)             # Stage 05

    # Gate 2 — used MOFA? -> MOON or CARNIVAL
    cosmos_log("\n[gate 2] used MOFA => %s", if (used_mofa) "MOON" else "CARNIVAL")
    network <- if (used_mofa) {
        cosmos_run_moon(meta_network, footprint, mofa, opts)          # Stage 06
    } else {
        cosmos_run_carnival(meta_network, footprint, omics, opts)     # Stage 07
    }

    cosmos_plot_network(network, opts)                                # Stage 08

    # ---- App-contract outputs (consumed by app_cosmos.py) ------------------
    # Written even when empty so the UI sees the expected filenames.
    cosmos_write_csv(network$edges, opts$outdir, "cosmos_network_edges.csv")
    cosmos_write_csv(network$nodes, opts$outdir, "cosmos_node_activities.csv")
    saveRDS(network, file.path(opts$outdir, "cosmos_result.rds"))

    cat("\n=== COSMOS-R pipeline finished ===\n")
}

# ---- Main ------------------------------------------------------------------
opts <- parse_opts(commandArgs(trailingOnly = TRUE))
tryCatch(
    run_pipeline(opts),
    error = function(e) {
        cat("\n=== ERROR in COSMOS-R pipeline ===\n")
        cat(conditionMessage(e), "\n")
        quit(status = 1)
    }
)

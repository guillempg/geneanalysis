# ============================================================================
# Stage 07 — Network Integration with CARNIVAL     [ "Did you use MOFA?" = NO ]
# ----------------------------------------------------------------------------
# Use the meta-PKN to systematically search causal paths between the
# deregulated TFs, kinases/phosphatases and metabolites via Integer Linear
# Programming (ILP). Best when you start from logFC / t-stats for a single
# patient-vs-control comparison and want one causal network.
#
#   R packages  : cosmosR, CARNIVAL, ompr
#   Input files : prep from Stage 05 (meta_network, signaling, metabolic,
#                 expressed_genes, tf_regulon)
#   Output files: causal subnetwork (cosmos_network_edges.csv /
#                 cosmos_node_activities.csv / cosmos_result.rds)
#
# cosmosR flow: preprocess_COSMOS_*() prunes + prepares the CARNIVAL input,
# run_COSMOS_*() runs the ILP, format_COSMOS_res() -> SIF + node attributes.
#
# Reference prototype (TRAF7, standalone CARNIVAL): CARNIVAL_TFs_prot_phospho.R
# ============================================================================

#' @param prep list from cosmos_preprocess_prune()
#' @param footprint list from cosmos_run_footprint()
#' @param omics list from cosmos_load_omics()
#' @param opts parsed options (opts$direction, opts$max_nodes, opts$solver, opts$max_depth)
#' @return list(edges = <df>, nodes = <df>, method = "CARNIVAL")
cosmos_run_carnival <- function(prep, footprint, omics, opts) {
    cosmos_log_stage("Stage 07 — Network Integration with CARNIVAL")
    cosmos_log("Direction: %s | solver: %s", opts$direction, opts$solver)
    suppressPackageStartupMessages(library(cosmosR))

    if (length(prep$signaling) == 0 || is.null(prep$metabolic) || length(prep$metabolic) == 0) {
        cosmos_log("  [skip] need both signaling and metabolic inputs mapped to the network")
        return(list(edges = data.frame(), nodes = data.frame(), method = "CARNIVAL"))
    }

    # CARNIVAL solver options; keep temp/LP files inside the output folder.
    copts <- default_CARNIVAL_options(solver = opts$solver)
    workdir <- file.path(normalizePath(opts$outdir, mustWork = FALSE), "carnival_tmp")
    dir.create(workdir, showWarnings = FALSE, recursive = TRUE)
    copts$outputFolder <- workdir
    copts$workdir      <- workdir
    # cbc/cplex need an explicit path to the solver binary.
    if (identical(opts$solver, "cbc")) {
        cbc_path <- if (nzchar(Sys.which("cbc"))) unname(Sys.which("cbc")) else "/usr/bin/cbc"
        copts$solverPath <- cbc_path
        copts$timelimit  <- as.integer(opts$timelimit %||% 3600L)
    }
    max_depth <- as.integer(opts$max_depth %||% 6L)

    run_dir <- if (identical(opts$direction, "metabolism_to_signaling"))
        "metabolism_to_signaling" else "signaling_to_metabolism"

    cosmos_log("Preprocessing COSMOS (%s, max depth %d)...", run_dir, max_depth)
    cosmos_data <- if (run_dir == "signaling_to_metabolism") {
        preprocess_COSMOS_signaling_to_metabolism(
            meta_network            = prep$meta_network,
            tf_regulon              = prep$tf_regulon,
            signaling_data          = prep$signaling,
            metabolic_data          = prep$metabolic,
            expressed_genes         = prep$expressed_genes,
            maximum_network_depth   = max_depth,
            remove_unexpressed_nodes = !is.null(prep$expressed_genes),
            CARNIVAL_options        = copts
        )
    } else {
        preprocess_COSMOS_metabolism_to_signaling(
            meta_network            = prep$meta_network,
            tf_regulon              = prep$tf_regulon,
            signaling_data          = prep$signaling,
            metabolic_data          = prep$metabolic,
            expressed_genes         = prep$expressed_genes,
            maximum_network_depth   = max_depth,
            remove_unexpressed_nodes = !is.null(prep$expressed_genes),
            CARNIVAL_options        = copts
        )
    }

    # Run the ILP and format the result. A degenerate solution (e.g. inputs
    # whose signs admit no consistent path) makes cosmosR's result processing
    # fail on an empty join; treat that as "no network" rather than fatal.
    cosmos_log("Running CARNIVAL ILP...")
    formatted <- tryCatch({
        res <- if (run_dir == "signaling_to_metabolism") {
            run_COSMOS_signaling_to_metabolism(cosmos_data, CARNIVAL_options = copts)
        } else {
            run_COSMOS_metabolism_to_signaling(cosmos_data, CARNIVAL_options = copts)
        }
        format_COSMOS_res(res, metab_mapping = get(data("HMDB_mapper_vec", package = "cosmosR")))
    }, error = function(e) {
        cosmos_log("  [warn] no consistent CARNIVAL network for this input (%s)",
                   conditionMessage(e))
        NULL
    })
    if (is.null(formatted)) {
        return(list(edges = data.frame(), nodes = data.frame(), method = "CARNIVAL"))
    }
    edges <- as.data.frame(formatted[[1]])   # weighted SIF (Node1, Sign, Node2, Weight)
    nodes <- as.data.frame(formatted[[2]])   # node attributes (Nodes, Activity, ...)
    cosmos_log("CARNIVAL network: %d edges, %d nodes", nrow(edges), nrow(nodes))

    list(edges = edges, nodes = nodes, method = "CARNIVAL")
}

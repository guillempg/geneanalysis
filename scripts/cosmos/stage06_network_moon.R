# ============================================================================
# Stage 06 — Network Integration with MOON        [ "Did you use MOFA?" = YES ]
# ----------------------------------------------------------------------------
# MOON scores the most consistent mechanisms of the prior-knowledge network
# connecting ligands, receptors, kinases, transcription factors and
# metabolites. It builds on footprint activity scoring + network diffusion and
# performs iterative footprint scoring (a "meta-footprint") over the PKN.
# Ideal for many factors/conditions and for MOFA outputs.
#
#   R packages  : cosmosR, decoupleR
#   Input files : prep from Stage 05 (cleaned meta_network, signaling = TF
#                 activities [upstream], metabolic [downstream])
#   Output files: scored network (nodes with MOON scores + edges among them)
#
# MOON propagates scores from the downstream measurements (metabolites) upward
# through the meta-network layer by layer, optionally filtered for sign
# consistency against the upstream (TF/kinase) activities.
# ============================================================================

#' @param prep list from cosmos_preprocess_prune()
#' @param footprint list from cosmos_run_footprint()
#' @param mofa list from cosmos_run_mofa()
#' @param opts parsed options
#' @return list(edges = <df>, nodes = <df>, method = "MOON")
cosmos_run_moon <- function(prep, footprint, mofa, opts) {
    cosmos_log_stage("Stage 06 — Network Integration with MOON")
    suppressPackageStartupMessages(library(cosmosR))

    upstream   <- prep$signaling
    downstream <- prep$metabolic
    meta       <- meta_network_cleanup(prep$meta_network)   # MOON wants the cleaned PKN
    if (is.null(downstream) || length(downstream) == 0) {
        cosmos_log("  [skip] MOON needs downstream (metabolic) measurements mapped to the network")
        return(list(edges = data.frame(), nodes = data.frame(), method = "MOON"))
    }

    n_layers <- as.integer(opts$max_depth %||% 6L)
    cosmos_log("Running MOON: %d downstream, %d upstream, %d layers (ulm)",
               length(downstream), length(upstream), n_layers)

    scores <- tryCatch(
        moon(upstream_input   = if (length(upstream)) upstream else NULL,
             downstream_input = downstream,
             meta_network     = meta,
             n_layers         = n_layers,
             statistic        = "ulm"),
        error = function(e) {
            cosmos_log("  [warn] MOON scoring failed (%s)", conditionMessage(e)); NULL
        }
    )
    if (is.null(scores) || nrow(scores) == 0) {
        return(list(edges = data.frame(), nodes = data.frame(), method = "MOON"))
    }

    # Nodes: MOON score per node (source, score, level).
    nodes <- data.frame(Nodes = scores$source, Activity = scores$score,
                        level = scores$level, row.names = NULL)

    # Edges: meta-network interactions among scored nodes. Reference columns by
    # name (meta_network_cleanup does not guarantee source/interaction/target
    # ordering) and normalise to Node1 / Sign / Node2.
    scored <- unique(scores$source)
    sub <- meta[meta$source %in% scored & meta$target %in% scored, ]
    sign_col <- intersect(c("interaction", "sign", "mor"), colnames(sub))[1]
    edges <- data.frame(Node1 = sub$source, Sign = sub[[sign_col]], Node2 = sub$target,
                        row.names = NULL)
    cosmos_log("MOON network: %d scored nodes, %d edges among them",
               nrow(nodes), nrow(edges))

    list(edges = edges, nodes = nodes, method = "MOON")
}

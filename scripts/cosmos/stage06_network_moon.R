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
#   Input files : Prior knowledge network (meta_network.RData),
#                 metabolite ID mapping, TF regulons (for TF scores),
#                 MOFA factor weights
#   Output files: scored network (nodes + edges with activity scores)
# ============================================================================

#' @param meta_network filtered PKN from cosmos_preprocess_prune()
#' @param footprint list from cosmos_run_footprint()
#' @param mofa list from cosmos_run_mofa() (factor weights)
#' @param opts parsed options
#' @return list(edges = <df>, nodes = <df>) — canonical network result
cosmos_run_moon <- function(meta_network, footprint, mofa, opts) {
    cosmos_log_stage("Stage 06 — Network Integration with MOON")

    # TODO: seed MOON with TF scores (footprint$tf) + MOFA factor weights,
    #       run cosmosR MOON iterations (meta-footprint) over meta_network,
    #       map metabolites via the ID-mapping table, collect scored nodes/edges.
    cosmos_todo("Stage 06 (MOON meta-footprint scoring)")

    list(edges = data.frame(), nodes = data.frame(), method = "MOON")
}

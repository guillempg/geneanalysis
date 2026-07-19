# ============================================================================
# Stage 07 — Network Integration with CARNIVAL     [ "Did you use MOFA?" = NO ]
# ----------------------------------------------------------------------------
# Use the meta-PKN to systematically search causal paths between the
# deregulated TFs, kinases/phosphatases and metabolites via Integer Linear
# Programming (ILP). Best approach when you start from logFC / t-stats for a
# single patient-vs-control comparison and want one causal network.
#
#   R packages  : cosmosR, CARNIVAL, ompr
#   Input files : TF regulons (for TF scores), metabolite ID mapping,
#                 kinase/phosphatase activities, proteomics data
#   Output files: causal subnetworks + merged multi-omics network
#                 (.sif, .rds, CSV)
#
# Reference prototype (TRAF7, standalone CARNIVAL): CARNIVAL_TFs_prot_phospho.R
#   -> runVanillaCarnival() / runInverseCarnival() on an OmniPath PKN.
#   NOTE: the prototype calls CARNIVAL directly and omits metabolites; the
#         productised stage should route through cosmosR's meta-PKN + ompr and
#         integrate the metabolite layer.
# ============================================================================

#' @param meta_network filtered PKN from cosmos_preprocess_prune()
#' @param footprint list from cosmos_run_footprint()
#' @param omics list from cosmos_load_omics() (proteomics layer)
#' @param opts parsed options (opts$max_nodes, opts$solver, opts$direction)
#' @return list(edges = <df>, nodes = <df>) — canonical network result
cosmos_run_carnival <- function(meta_network, footprint, omics, opts) {
    cosmos_log_stage("Stage 07 — Network Integration with CARNIVAL")
    cosmos_log("Direction: %s | max_nodes: %s | solver: %s",
               opts$direction, opts$max_nodes, opts$solver)

    # TODO: assemble measurements (footprint$tf, footprint$kinase, proteomics),
    #       run cosmosR CARNIVAL (ILP via ompr) over meta_network for the
    #       requested direction, then export weightedSIF + node attributes.
    cosmos_todo("Stage 07 (cosmosR + CARNIVAL ILP)")

    list(edges = data.frame(), nodes = data.frame(), method = "CARNIVAL")
}

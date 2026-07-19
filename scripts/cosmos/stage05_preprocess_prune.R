# ============================================================================
# Stage 05 — Pre-processing / Pruning
# ----------------------------------------------------------------------------
# When transcriptomic data is available, prune the prior-knowledge network:
#   * remove mechanisms mediated by genes not expressed in ANY analysed sample
#   * compress redundant paths (nodes sharing identical downstream targets) to
#     avoid scoring biases.
#
#   R packages  : cosmosR
#   Input files : CSV with expression data (+ the base meta-PKN)
#   Output files: a filtered meta-network (in memory / .RData)
#
# cosmosR entry points:
#   * remove_unexpressed_nodes flag during preprocessing, or the lower-level
#     filter_pkn_expressed_genes() with your own expression-derived gene list.
# ============================================================================

#' @param footprint list from cosmos_run_footprint()
#' @param omics list from cosmos_load_omics() (expression for the gene filter)
#' @param opts parsed options
#' @return the filtered meta-network object consumed by MOON / CARNIVAL
cosmos_preprocess_prune <- function(footprint, omics, opts) {
    cosmos_log_stage("Stage 05 — Pre-processing / Pruning")

    # TODO: load base meta-PKN (opts$pkn / meta_network.RData), build the
    #       expressed-gene list from omics$layers$rna, then
    #       cosmosR::filter_pkn_expressed_genes(expressed_genes, meta_pkn)
    #       (and/or remove_unexpressed_nodes = TRUE in the preprocess call).
    meta_network <- cosmos_todo(
        "Stage 05 pruning (cosmosR::filter_pkn_expressed_genes)",
        "returns the base PKN unfiltered for now",
        placeholder = list(pkn = NULL, expressed_genes = character(0))
    )

    meta_network
}

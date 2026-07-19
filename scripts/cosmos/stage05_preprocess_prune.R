# ============================================================================
# Stage 05 — Pre-processing / Pruning
# ----------------------------------------------------------------------------
# When transcriptomic data is available, prune the prior-knowledge network:
#   * remove mechanisms mediated by genes not expressed in ANY analysed sample
#   * compress redundant paths (nodes sharing identical downstream targets) to
#     avoid scoring biases.
#
#   R packages  : cosmosR
#   Input files : the footprint activities + the omic layers (for expression)
#   Output files: a prepared/cleaned meta-network + the CARNIVAL/MOON inputs
#
# This stage produces the shared inputs both integration branches need:
#   * a cleaned meta_network (meta_network_cleanup)
#   * signaling_data  : named vector of TF activities (from footprint)
#   * metabolic_data  : named vector "Metab__HMDB..._<compartment>" (prepared)
#   * expressed_genes : gene ids used to drop unexpressed mechanisms
# The branch-specific pruning (remove_unexpressed_nodes, network-depth limits)
# is applied inside the CARNIVAL preprocess in Stage 07.
# ============================================================================

#' @param footprint list from cosmos_run_footprint()
#' @param omics list from cosmos_load_omics()
#' @param opts parsed options
#' @return list(meta_network, signaling, metabolic, expressed_genes, tf_regulon)
cosmos_preprocess_prune <- function(footprint, omics, opts) {
    cosmos_log_stage("Stage 05 — Pre-processing / Pruning")
    suppressPackageStartupMessages(library(cosmosR))

    # ---- Cleaned prior-knowledge network -----------------------------------
    meta_network <- get(data("meta_network", package = "cosmosR"))
    meta_network <- meta_network_cleanup(meta_network)
    net_nodes <- unique(c(meta_network$source, meta_network$target))
    cosmos_log("Meta-network after cleanup: %d edges, %d nodes",
               nrow(meta_network), length(net_nodes))

    # ---- signaling_data: TF activities from the footprint (first condition) -
    tf <- footprint$tf
    cond <- tf$condition[1]
    tf1 <- tf[tf$condition == cond, ]
    signaling <- setNames(tf1$score, tf1$source)
    signaling <- signaling[names(signaling) %in% net_nodes]
    cosmos_log("Signaling input: %d TFs in the meta-network", length(signaling))

    # ---- metabolic_data: HMDB scores -> Metab__HMDB..._<compartment> --------
    metabolic <- NULL
    metab_df <- omics$layers$metab
    if (!is.null(metab_df)) {
        if (identical(omics$mode, "matrix") && ncol(metab_df) > 2) {
            # matrix mode: collapse per-sample columns to a mean per metabolite
            m <- .cosmos_as_matrix(as.data.frame(metab_df))
            mv <- setNames(rowMeans(m), rownames(m))
        } else {
            # logFC table: id + one score column, extras ignored by name
            d <- cosmos_pick_id_score(as.data.frame(metab_df))
            mv <- setNames(d$score, d$id)
        }
        metabolic <- prepare_metab_inputs(mv, compartment_codes = c("c", "m"))
        metabolic <- metabolic[names(metabolic) %in% net_nodes]
        cosmos_log("Metabolic input: %d metabolite nodes in the meta-network",
                   length(metabolic))
    }

    # ---- expressed_genes: everything measured in the RNA layer -------------
    expressed_genes <- NULL
    if (!is.null(omics$layers$rna)) {
        expressed_genes <- as.character(omics$layers$rna[[1]])
        cosmos_log("Expressed genes: %d", length(expressed_genes))
    }

    list(meta_network    = meta_network,
         signaling       = signaling,
         metabolic       = metabolic,
         expressed_genes = expressed_genes,
         tf_regulon      = load_tf_regulon_dorothea())
}

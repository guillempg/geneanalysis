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

    # ---- Prior-knowledge network (RAW) -------------------------------------
    # IMPORTANT: pass the raw meta_network downstream. cosmosR's CARNIVAL
    # preprocess (stage 07) does its own cleanup and BREAKS on a pre-cleaned
    # network (empty solution). MOON (stage 06) cleans it itself.
    meta_network <- get(data("meta_network", package = "cosmosR"))
    net_nodes <- unique(c(meta_network$source, meta_network$target))
    cosmos_log("Meta-network (raw): %d edges, %d nodes",
               nrow(meta_network), length(net_nodes))

    # ---- signaling_data: TF activities from the footprint (first condition) -
    tf <- footprint$tf
    cond <- tf$condition[1]
    tf1 <- tf[tf$condition == cond, ]
    # Seed network integration with confidently-active TFs only. Feeding every
    # scored TF (many near-zero / noise) injects sign-conflicting inputs that
    # collapse the CARNIVAL ILP; keep significant ones, or the strongest if none.
    sig <- tf1[!is.na(tf1$p_value) & tf1$p_value < (opts$tf_pval %||% 0.05), ]
    if (nrow(sig) < 3) sig <- head(tf1[order(tf1$p_value), ], 15)
    signaling <- setNames(sig$score, sig$source)
    signaling <- signaling[names(signaling) %in% net_nodes]
    # Optionally keep only the strongest N regulators (fewer, cleaner ILP seeds).
    cap <- as.integer(opts$max_signaling %||% 0L)
    if (cap > 0 && length(signaling) > cap) {
        signaling <- signaling[order(-abs(signaling))][seq_len(cap)]
    }
    cosmos_log("Signaling input: %d significant TFs in the meta-network (of %d scored)",
               length(signaling), nrow(tf1))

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
        metabolic <- metabolic[metabolic != 0]   # seed only with measured (nonzero) metabolites
        cosmos_log("Metabolic input: %d measured metabolite nodes in the meta-network",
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

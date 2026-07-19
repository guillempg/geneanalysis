# ============================================================================
# Stage 02 — Multi-Omics Factor Analysis (MOFA)   [ >= 15 samples branch ]
# ----------------------------------------------------------------------------
# MOFA extracts latent factors that capture joint variation across omic layers
# and identifies factors associated with case/control.
#
#   R packages  : MOFA2
#   Input files : CSV per omic with rows = features (genes, proteins,
#                 metabolites) and columns = samples.
#   Output files:
#     * mofa_factor_weights.csv       (W matrix — feature x factor)
#     * mofa_sample_coordinates.csv   (Z matrix — sample x factor)
#
# The W matrix (factor weights) is what Stage 03 (Footprint) consumes on this
# branch, and the factor weights also feed Stage 06 (MOON).
# ============================================================================

#' Run MOFA2 on the multi-omic sample matrices.
#' @param omics list from cosmos_load_omics()
#' @param opts  parsed options (opts$n_factors, opts$outdir, ...)
#' @return list(W = <feature x factor df>, Z = <sample x factor df>, model = <MOFAobject>)
cosmos_run_mofa <- function(omics, opts) {
    cosmos_log_stage("Stage 02 — Multi-Omics Factor Analysis (MOFA2)")

    # TODO: build the MOFA object from omics$layers (features x samples),
    #       create_mofa() -> prepare_mofa() -> run_mofa(), then
    #       get_weights() -> W and get_factors() -> Z.
    #       n_factors from opts$n_factors (default 10).
    cosmos_todo(
        "Stage 02 (MOFA2)",
        sprintf("train %d-factor model over %d omic layer(s)",
                as.integer(opts$n_factors %||% 10L), length(omics$layers))
    )

    list(
        W = data.frame(),   # feature x factor weight matrix
        Z = data.frame(),   # sample  x factor coordinate matrix
        model = NULL
    )
}

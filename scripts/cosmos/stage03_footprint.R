# ============================================================================
# Stage 03 — Footprint Analysis
# ----------------------------------------------------------------------------
# Estimate the biological ACTIVITY of key regulators from the data (rather than
# relying on raw abundance). Three sub-analyses:
#
#   * TF activities            — gene-expression changes -> TF activity
#   * Kinase/Phosphatase       — phosphoproteomic changes -> kinase activity
#   * Ligand-Receptor          — LIANA ligand-receptor scoring
#
#   R packages  : decoupleR, DoRothEA, OmnipathR, LIANA (ligand-receptor)
#   Input files :
#     * if MOFA was used -> the MOFA factor-weight matrix (W)
#     * if not           -> logFC/FDR CSVs (patient vs control)
#   Output files:
#     * tf_activities.csv                     (TF activity scores + p-value)
#     * kinase_phosphatase_activities.csv     (activity scores + p-value)
#     * ligand_receptor_activities.csv        (optional)
#
# Reference prototype (TRAF7, standalone): Footprint_analysis_TRAF7.R
#   -> run_wmean over DoRothEA regulons; generalise it here (no hardcoded
#      TF candidate list, no hardcoded input filename).
# ============================================================================

#' @param footprint_input either MOFA W matrix (used_mofa=TRUE) or logFC table
#' @param used_mofa logical — which input contract to expect
#' @param omics list from cosmos_load_omics() (for phospho / ligand-receptor)
#' @param opts parsed options
#' @return list(tf=, kinase=, ligrec=) of activity data.frames
cosmos_run_footprint <- function(footprint_input, used_mofa, omics, opts) {
    cosmos_log_stage("Stage 03 — Footprint Analysis")
    cosmos_log("Input contract: %s", if (used_mofa) "MOFA factor weights (W)" else "logFC/FDR table")

    # TODO(TF): decoupleR::run_wmean(mat, net = DoRothEA regulons, .mor="mor")
    #           -> filter to corr_wmean, keep score + p_value.
    tf <- cosmos_todo("Stage 03 TF activities (decoupleR + DoRothEA)",
                      placeholder = data.frame())

    # TODO(Kinase): footprint scoring over phosphoproteomics (omics$layers$phospho)
    #               against a kinase-substrate network (OmnipathR).
    kinase <- cosmos_todo("Stage 03 kinase/phosphatase activities",
                          placeholder = data.frame())

    # TODO(Lig-Rec): LIANA ligand-receptor scoring (only if requested).
    ligrec <- if (isTRUE(opts$ligand_receptor)) {
        cosmos_todo("Stage 03 ligand-receptor (LIANA)", placeholder = data.frame())
    } else NULL

    list(tf = tf, kinase = kinase, ligrec = ligrec)
}

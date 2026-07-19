# ============================================================================
# Stage 04 — Plotting (individual dataset results)
# ----------------------------------------------------------------------------
# Visualise the per-dataset footprint results (Stage 03), before any network
# integration.
#
#   * Footprint Bipartite Graph — genes arranged vertically on the left,
#     TFs on the right; edges = regulon relationships.
#   * Heatmap — full regulon matrix (genes x TFs) as a grid of coloured cells,
#     for when there are too many genes for a readable bipartite graph.
#
#   R packages  : ggplot2, ComplexHeatmap, circlize
#   Input files : CSV tables with TF activity and/or kinase/phosphatase scores
#   Output files: PNG images
#
# Reference prototype (TRAF7): Footprint_analysis_TRAF7.R
#   -> PART 6 (annotated ComplexHeatmap) and PART 7 (ggplot2 bipartite graph).
# ============================================================================

#' @param footprint list from cosmos_run_footprint()
#' @param opts parsed options (opts$outdir)
#' @return character vector of written image paths
cosmos_plot_dataset <- function(footprint, opts) {
    cosmos_log_stage("Stage 04 — Plotting (dataset results)")

    # TODO(bipartite): ggplot2 two-column layout (genes left, TFs right),
    #                  edge colour by regulon sign, node fill by activity.
    cosmos_todo("Stage 04 bipartite graph (ggplot2)")

    # TODO(heatmap): ComplexHeatmap::Heatmap of the regulon matrix with
    #                circlize::colorRamp2 scales + TF/gene barplot annotations.
    cosmos_todo("Stage 04 regulon heatmap (ComplexHeatmap + circlize)")

    character(0)
}

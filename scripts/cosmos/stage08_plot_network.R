# ============================================================================
# Stage 08 — Plotting (network visualisation)
# ----------------------------------------------------------------------------
# Plot the integrated network from MOON (Stage 06) or CARNIVAL (Stage 07):
#   * node SHAPE encodes the data source of each gene (TF / protein /
#     phosphoprotein / metabolite / linker)
#   * node COLOUR reflects predicted average activity (activation vs inhibition)
#
#   R packages  : igraph, dplyr, visNetwork
#   Input files : the scored network (nodes + edges) from Stage 06/07
#   Output files: PNG image(s) and/or an interactive network (.html)
#
# Reference prototype (TRAF7): CARNIVAL_TFs_prot_phospho.R
#   -> PART 8 (ggraph static plot) and PART 9 (visNetwork interactive HTML).
# ============================================================================

#' @param network list(edges=, nodes=, method=) from Stage 06/07
#' @param opts parsed options (opts$outdir)
#' @return character vector of written artefact paths
cosmos_plot_network <- function(network, opts) {
    cosmos_log_stage("Stage 08 — Plotting (network)")
    cosmos_log("Method: %s", network$method %||% "unknown")

    # TODO(static): igraph::graph_from_data_frame(network$edges) + ggraph layout,
    #               shape by data_source, fill by activity -> PNG.
    cosmos_todo("Stage 08 static network plot (igraph)")

    # TODO(interactive): visNetwork(nodes, edges) with legend + physics -> HTML.
    cosmos_todo("Stage 08 interactive network (visNetwork .html)")

    character(0)
}

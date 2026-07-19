# ============================================================================
# Stage 08 — Plotting (network visualisation)
# ----------------------------------------------------------------------------
# Plot the integrated network from MOON (Stage 06) or CARNIVAL (Stage 07):
#   * node COLOUR reflects predicted activity (activation vs inhibition)
#   * edge COLOUR reflects the interaction sign
#
#   R packages  : igraph, ggraph, visNetwork
#   Input files : the scored network (nodes + edges) from Stage 06/07
#   Output files: network_plot.png  +  network_interactive.html
#
# Large networks (MOON can score thousands of nodes) are subset to the most
# active nodes so the figure stays legible.
#
# Reference prototype (TRAF7): CARNIVAL_TFs_prot_phospho.R (PART 8/9).
# ============================================================================

#' @param network list(edges = <Node1,Sign,Node2[,Weight]>, nodes = <Nodes,Activity>, method)
#' @param opts parsed options (opts$outdir, opts$max_plot_nodes)
#' @return character vector of written artefact paths
cosmos_plot_network <- function(network, opts) {
    cosmos_log_stage("Stage 08 — Plotting (network)")
    cosmos_log("Method: %s", network$method %||% "unknown")

    edges <- network$edges
    nodes <- network$nodes
    if (is.null(edges) || nrow(edges) == 0 || is.null(nodes) || nrow(nodes) == 0) {
        cosmos_log("  empty network; nothing to plot")
        return(character(0))
    }
    suppressPackageStartupMessages({
        library(igraph); library(ggraph); library(ggplot2); library(visNetwork)
    })

    # ---- Subset to the most active nodes for legibility --------------------
    max_nodes <- as.integer(opts$max_plot_nodes %||% 60L)
    act <- setNames(as.numeric(nodes$Activity), nodes$Nodes)
    keep <- names(sort(abs(act), decreasing = TRUE))[seq_len(min(max_nodes, length(act)))]
    e <- edges[edges$Node1 %in% keep & edges$Node2 %in% keep, , drop = FALSE]
    keep <- intersect(keep, unique(c(e$Node1, e$Node2)))
    if (length(keep) < 2 || nrow(e) == 0) {
        cosmos_log("  too few connected top nodes to plot")
        return(character(0))
    }
    cosmos_log("Plotting top %d nodes / %d edges", length(keep), nrow(e))

    written <- character(0)

    # ---- Static plot (igraph + ggraph) -------------------------------------
    g <- graph_from_data_frame(
        d = data.frame(from = e$Node1, to = e$Node2, sign = sign(as.numeric(e$Sign))),
        vertices = data.frame(name = keep, activity = act[keep]),
        directed = TRUE
    )
    p <- ggraph(g, layout = "fr") +
        geom_edge_link(aes(colour = factor(sign)),
                       arrow = arrow(length = unit(2, "mm")),
                       end_cap = circle(3, "mm"), alpha = 0.6, show.legend = TRUE) +
        geom_node_point(aes(fill = activity), shape = 21, size = 6) +
        geom_node_text(aes(label = name), repel = TRUE, size = 2.4, max.overlaps = 30) +
        scale_edge_colour_manual(values = c("-1" = "#3498DB", "1" = "#E74C3C"),
                                 name = "Sign", labels = c("inhibition", "activation")) +
        scale_fill_gradient2(low = "#3498DB", mid = "white", high = "#E74C3C", name = "Activity") +
        labs(title = sprintf("%s network (top %d nodes)", network$method, length(keep))) +
        theme_void(base_size = 11)
    f_png <- file.path(opts$outdir, "network_plot.png")
    ggsave(f_png, p, width = 10, height = 9, dpi = 150, bg = "white")
    cosmos_log("  -> %s", f_png); written <- c(written, f_png)

    # ---- Interactive plot (visNetwork) -------------------------------------
    vnodes <- data.frame(
        id    = keep,
        label = keep,
        value = abs(act[keep]) + 1,
        color = ifelse(act[keep] > 0, "#E74C3C", ifelse(act[keep] < 0, "#3498DB", "#95A5A6")),
        title = sprintf("<b>%s</b><br>Activity: %.3f", keep, act[keep]),
        stringsAsFactors = FALSE
    )
    vedges <- data.frame(
        from   = e$Node1, to = e$Node2,
        color  = ifelse(as.numeric(e$Sign) >= 0, "#E74C3C", "#3498DB"),
        arrows = "to", stringsAsFactors = FALSE
    )
    vn <- visNetwork(vnodes, vedges,
                     main = sprintf("%s network", network$method),
                     width = "100%", height = "800px") %>%
        visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
                   nodesIdSelection = TRUE) %>%
        visInteraction(navigationButtons = TRUE)
    f_html <- file.path(opts$outdir, "network_interactive.html")
    # selfcontained=TRUE needs pandoc; fall back to a non-embedded file if absent.
    ok <- tryCatch({ visSave(vn, file = f_html, selfcontained = TRUE); TRUE },
                   error = function(e) FALSE)
    if (!ok) tryCatch(visSave(vn, file = f_html, selfcontained = FALSE),
                      error = function(e) cosmos_log("  [warn] could not write interactive HTML"))
    if (file.exists(f_html)) { cosmos_log("  -> %s", f_html); written <- c(written, f_html) }

    written
}

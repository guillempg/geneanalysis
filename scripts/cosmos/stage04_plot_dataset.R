# ============================================================================
# Stage 04 — Plotting (individual dataset results)
# ----------------------------------------------------------------------------
# Visualise the per-dataset footprint results (Stage 03), before any network
# integration.
#
#   * Footprint Bipartite Graph — genes arranged vertically on the left,
#     TFs on the right; edges = regulon relationships (green = activation,
#     red = repression), TF nodes coloured by activity.
#   * Heatmap — regulon matrix (targets x TFs) as a grid of coloured cells.
#
#   R packages  : ggplot2  (ComplexHeatmap/circlize are an optional upgrade
#                 once they are in the image)
#   Input files : TF activity table + the regulon network / expression matrix
#                 carried on the footprint result from Stage 03
#   Output files: PNG images
#
# Reference prototype (TRAF7): Footprint_analysis_TRAF7.R (PART 6/7).
# ============================================================================

#' @param footprint list from cosmos_run_footprint() (tf, .mat, .network)
#' @param opts parsed options (opts$outdir)
#' @return character vector of written image paths
cosmos_plot_dataset <- function(footprint, opts) {
    cosmos_log_stage("Stage 04 — Plotting (dataset results)")
    suppressPackageStartupMessages(library(ggplot2))

    tf <- footprint$tf
    net <- footprint$.network
    mat <- footprint$.mat
    if (is.null(tf) || nrow(tf) == 0) {
        cosmos_log("  no TF activities to plot; skipping")
        return(character(0))
    }

    # Use the first condition for the per-dataset view.
    cond <- tf$condition[1]
    tf1 <- tf[tf$condition == cond, ]
    expr <- setNames(mat[, 1], rownames(mat))

    written <- character(0)
    top_tfs <- head(tf1$source[order(-abs(tf1$score))], 10)

    # ---- Bipartite graph (genes left, TFs right) --------------------------
    edges <- net[net$tf %in% top_tfs, ]
    edges <- edges[edges$target %in% names(expr), ]
    # keep each TF's strongest-expression targets so the plot stays readable
    edges <- do.call(rbind, lapply(split(edges, edges$tf), function(d) {
        d <- d[order(-abs(expr[d$target])), ]
        head(d, 4)
    }))
    if (!is.null(edges) && nrow(edges) > 0) {
        genes <- unique(edges$target)
        g_pos <- data.frame(name = genes, x = 0,
                            y = seq_along(genes) - mean(seq_along(genes)))
        t_pos <- data.frame(name = top_tfs, x = 1,
                            y = scales::rescale(seq_along(top_tfs),
                                                to = range(g_pos$y)))
        seg <- data.frame(
            x = 0, xend = 1,
            y    = g_pos$y[match(edges$target, g_pos$name)],
            yend = t_pos$y[match(edges$tf, t_pos$name)],
            sign = ifelse(edges$mor >= 0, "activation", "repression")
        )
        g_pos$expr <- expr[g_pos$name]
        t_pos$act  <- tf1$score[match(t_pos$name, tf1$source)]

        p_bip <- ggplot() +
            geom_segment(data = seg,
                         aes(x = x, xend = xend, y = y, yend = yend, colour = sign),
                         alpha = 0.6) +
            geom_point(data = g_pos, aes(x = x, y = y, fill = expr),
                       shape = 21, size = 5) +
            geom_point(data = t_pos, aes(x = x, y = y, fill = act),
                       shape = 23, size = 6) +
            geom_text(data = g_pos, aes(x = x - 0.05, y = y, label = name),
                      hjust = 1, size = 2.6) +
            geom_text(data = t_pos, aes(x = x + 0.05, y = y, label = name),
                      hjust = 0, size = 3) +
            scale_colour_manual(values = c(activation = "forestgreen", repression = "red")) +
            scale_fill_gradient2(low = "#3498DB", mid = "white", high = "#E74C3C") +
            xlim(-0.6, 1.6) +
            labs(title = "Footprint bipartite graph", colour = "Regulation",
                 fill = "score / expr") +
            theme_void(base_size = 11)

        f_bip <- file.path(opts$outdir, "footprint_bipartite.png")
        ggsave(f_bip, p_bip, width = 9, height = 8, dpi = 150, bg = "white")
        cosmos_log("  -> %s", f_bip); written <- c(written, f_bip)
    } else {
        cosmos_log("  no regulon edges among the selected TFs/genes; skipping bipartite")
    }

    # ---- Regulon heatmap (targets x TFs, coloured by mor) ------------------
    hm_edges <- net[net$tf %in% top_tfs, ]
    hm_edges <- hm_edges[hm_edges$target %in% names(expr), ]
    top_targets <- head(unique(hm_edges$target[order(-abs(expr[hm_edges$target]))]), 25)
    hm_edges <- hm_edges[hm_edges$target %in% top_targets, ]
    if (nrow(hm_edges) > 0) {
        p_hm <- ggplot(hm_edges, aes(x = tf, y = target, fill = mor)) +
            geom_tile(colour = "grey85") +
            scale_fill_gradient2(low = "#3498DB", mid = "white", high = "#E74C3C") +
            labs(title = "Regulon matrix (targets x TFs)", x = "TF", y = "Target gene",
                 fill = "mor") +
            theme_minimal(base_size = 10) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1))

        f_hm <- file.path(opts$outdir, "footprint_heatmap.png")
        ggsave(f_hm, p_hm, width = 8, height = 9, dpi = 150, bg = "white")
        cosmos_log("  -> %s", f_hm); written <- c(written, f_hm)
    }

    written
}

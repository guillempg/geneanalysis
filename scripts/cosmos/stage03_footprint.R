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
# ============================================================================

#' Coerce a feature-by-value data.frame (first column = feature id) into a
#' numeric matrix with feature ids as rownames.
.cosmos_as_matrix <- function(df) {
    ids <- as.character(df[[1]])
    vals <- df[, -1, drop = FALSE]
    m <- data.matrix(vals)
    storage.mode(m) <- "double"
    rownames(m) <- ids
    if (ncol(m) == 0) stop("Footprint input has no numeric value columns.")
    if (is.null(colnames(m))) colnames(m) <- sprintf("cond%d", seq_len(ncol(m)))
    m
}

#' High-confidence DoRothEA regulons as a decoupleR network (source/target/mor).
#' Uses the bundled dorothea_hs data object (no network access required).
.cosmos_dorothea_network <- function(levels = c("A", "B", "C")) {
    data(list = "dorothea_hs", package = "dorothea", envir = environment())
    net <- get("dorothea_hs", envir = environment())
    net <- net[net$confidence %in% levels, c("tf", "target", "mor")]
    unique(net)
}

#' @param footprint_input either MOFA W matrix (used_mofa=TRUE) or logFC table
#' @param used_mofa logical — which input contract to expect
#' @param omics list from cosmos_load_omics() (for phospho / ligand-receptor)
#' @param opts parsed options
#' @return list(tf=, kinase=, ligrec=, .mat=, .network=)
cosmos_run_footprint <- function(footprint_input, used_mofa, omics, opts) {
    cosmos_log_stage("Stage 03 — Footprint Analysis")
    cosmos_log("Input contract: %s", if (used_mofa) "MOFA factor weights (W)" else "logFC/FDR table")

    suppressPackageStartupMessages({
        library(decoupleR)
        library(dorothea)
    })

    # ---- TF activities (decoupleR weighted mean over DoRothEA) -------------
    # footprint_input is either a MOFA weight matrix (features x factors, ids in
    # rownames) or a logFC data.frame (first column = feature id).
    mat <- if (is.matrix(footprint_input)) {
        m <- footprint_input; storage.mode(m) <- "double"
        if (is.null(colnames(m))) colnames(m) <- sprintf("factor%d", seq_len(ncol(m)))
        m
    } else {
        # logFC table: keep id + one score column, ignore p_value/FDR/... by name
        d <- cosmos_pick_id_score(as.data.frame(footprint_input))
        matrix(d$score, ncol = 1, dimnames = list(d$id, "score"))
    }
    net <- .cosmos_dorothea_network()
    cosmos_log("TF footprint: %d features x %d condition(s) over %d regulon edges",
               nrow(mat), ncol(mat), nrow(net))

    acts <- decoupleR::run_wmean(
        mat     = mat,
        network = net,
        .source = "tf",
        .target = "target",
        .mor    = "mor",
        times   = 100,
        minsize = 5
    )
    # keep the normalised weighted-mean statistic
    tf <- as.data.frame(acts[acts$statistic == "norm_wmean",
                             c("source", "condition", "score", "p_value")])
    tf <- tf[order(-abs(tf$score)), ]
    cosmos_write_csv(tf, opts$outdir, "tf_activities.csv")
    cosmos_log("  %d TFs scored; %d significant (p<0.05)",
               nrow(tf), sum(tf$p_value < 0.05, na.rm = TRUE))

    # ---- Kinase / phosphatase activities -----------------------------------
    # Needs a phospho layer + a kinase-substrate network (OmnipathR /
    # decoupleR::get_ksn_omnipath). Deferred until those deps are in the image.
    kinase <- if (!is.null(omics$layers$phospho)) {
        cosmos_todo("Stage 03 kinase/phosphatase activities",
                    "phospho present but OmnipathR kinase-substrate network not yet available",
                    placeholder = data.frame())
    } else NULL

    # ---- Ligand-receptor (LIANA) -------------------------------------------
    ligrec <- if (isTRUE(opts$ligand_receptor)) {
        cosmos_todo("Stage 03 ligand-receptor (LIANA)",
                    "requires the liana package", placeholder = data.frame())
    } else NULL

    list(tf = tf, kinase = kinase, ligrec = ligrec, .mat = mat, .network = net)
}

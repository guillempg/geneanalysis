# ============================================================================
# Stage 02 — Multi-Omics Factor Analysis (MOFA)   [ >= 15 samples branch ]
# ----------------------------------------------------------------------------
# MOFA extracts latent factors that capture joint variation across omic layers
# and identifies factors associated with case/control.
#
#   R packages  : MOFA2  (training runs through the mofapy2 Python backend)
#   Input files : CSV per omic with rows = features (genes, proteins,
#                 metabolites) and columns = samples.
#   Output files:
#     * mofa_factor_weights.csv       (W matrix — feature x factor, per view)
#     * mofa_sample_coordinates.csv   (Z matrix — sample x factor)
#     * mofa_model.hdf5               (trained model)
#
# The W matrix (factor weights) is what Stage 03 (Footprint) consumes on this
# branch, and the factor weights also feed Stage 06 (MOON).
# ============================================================================

#' Run MOFA2 on the multi-omic sample matrices.
#' @param omics list from cosmos_load_omics()
#' @param opts  parsed options (opts$n_factors, opts$outdir, ...)
#' @return list(W = <feature x factor matrix, primary view>,
#'              W_all = <named list of per-view weight matrices>,
#'              Z = <sample x factor matrix>, model = <MOFAobject>)
cosmos_run_mofa <- function(omics, opts) {
    cosmos_log_stage("Stage 02 — Multi-Omics Factor Analysis (MOFA2)")
    suppressPackageStartupMessages(library(MOFA2))

    # ---- Build views (features x samples) and align on common samples ------
    views <- lapply(omics$layers, function(df) .cosmos_as_matrix(as.data.frame(df)))
    common <- Reduce(intersect, lapply(views, colnames))
    if (length(common) < COSMOS_SAMPLE_SIZE_THRESHOLD) {
        cosmos_log("  [warn] only %d samples common to all views", length(common))
    }
    views <- lapply(views, function(m) m[, common, drop = FALSE])
    cosmos_log("Views: %s | %d common samples",
               paste(sprintf("%s(%d)", names(views), vapply(views, nrow, 1L)), collapse = ", "),
               length(common))

    # ---- Configure + train --------------------------------------------------
    n_factors <- as.integer(opts$n_factors %||% 10L)
    mofa <- create_mofa(views)
    model_opts <- get_default_model_options(mofa)
    model_opts$num_factors <- n_factors
    train_opts <- get_default_training_options(mofa)
    train_opts$convergence_mode <- "fast"
    train_opts$seed <- 42L
    train_opts$verbose <- FALSE
    mofa <- prepare_mofa(mofa,
                         model_options    = model_opts,
                         training_options = train_opts)

    outfile <- file.path(normalizePath(opts$outdir, mustWork = FALSE), "mofa_model.hdf5")
    cosmos_log("Training MOFA2 (%d factors) via mofapy2...", n_factors)
    mofa <- run_mofa(mofa, outfile = outfile, use_basilisk = FALSE)

    # ---- Extract W (weights) and Z (factors) -------------------------------
    W_all <- get_weights(mofa, as.data.frame = FALSE)   # list per view: features x factors
    Z_list <- get_factors(mofa, as.data.frame = FALSE)  # list per group: samples x factors
    Z <- Z_list[[1]]

    # primary view for footprint = RNA if present, else the first view
    primary <- if ("rna" %in% names(W_all)) "rna" else names(W_all)[1]
    W <- W_all[[primary]]
    cosmos_log("MOFA done: %d factors; primary view '%s' (%d features)",
               ncol(Z), primary, nrow(W))

    # ---- Persist W (long form) and Z ---------------------------------------
    w_long <- do.call(rbind, lapply(names(W_all), function(v) {
        m <- W_all[[v]]
        data.frame(view = v, feature = rownames(m), m, row.names = NULL, check.names = FALSE)
    }))
    cosmos_write_csv(w_long, opts$outdir, "mofa_factor_weights.csv")
    cosmos_write_csv(data.frame(sample = rownames(Z), Z, check.names = FALSE),
                     opts$outdir, "mofa_sample_coordinates.csv")

    list(W = W, W_all = W_all, Z = Z, model = mofa)
}

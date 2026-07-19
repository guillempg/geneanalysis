# ============================================================================
# Stage 01 — OMICs DATASETS  (workflow diagram: entry node)
# ----------------------------------------------------------------------------
# Loads whichever of the four omic layers the user provided and decides which
# input MODE we are in, which in turn drives the first decision gate.
#
#   Omic layers : RNA-seq, Proteomics, Phosphoproteomics, Metabolomics
#
#   Two input modes are supported:
#     * "matrix" : features x samples matrices (one file per omic). Enables
#                  MOFA when the sample count clears the threshold.
#     * "logfc"  : precomputed patient-vs-control statistics (e.g. gene,t_value
#                  or gene,logFC,FDR). No per-sample data => MOFA is skipped.
#
#   Output: an in-memory `omics` list consumed by every downstream stage:
#     list(layers = list(rna=, prot=, phospho=, metab=),
#          mode = "matrix" | "logfc",
#          n_samples = <int>)
# ============================================================================

#' Count the value (non-id) columns of a loaded omic data.frame.
#' The first column is always the feature id (gene / metabolite).
.cosmos_value_cols <- function(df) setdiff(colnames(df), colnames(df)[1])

#' Load the provided omic layers and classify the input mode.
#' @param opts parsed options list (see cosmos_runner.R)
cosmos_load_omics <- function(opts) {
    cosmos_log_stage("Stage 01 — Load OMICs datasets")

    layers <- list()
    for (layer in c("rna", "prot", "phospho", "metab")) {
        path <- opts[[layer]]
        if (!is.null(path)) {
            df <- cosmos_read_csv(path, opts$sep)
            cosmos_log("Loading %-8s: %s  (%d rows x %d cols)",
                       layer, path, nrow(df), ncol(df))
            layers[[layer]] <- df
        }
    }
    if (length(layers) == 0) stop("No omic input files were provided.")

    # mode: trust the explicit flag, but sanity-check against column shape and
    # warn on an obvious mismatch (a "logfc" file with many sample columns, or
    # a "matrix" file with only one value column).
    mode <- opts$mode
    primary <- layers$rna %||% layers[[1]]
    n_value_cols <- length(.cosmos_value_cols(primary))
    if (mode == "matrix" && n_value_cols < 3) {
        cosmos_log("  [warn] --mode matrix but only %d value column(s) in the primary layer", n_value_cols)
    }
    if (mode == "logfc" && n_value_cols >= 4) {
        cosmos_log("  [warn] --mode logfc but %d value columns look like a sample matrix", n_value_cols)
    }

    # n_samples: in matrix mode = value columns of the primary layer; an
    # explicit --n_samples overrides. In logfc mode there are no samples.
    n_samples <- if (mode == "matrix") {
        if (!is.null(opts$n_samples) && opts$n_samples > 0) opts$n_samples else n_value_cols
    } else {
        0L
    }

    cosmos_log("Mode: %s | samples: %d | layers: %s",
               mode, n_samples, paste(names(layers), collapse = ", "))

    list(layers = layers, mode = mode, n_samples = as.integer(n_samples))
}

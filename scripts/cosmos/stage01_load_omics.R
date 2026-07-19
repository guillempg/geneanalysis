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

#' Load the provided omic layers and classify the input mode.
#' @param opts parsed options list (see cosmos_runner.R)
cosmos_load_omics <- function(opts) {
    cosmos_log_stage("Stage 01 — Load OMICs datasets")

    layers <- list()
    for (layer in c("rna", "prot", "phospho", "metab")) {
        path <- opts[[layer]]
        if (!is.null(path)) {
            cosmos_log("Loading %-8s: %s", layer, path)
            layers[[layer]] <- cosmos_read_csv(path, opts$sep)
        }
    }
    if (length(layers) == 0) stop("No omic input files were provided.")

    # TODO: infer mode from column structure instead of trusting the flag.
    #   - a wide matrix (>2 numeric columns, samples as columns) => "matrix"
    #   - a 2-3 column stats table (gene,t_value | gene,logFC,FDR)  => "logfc"
    mode <- cosmos_todo(
        "Stage 01 input-mode detection",
        "defaulting to opts$mode; implement column-shape sniffing",
        placeholder = opts$mode
    )

    # TODO: derive true sample count from the matrix columns per omic.
    n_samples <- cosmos_todo(
        "Stage 01 sample-size detection",
        "using opts$n_samples override; implement per-omic column count",
        placeholder = as.integer(opts$n_samples %||% 0L)
    )

    list(layers = layers, mode = mode, n_samples = n_samples)
}

# ============================================================================
# scripts/cosmos/utils.R
# Shared helpers for the COSMOS-R pipeline scaffold.
#
# Nothing here is COSMOS-specific: argument parsing, logging, IO helpers and
# the "not yet implemented" marker used by the stage stubs.
# ============================================================================

# Sample-size threshold for the first decision gate in the workflow diagram
# ("What is your sample size?"). >= this many samples => MOFA path.
COSMOS_SAMPLE_SIZE_THRESHOLD <- 15L

# ---- Command-line arguments ------------------------------------------------

#' Return the value that follows `flag` in a character vector of CLI args.
#' @param args  character vector, typically commandArgs(trailingOnly = TRUE)
#' @param flag  e.g. "--rna"
#' @param default returned when the flag is absent
cosmos_get_arg <- function(args, flag, default = NULL) {
    idx <- which(args == flag)
    if (length(idx) == 0) return(default)
    args[idx + 1]
}

#' Directory this script lives in, so stages can be sourced regardless of cwd.
cosmos_script_dir <- function() {
    all_args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", all_args, value = TRUE)
    if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg))))
    getwd()
}

# ---- Logging ---------------------------------------------------------------

cosmos_log <- function(...)        cat(sprintf(...), "\n")
cosmos_log_stage <- function(name) cat("\n===", name, "===\n")

# Null-coalescing helper used across stages.
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

#' Marker used inside stage stubs. Logs a clear warning and returns whatever
#' placeholder the caller supplies, so the full pipeline control-flow still
#' runs while the biology is filled in incrementally.
cosmos_todo <- function(stage, detail = "", placeholder = invisible(NULL)) {
    cat(sprintf("  [STUB] %s not yet implemented", stage))
    if (nzchar(detail)) cat(sprintf(" — %s", detail))
    cat("\n")
    placeholder
}

# ---- IO --------------------------------------------------------------------

#' Read a CSV, tolerating European decimal commas on numeric columns.
#' @param path file path
#' @param sep  column delimiter (",", ";", "\t")
cosmos_read_csv <- function(path, sep = ",") {
    if (is.null(path) || !file.exists(path)) {
        stop(sprintf("Input file not found: %s", path))
    }
    read.csv(path, sep = sep, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Write a data.frame to <outdir>/<name> and log the path.
cosmos_write_csv <- function(df, outdir, name) {
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    path <- file.path(outdir, name)
    write.csv(df, path, row.names = FALSE)
    cosmos_log("  -> %s", path)
    path
}

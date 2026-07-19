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
#' Read a CSV robustly: strip the UTF-8 BOM, auto-detect the delimiter from the
#' header (overriding a wrong `sep` with a warning), and pick the decimal mark
#' that matches (`;`-delimited files are typically European -> comma decimals).
#' @param path file path
#' @param sep  caller's delimiter hint (",", ";", "\t"); used only as a fallback
cosmos_read_csv <- function(path, sep = ",") {
    if (is.null(path) || !file.exists(path)) {
        stop(sprintf("Input file not found: %s", path))
    }

    header <- sub("^﻿", "", readLines(path, n = 1L, warn = FALSE))  # drop BOM
    counts <- c("," = lengths(regmatches(header, gregexpr(",",  header)))[1],
                ";" = lengths(regmatches(header, gregexpr(";",  header)))[1],
                "\t" = lengths(regmatches(header, gregexpr("\t", header)))[1])
    detected <- if (max(counts) > 0) names(which.max(counts)) else sep
    if (detected != sep) {
        cosmos_log("  [read] delimiter '%s' detected (you passed '%s'); using detected",
                   if (detected == "\t") "\\t" else detected,
                   if (sep == "\t") "\\t" else sep)
    }
    # European files (`;`) use comma decimals; comma-delimited files use period.
    dec <- if (detected == ";") "," else "."

    read.csv(path, sep = detected, dec = dec, stringsAsFactors = FALSE,
             check.names = FALSE, fileEncoding = "UTF-8-BOM")
}

#' Reduce a table to a clean (id, score) frame: first column is the feature id;
#' the score column is chosen by preferred name, else the first numeric column.
#' Genuine extra columns (p_value, FDR, site, ...) are ignored by MEANING, and
#' duplicate ids are averaged. Errors clearly when no numeric score exists.
#' @param df    data.frame (first column = id)
#' @param prefer preferred score column names (lower-case), in priority order
cosmos_pick_id_score <- function(df, prefer = c("t_value", "mean_logfc", "logfc",
                                                "score", "stat", "value", "t")) {
    if (ncol(df) < 2) stop("Input needs at least an id column and a score column.")
    ids  <- as.character(df[[1]])
    cand <- df[, -1, drop = FALSE]
    as_num <- lapply(cand, function(x) suppressWarnings(as.numeric(as.character(x))))
    numeric_ok <- vapply(as_num, function(x) any(!is.na(x)), logical(1))
    lc <- tolower(colnames(cand))

    pick <- NA_integer_
    for (p in prefer) { hit <- which(lc == p & numeric_ok); if (length(hit)) { pick <- hit[1]; break } }
    if (is.na(pick)) pick <- which(numeric_ok)[1]
    if (is.na(pick)) stop("No numeric score column found (expected e.g. t_value / logFC / score).")

    ignored <- setdiff(colnames(cand), colnames(cand)[pick])
    if (length(ignored)) {
        cosmos_log("  [read] using '%s' as score; ignoring %d other column(s): %s",
                   colnames(cand)[pick], length(ignored), paste(ignored, collapse = ", "))
    }
    out <- data.frame(id = ids, score = as_num[[pick]], stringsAsFactors = FALSE)
    out <- out[!is.na(out$score), , drop = FALSE]
    if (anyDuplicated(out$id)) {
        out <- aggregate(score ~ id, data = out, FUN = mean)   # collapse duplicate ids
    }
    out
}

#' Write a data.frame to <outdir>/<name> and log the path.
cosmos_write_csv <- function(df, outdir, name) {
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    path <- file.path(outdir, name)
    write.csv(df, path, row.names = FALSE)
    cosmos_log("  -> %s", path)
    path
}

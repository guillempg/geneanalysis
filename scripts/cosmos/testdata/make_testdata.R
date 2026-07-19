#!/usr/bin/env Rscript
# ============================================================================
# scripts/cosmos/testdata/make_testdata.R
# Generate synthetic-but-realistic COSMOS test inputs.
#
# Uses REAL gene symbols drawn from the DoRothEA regulons so the footprint
# stage produces meaningful TF activity, and writes two scenarios:
#
#   Scenario A — "small" (< 15 samples): precomputed patient-vs-control stats
#     * rna_logfc_small.csv    (gene, t_value)
#     * metab_small.csv        (metabolite, score)
#     -> exercises the direct-footprint / CARNIVAL branch.
#
#   Scenario B — "matrix" (>= 15 samples): features x samples matrices
#     * rna_matrix.csv         (gene, S01..S20)
#     * metab_matrix.csv       (metabolite, S01..S20)
#     -> exercises the MOFA / MOON branch.
#
# Run inside the cosmos container:
#   docker run --rm -v "$PWD:/app" -w /app IMAGE \
#       Rscript scripts/cosmos/testdata/make_testdata.R
# ============================================================================

suppressPackageStartupMessages(library(dorothea))
set.seed(42)

outdir <- "scripts/cosmos/testdata"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- Draw ids that exist in BOTH DoRothEA and the cosmosR meta-network -----
# Using ids present in cosmosR::meta_network keeps the CARNIVAL/MOON stages
# connectable (otherwise the ILP/scoring has no nodes to link).
suppressPackageStartupMessages(library(cosmosR))
data(list = "dorothea_hs", package = "dorothea")
data("meta_network", package = "cosmosR")

net_nodes <- unique(c(meta_network$source, meta_network$target))

# genes: DoRothEA high-confidence targets that also appear in the meta-network
hc <- dorothea_hs[dorothea_hs$confidence %in% c("A", "B", "C"), ]
genes <- intersect(unique(hc$target), net_nodes)
genes <- head(genes[order(genes)], 300)            # 300 real, connectable symbols

# metabolites: HMDB ids parsed out of the meta-network's Metab__ nodes
metab_nodes <- grep("^Metab__HMDB", net_nodes, value = TRUE)
metabolites <- unique(sub("_[a-z]$", "", sub("^Metab__", "", metab_nodes)))
metabolites <- head(metabolites[order(metabolites)], 10)

# ---- Scenario A: small / logFC --------------------------------------------
rna_small <- data.frame(
    gene    = genes,
    t_value = round(rnorm(length(genes), 0, 2), 3)
)
write.csv(rna_small, file.path(outdir, "rna_logfc_small.csv"), row.names = FALSE)

metab_small <- data.frame(
    metabolite = metabolites,
    score      = round(rnorm(length(metabolites), 0, 1.5), 3)
)
write.csv(metab_small, file.path(outdir, "metab_small.csv"), row.names = FALSE)

# ---- Scenario B: matrix (20 samples, 2 groups) -----------------------------
n_samples <- 20L
sample_ids <- sprintf("S%02d", seq_len(n_samples))
group <- rep(c("ctrl", "case"), each = n_samples / 2)   # 10 vs 10

make_matrix <- function(features, effect = 1.0) {
    base <- matrix(rnorm(length(features) * n_samples), nrow = length(features))
    # inject a group difference on the first third of the features
    signal_rows <- seq_len(floor(length(features) / 3))
    base[signal_rows, group == "case"] <- base[signal_rows, group == "case"] + effect
    df <- data.frame(features, round(base, 4), check.names = FALSE)
    colnames(df) <- c("feature", sample_ids)
    df
}

rna_mat <- make_matrix(genes, effect = 1.5)
colnames(rna_mat)[1] <- "gene"
write.csv(rna_mat, file.path(outdir, "rna_matrix.csv"), row.names = FALSE)

metab_mat <- make_matrix(metabolites, effect = 1.0)
colnames(metab_mat)[1] <- "metabolite"
write.csv(metab_mat, file.path(outdir, "metab_matrix.csv"), row.names = FALSE)

# ---- Sample metadata (group labels) ---------------------------------------
write.csv(data.frame(sample = sample_ids, group = group),
          file.path(outdir, "sample_metadata.csv"), row.names = FALSE)

cat("Wrote test data to", outdir, ":\n")
cat("  rna_logfc_small.csv :", nrow(rna_small), "genes\n")
cat("  metab_small.csv     :", nrow(metab_small), "metabolites\n")
cat("  rna_matrix.csv      :", nrow(rna_mat), "genes x", n_samples, "samples\n")
cat("  metab_matrix.csv    :", nrow(metab_mat), "metabolites x", n_samples, "samples\n")
cat("  sample_metadata.csv :", n_samples, "samples (10 ctrl / 10 case)\n")

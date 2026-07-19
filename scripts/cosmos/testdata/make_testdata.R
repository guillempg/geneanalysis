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

hc <- dorothea_hs[dorothea_hs$confidence %in% c("A", "B", "C"), ]
connectable_genes <- intersect(unique(hc$target), net_nodes)

# --- Engineered coherence so the small/logFC demo yields a NON-EMPTY --------
# CARNIVAL network. Each TF below has a short path to its paired metabolite in
# meta_network with edge-sign product +1 (found via find_carnival_path.R), so a
# POSITIVE TF activity is consistent with a POSITIVE metabolite measurement.
activating  <- list(TP53 = "HMDB0000082", SP1 = "HMDB0000005")
demo_metabs <- unlist(activating, use.names = FALSE)

# Compute the actual shortest-path nodes TF -> metabolite in the CLEANED network
# and mark them "expressed", so CARNIVAL's remove_unexpressed_nodes pruning does
# not delete the path's intermediate enzymes/complexes.
suppressPackageStartupMessages(library(igraph))
meta_clean <- meta_network_cleanup(meta_network)
g_meta <- graph_from_data_frame(meta_clean[, c("source", "target", "interaction")], directed = TRUE)
path_nodes <- character(0)
for (tf in names(activating)) {
    if (!(tf %in% V(g_meta)$name)) next
    targets <- grep(paste0("^Metab__", activating[[tf]], "_"), V(g_meta)$name, value = TRUE)
    d <- distances(g_meta, tf, targets, mode = "out")
    targets <- targets[is.finite(d[1, ])]
    if (!length(targets)) next
    m <- targets[which.min(distances(g_meta, tf, targets, mode = "out")[1, ])]
    vp <- shortest_paths(g_meta, tf, m, mode = "out")$vpath[[1]]
    path_nodes <- c(path_nodes, names(vp))
}
path_gene_nodes <- setdiff(path_nodes, grep("^Metab__", path_nodes, value = TRUE))

# gene panel = activating TFs' targets + the path intermediates + others
tf_targets <- intersect(unique(hc$target[hc$tf %in% names(activating)]), net_nodes)
genes <- unique(c(path_gene_nodes, head(sort(unique(c(tf_targets, connectable_genes))), 350)))

# metabolite panel = demo metabolites + other connectable ones
metab_nodes <- grep("^Metab__HMDB", net_nodes, value = TRUE)
all_metabs  <- unique(sub("_[a-z]$", "", sub("^Metab__", "", metab_nodes)))
metabolites <- unique(c(demo_metabs, head(sort(all_metabs), 10)))

# ---- Scenario A: small / logFC (engineered coherent) ----------------------
# Noise-free base, then push each activating TF's targets to t = +mor*3 so
# decoupleR's weighted mean (mor*t) gives that TF a strong POSITIVE activity and
# leaves other TFs near zero (so only the engineered TFs seed CARNIVAL).
t_value <- setNames(rep(0, length(genes)), genes)
for (tf in names(activating)) {
    reg <- hc[hc$tf == tf & hc$target %in% genes, c("target", "mor")]
    reg <- reg[!duplicated(reg$target), ]
    t_value[reg$target] <- t_value[reg$target] + 3 * reg$mor
}
rna_small <- data.frame(gene = names(t_value), t_value = round(unname(t_value), 3))
write.csv(rna_small, file.path(outdir, "rna_logfc_small.csv"), row.names = FALSE)

# Only the demo metabolites are measured (POSITIVE, sign-consistent); the rest 0.
mscore <- setNames(rep(0, length(metabolites)), metabolites)
mscore[demo_metabs] <- 2
metab_small <- data.frame(metabolite = names(mscore), score = unname(mscore))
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

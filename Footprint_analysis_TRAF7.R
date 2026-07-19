# ═══════════════════════════════════════════════════════════════════════════
# TRANSCRIPTION FACTOR ACTIVITY ANALYSIS PIPELINE - TRAF7 DATASET
# Using DoRothEA regulons and decoupleR - COMPLETE VERSION
# ═══════════════════════════════════════════════════════════════════════════

# ── 0. LOAD REQUIRED LIBRARIES ───────────────────────────────────────────────
library(dplyr)
library(decoupleR)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)

# ── 0.1 CREATE RESULTS DIRECTORY ──────────────────────────────────────────────
dir.create("results", showWarnings = FALSE)
cat("Results directory created: results/\n\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 1: DATA LOADING AND PREPARATION
# ═══════════════════════════════════════════════════════════════════════════

# ── 1.1 LOAD YOUR TRAF7 RNA-SEQ DATA ─────────────────────────────────────────
# Expected format: gene_symbol, mean_logFC, combined_FDR
rna_data <- read.csv("RNA_LogFC_TRAF7.csv")  # ADJUST PATH IF NEEDED

cat("RNA data dimensions:", dim(rna_data), "\n")
cat("First few rows:\n")
print(head(rna_data))

rna_data <- rna_data %>% filter(!is.na(mean_logFC))
cat("\nAfter filtering NA values:", nrow(rna_data), "genes\n")

# ── 1.2 LOAD DoRothEA REGULONS ───────────────────────────────────────────────
cat("\nLoading DoRothEA regulons...\n")
options(omnipathr.license = "ignore")
options(omnipathr.password = "whatever")

dorothea_hs <- get_dorothea(organism = "human", levels = c("A", "B", "C"))
cat("DoRothEA loaded:", nrow(dorothea_hs), "TF-target interactions\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 2: TF ACTIVITY ESTIMATION
# ═══════════════════════════════════════════════════════════════════════════

cat("\nFormatting expression matrix...\n")
expr_mat <- matrix(
  rna_data$mean_logFC,
  ncol = 1,
  dimnames = list(rna_data$gene_symbol, "TRAF7")
)

cat("\nCalculating TF activities with corr_wmean...\n")
tf_activities_all <- run_wmean(
  mat     = expr_mat,
  net     = dorothea_hs,
  .source = "source",
  .target = "target",
  .mor    = "mor",
  times   = 100,
  minsize = 5
)

tf_results <- tf_activities_all %>%
  filter(statistic == "corr_wmean") %>%
  arrange(desc(abs(score)))

tf_significant <- tf_results %>% filter(p_value < 0.05)
cat("\nTotal TFs:", nrow(tf_results), "| Significant (p<0.05):", nrow(tf_significant), "\n")

cat("\nTop 20 TFs by |score|:\n")
print(tf_results %>% select(source, score, p_value) %>% slice_head(n = 20))

# ═══════════════════════════════════════════════════════════════════════════
# PART 3: SELECT TFs FOR VISUALIZATION
# ═══════════════════════════════════════════════════════════════════════════

tf_candidates <- c("MBD2", "KLF5", "THAP1", "SREBF1", "SREBF2", "MAZ",
                   "EGR1", "E2F4", "NR1H3")

cat("\nSelected TFs:", paste(tf_candidates, collapse = ", "), "\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 4: SELECT TARGET GENES
# ═══════════════════════════════════════════════════════════════════════════

cat("\nSelecting target genes...\n")
top_genes_pool <- dorothea_hs %>%
  filter(source %in% tf_candidates) %>%
  filter(target %in% rna_data$gene_symbol[!is.na(rna_data$mean_logFC)]) %>%
  pull(target) %>% unique()

top_genes <- rna_data %>%
  filter(gene_symbol %in% top_genes_pool, !is.na(mean_logFC)) %>%
  arrange(desc(abs(mean_logFC))) %>%
  slice_head(n = 12) %>%
  pull(gene_symbol)

# Ensure every TF has at least one target
for (tf in tf_candidates) {
  if (!any(dorothea_hs$source == tf & dorothea_hs$target %in% top_genes)) {
    best_target <- dorothea_hs %>%
      filter(source == tf, target %in% rna_data$gene_symbol[!is.na(rna_data$mean_logFC)]) %>%
      left_join(rna_data %>% select(gene_symbol, mean_logFC), by = c("target" = "gene_symbol")) %>%
      arrange(desc(abs(mean_logFC))) %>%
      slice_head(n = 1) %>%
      pull(target)
    if (length(best_target) > 0) top_genes <- c(top_genes, best_target)
  }
}

cat("Final genes:", length(top_genes), "\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 5: BUILD REGULON MATRIX
# ═══════════════════════════════════════════════════════════════════════════

cat("\nBuilding regulon matrix...\n")
n_genes <- length(top_genes)
n_tfs <- length(tf_candidates)

regulon_matrix <- matrix(0, nrow = n_genes, ncol = n_tfs,
                         dimnames = list(top_genes, tf_candidates))

for (i in seq_len(nrow(dorothea_hs))) {
  s <- dorothea_hs$source[i]
  t <- dorothea_hs$target[i]
  if (s %in% tf_candidates && t %in% top_genes) {
    regulon_matrix[t, s] <- as.numeric(dorothea_hs$mor[i])
  }
}

cat("Regulon matrix:", n_genes, "genes ×", n_tfs, "TFs\n")
cat("Non-zero interactions:", sum(regulon_matrix != 0), "\n")

# Extract gene expression and TF activities
expr <- rna_data$mean_logFC[match(top_genes, rna_data$gene_symbol)]
names(expr) <- top_genes
expr_centered <- expr - mean(expr, na.rm = TRUE)

tf_act_df <- tf_results %>% filter(source %in% tf_candidates)
tf_act <- setNames(tf_act_df$score, tf_act_df$source)
tf_act <- tf_act[tf_candidates]

cat("\nTF activities (corr_wmean):\n")
print(round(sort(tf_act, decreasing = TRUE), 3))

# ═══════════════════════════════════════════════════════════════════════════
# PART 6: VISUALIZATION 1 — ANNOTATED HEATMAP
# ═══════════════════════════════════════════════════════════════════════════

cat("\n" %+% strrep("=", 70) %+% "\n")
cat("CREATING HEATMAP VISUALIZATION\n")
cat(strrep("=", 70) %+% "\n\n")

# Color scales
expr_lim <- max(abs(expr_centered), na.rm = TRUE)
col_expr <- colorRamp2(c(-expr_lim, 0, expr_lim), c("#762a83", "white", "#1b7837"))

tf_lim <- max(abs(tf_act), na.rm = TRUE)
col_tf <- colorRamp2(c(-tf_lim, 0, tf_lim), c("#b35806", "white", "#2166ac"))

col_regulon <- colorRamp2(c(0, 0.5, 1), c("white", "#7bccc4", "#0868ac"))

# Annotations
ra <- rowAnnotation(
  `Gene expr` = anno_barplot(expr_centered,
                             gp = gpar(fill = col_expr(expr_centered), col = NA),
                             border = FALSE, axis_param = list(side = "bottom", labels_rot = 0),
                             width = unit(2.5, "cm")),
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)

ta <- HeatmapAnnotation(
  `TF activity` = anno_barplot(tf_act,
                               gp = gpar(fill = col_tf(tf_act), col = NA),
                               border = FALSE, axis_param = list(side = "left", labels_rot = 0),
                               height = unit(2.5, "cm")),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)

# Heatmap
ht <- Heatmap(regulon_matrix,
              col = col_regulon, na_col = "grey90",
              top_annotation = ta, right_annotation = ra,
              column_title = "Footprint-based enrichment analysis",
              column_title_gp = gpar(fontsize = 16, fontface = "bold"),
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10, fontface = "bold"),
              column_names_rot = 45,
              cluster_rows = TRUE, cluster_columns = TRUE,
              clustering_distance_rows = "euclidean",
              clustering_distance_columns = "euclidean",
              show_row_dend = FALSE, show_column_dend = FALSE,
              heatmap_legend_param = list(
                title = "Regulon\nweight",
                title_gp = gpar(fontsize = 10, fontface = "bold"),
                legend_height = unit(4, "cm")),
              rect_gp = gpar(col = "grey85", lwd = 0.5),
              width = unit(n_tfs * 1.1, "cm"),
              height = unit(n_genes * 0.85, "cm")
)

# Save heatmap
pdf("results/tf_activity_heatmap.pdf", width = 10, height = 9)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
     padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()

png("results/tf_activity_heatmap.png", width = 10, height = 9, units = "in", res = 300)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
     padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()

cat("Heatmap saved: results/tf_activity_heatmap.png + .pdf\n\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 7: VISUALIZATION 2 — BIPARTITE GRAPH
# ═══════════════════════════════════════════════════════════════════════════

cat(strrep("=", 70) %+% "\n")
cat("CREATING BIPARTITE GRAPH VISUALIZATION\n")
cat(strrep("=", 70) %+% "\n\n")

g_coords <- data.frame(name = top_genes, x = 0, y = seq(0, -(n_genes - 1), by = -1))
t_coords <- data.frame(name = tf_candidates, x = 1, y = seq(-1, -n_genes, length.out = n_tfs))

pos_edges <- list()
neg_edges <- list()

for (i in seq_len(n_genes)) {
  for (j in seq_len(n_tfs)) {
    val <- regulon_matrix[i, j]
    if (val > 0) {
      pos_edges[[length(pos_edges) + 1]] <- data.frame(
        x = c(0, 1), y = c(g_coords$y[i], t_coords$y[j]),
        group = paste(i, j, sep = "_"))
    } else if (val < 0) {
      neg_edges[[length(neg_edges) + 1]] <- data.frame(
        x = c(0, 1), y = c(g_coords$y[i], t_coords$y[j]),
        group = paste(i, j, "neg", sep = "_"))
    }
  }
}

pos_df <- if (length(pos_edges) > 0) bind_rows(pos_edges) else NULL
neg_df <- if (length(neg_edges) > 0) bind_rows(neg_edges) else NULL

gene_lim <- max(abs(expr), na.rm = TRUE)
tf_lim <- max(abs(tf_act), na.rm = TRUE)

# Note: ggnewscale package needed for bipartite plot
# install.packages("ggnewscale") if not installed
library(ggnewscale)

p <- ggplot() +
  {if (!is.null(neg_df)) 
    geom_line(data = neg_df, aes(x = x, y = y, group = group),
              color = "red", linewidth = 0.8, alpha = 0.75)} +
  {if (!is.null(pos_df)) 
    geom_line(data = pos_df, aes(x = x, y = y, group = group),
              color = "forestgreen", linewidth = 0.8, alpha = 0.75)} +
  geom_point(data = g_coords, aes(x = x, y = y, fill = expr[name]),
             shape = 22, size = 12, stroke = 0.5, color = "gray50") +
  scale_fill_gradientn(colours = c("#f7fcf5", "#74c476", "#00441b"),
                       limits = c(-gene_lim, gene_lim), name = "Gene expr") +
  new_scale_fill() +
  geom_point(data = t_coords, aes(x = x, y = y, fill = tf_act[name]),
             shape = 22, size = 12, stroke = 0.5, color = "gray50") +
  scale_fill_gradientn(colours = c("#3b4cc0", "#7b9ff9", "#f7f7f7", "#f4a582", "#b2182b"),
                       limits = c(-tf_lim, tf_lim), name = "TF activity") +
  geom_text(data = g_coords, aes(x = x - 0.12, y = y, label = name),
            hjust = 1, size = 3.5, color = "black") +
  geom_text(data = t_coords, aes(x = x + 0.12, y = y, label = name),
            hjust = 0, size = 3.5, color = "black") +
  scale_x_continuous(limits = c(-0.5, 1.5)) +
  labs(title = "Footprint-based enrichment analysis") +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
        legend.position = "right")

ggsave("results/tf_activity_bipartite.png", p, width = 7, height = 9, dpi = 300, bg = "white")
ggsave("results/tf_activity_bipartite.pdf", p, width = 7, height = 9, bg = "white")

cat("Bipartite plot saved\n\n")

# ═══════════════════════════════════════════════════════════════════════════
# PART 8: EXPORT RESULTS TABLES
# ═══════════════════════════════════════════════════════════════════════════

write.csv(tf_results %>% select(source, score, p_value), "results/tf_activities_all.csv", row.names = FALSE)
write.csv(tf_significant %>% select(source, score, p_value), "results/tf_activities_significant.csv", row.names = FALSE)
write.csv(as.data.frame(regulon_matrix), "results/regulon_matrix.csv")
write.csv(data.frame(gene = top_genes, logFC = expr, logFC_centered = expr_centered), "results/selected_genes.csv", row.names = FALSE)

cat("\n" %+% strrep("=", 70) %+% "\n")
cat("ANALYSIS COMPLETE!\n")
cat("Files saved: heatmap.png/pdf, bipartite.png/pdf, all CSVs\n")
                           
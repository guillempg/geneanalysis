# ==============================================================================
# TRAF7 Multi-Omics CARNIVAL Analysis
# DoRothEA TFs + Proteomics + Phosphoproteomics
#
# REQUIREMENTS:
#   - CBC solver binary at C:/cbc/cbc.exe
#     (copy from C:/Program Files (x86)/COIN-OR/1.7.4/win32-msvc9/bin/cbc.exe)
#   - R packages: CARNIVAL, dplyr, readr, OmnipathR, igraph, ggraph, ggplot2,
#                 tibble, visNetwork
# ==============================================================================

library(CARNIVAL)
library(dplyr)
library(readr)
library(OmnipathR)
library(igraph)
library(ggraph)
library(ggplot2)
library(tibble)
library(visNetwork)

# ==============================================================================
# 1. LOAD & CLEAN DATA
# ==============================================================================

# Handles semicolon delimiters and comma decimal separators
read_logfc_file <- function(file_path) {
  df <- read.csv(file_path, sep = ";", stringsAsFactors = FALSE)
  numeric_cols <- intersect(c("mean_logFC", "logFC", "p_value"), colnames(df))
  for (col in numeric_cols) {
    df[[col]] <- gsub(",", ".", df[[col]])
    df[[col]] <- as.numeric(df[[col]])
  }
  return(df)
}

phospho_data <- read_logfc_file("Phosphoprotein_LogFC_TRAF7.csv")
protein_data  <- read_logfc_file("Protein_LogFC_TRAF7.csv")

print(paste("✅ Loaded:", nrow(phospho_data), "phosphosites,", nrow(protein_data), "proteins"))

# ==============================================================================
# 2. DOROTHEA TF ACTIVITY
# ==============================================================================

dorothea_sig <- dorothea_tfs %>%
  filter(condition == "TRAF7", p_value < 0.05) %>%
  select(source, score) %>%
  distinct(source, .keep_all = TRUE)

tf_measurements <- dorothea_sig %>%
  mutate(Activity = case_when(
    score >= 2  ~  1,
    score <= -2 ~ -1,
    TRUE        ~  0
  )) %>%
  filter(Activity != 0) %>%
  select(source, Activity) %>%
  rename(tf = source)

print(paste("✅", nrow(tf_measurements), "significant TRAF7 TFs:",
            paste(head(tf_measurements$tf, 5), collapse = ", ")))

# ==============================================================================
# 3. PROTEOMICS & PHOSPHOPROTEOMICS
# ==============================================================================

# Top 20 significant proteins by absolute logFC
sig_proteins <- protein_data %>%
  filter(p_value < 0.05, abs(mean_logFC) > 0.5) %>%
  top_n(20, abs(mean_logFC)) %>%
  mutate(Activity = ifelse(mean_logFC > 0, 1, -1))

# Aggregate phosphosites to gene level, then top 20
sig_phospho_proteins <- phospho_data %>%
  filter(p_value < 0.05, abs(mean_logFC) > 0.5) %>%
  mutate(gene_symbol_clean = gsub(";[STY]-[0-9]+$", "", gene_symbol)) %>%
  group_by(gene_symbol_clean) %>%
  summarise(mean_logFC = mean(mean_logFC), n_sites = n(), .groups = "drop") %>%
  filter(abs(mean_logFC) > 0.5) %>%
  top_n(20, abs(mean_logFC)) %>%
  mutate(Activity = ifelse(mean_logFC > 0, 1, -1))

# ==============================================================================
# 4. MULTI-OMICS INTEGRATION (TF > Protein > Phospho priority)
# ==============================================================================

multiomics <- bind_rows(
  tf_measurements %>% mutate(source = "TF",      weight = 3),
  sig_proteins %>% rename(tf = gene_symbol) %>%
    mutate(source = "Protein",   weight = 2),
  sig_phospho_proteins %>% rename(tf = gene_symbol_clean) %>%
    mutate(source = "Phospho",   weight = 1)
) %>%
  group_by(tf) %>%
  slice_max(weight, n = 1) %>%
  ungroup()

measurements <- multiomics$Activity
names(measurements) <- multiomics$tf

print("🎯 Multi-omics measurements:")
print(table(multiomics$source))

# ==============================================================================
# 5. PRIOR KNOWLEDGE NETWORK (OmniPath — one degree of separation)
# ==============================================================================

pkn <- omnipath_interactions() %>%
  filter(consensus_stimulation + consensus_inhibition > 0) %>%
  transmute(
    source      = source_genesymbol,
    interaction = ifelse(consensus_stimulation == 1, 1, -1),
    target      = target_genesymbol
  )

all_genes <- unique(c(names(measurements), "TRAF7"))

# Step 1: direct edges involving measured genes
direct_edges <- pkn %>%
  filter(source %in% all_genes | target %in% all_genes)

# Step 2: expand to include one-hop linker nodes
expanded_nodes <- unique(c(all_genes, direct_edges$source, direct_edges$target))

# Step 3: keep edges where both nodes are in the expanded set
pkn_filtered <- pkn %>%
  filter(source %in% expanded_nodes & target %in% expanded_nodes)

print(paste("✅ Your genes:", length(all_genes)))
print(paste("✅ Expanded nodes (1 degree):", length(expanded_nodes)))
print(paste("✅ PKN edges:", nrow(pkn_filtered)))

# Filter measurements to nodes present in PKN
pkn_nodes             <- unique(c(pkn_filtered$source, pkn_filtered$target))
measurements_filtered <- measurements[names(measurements) %in% pkn_nodes]

print(paste("✅ Measurements after PKN filtering:", length(measurements_filtered), "nodes"))
print(measurements_filtered)

# ==============================================================================
# 6. CARNIVAL ANALYSIS
# NOTE: CBC solver required — lpSolve is too slow for this network size.
#       Ensure cbc.exe is at C:/cbc/cbc.exe (no spaces in path).
# ==============================================================================

dir.create("TRAF7_Results", showWarnings = FALSE)

opts <- defaultCbcSolveCarnivalOptions()
opts$outputFolder <- "TRAF7_Results"
opts$maxNodes     <- 50
opts$timelimit    <- 120
opts$solverPath   <- "C:/cbc/cbc.exe"

# INVERSE CARNIVAL: What upstream regulators explain the measurements?
inv_results <- runInverseCarnival(
  measurements          = measurements_filtered,
  priorKnowledgeNetwork = pkn_filtered,
  carnivalOptions       = opts
)

# VANILLA CARNIVAL: TRAF7 loss-of-function → downstream signaling
perturbations <- c("TRAF7" = -1)
std_results   <- runVanillaCarnival(
  perturbations         = perturbations,
  measurements          = measurements_filtered,
  priorKnowledgeNetwork = pkn_filtered,
  carnivalOptions       = opts
)

# ==============================================================================
# 7. SAVE RESULTS
# ==============================================================================

saveRDS(
  list(inv = inv_results, std = std_results, measurements = multiomics),
  "TRAF7_Complete_Results.rds"
)

write.table(inv_results$weightedSIF, "TRAF7_network.sif",
            sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(multiomics, "TRAF7_measurements.csv", row.names = FALSE)

cat("\n🎉 TRAF7 ANALYSIS COMPLETE!\n\n")
cat("📊", nrow(multiomics), "multi-omics measurements\n")
cat("🌐", nrow(pkn_filtered), "network edges\n")
cat("📈 Top predicted nodes:\n")
print(head(inv_results$nodesAttributes[order(-abs(inv_results$nodesAttributes$AvgAct)), ], 10))

# Active network summary
sif_active   <- inv_results$weightedSIF %>% filter(Weight != 0)
active_nodes <- inv_results$nodesAttributes %>% filter(AvgAct != 0)
cat("\nActive edges:", nrow(sif_active), "\n")
cat("Active nodes:", nrow(active_nodes), "\n")

cat("\n💾 FILES GENERATED:\n")
cat("• TRAF7_network.sif              ← Network edges (Cytoscape)\n")
cat("• TRAF7_measurements.csv         ← Integrated multi-omics data\n")
cat("• TRAF7_Complete_Results.rds     ← Full R results object\n")
cat("• TRAF7_Results/                 ← Detailed CARNIVAL solver outputs\n")

# ==============================================================================
# 8. STATIC NETWORK PLOT (ggraph)
# ==============================================================================

# Build graph from active edges only
g <- graph_from_data_frame(
  sif_active[, c("Node1", "Node2", "Sign", "Weight")],
  directed = TRUE
)

# Assign node activity
node_activity     <- setNames(inv_results$nodesAttributes$AvgAct,
                              inv_results$nodesAttributes$Node)
V(g)$activity     <- node_activity[V(g)$name]

# Assign data source (for node shape)
V(g)$data_source  <- case_when(
  V(g)$name %in% tf_measurements$tf              ~ "TF",
  V(g)$name %in% sig_proteins$gene_symbol        ~ "Protein",
  V(g)$name %in% sig_phospho_proteins$gene_symbol_clean ~ "Phosphoprotein",
  TRUE                                            ~ "Linker"
)

# Label top 20 most active nodes only
top_nodes <- inv_results$nodesAttributes %>%
  filter(AvgAct != 0) %>%
  arrange(-abs(AvgAct)) %>%
  slice_head(n = 20) %>%
  pull(Node)

p <- ggraph(g, layout = "fr") +
  geom_edge_link(
    aes(color = as.factor(E(g)$Sign)),
    arrow   = arrow(length = unit(3, "mm")),
    end_cap = circle(4, "mm"),
    width   = 0.8
  ) +
  geom_node_point(aes(fill = activity, shape = data_source), size = 7) +
  geom_node_label(
    aes(label = ifelse(name %in% top_nodes, name, "")),
    repel        = TRUE,
    max.overlaps = 50,
    size         = 3,
    label.padding = unit(0.15, "lines")
  ) +
  scale_edge_color_manual(
    values = c("-1" = "#3498DB", "1" = "#E74C3C"),
    labels = c("Inhibition", "Activation"),
    name   = "Interaction"
  ) +
  scale_fill_gradient2(
    low      = "#3498DB", mid = "white", high = "#E74C3C",
    midpoint = 0, name = "Avg Activity"
  ) +
  scale_shape_manual(
    values = c("TF" = 23, "Protein" = 21, "Phosphoprotein" = 24, "Linker" = 22),
    name   = "Data Source"
  ) +
  labs(
    title    = "CARNIVAL Network - TRAF7 (Inverse)",
    subtitle = paste(nrow(sif_active), "active edges |", nrow(active_nodes), "active nodes")
  ) +
  theme_void() +
  guides(
    fill       = guide_colorbar(order = 1),
    shape      = guide_legend(order = 2),
    edge_color = guide_legend(order = 3)
  )

print(p)
ggsave("TRAF7_network_plot.pdf", p, width = 12, height = 10)
cat("• TRAF7_network_plot.pdf         ← Static network plot\n")

# ==============================================================================
# 9. INTERACTIVE NETWORK (visNetwork HTML)
# ==============================================================================

nodes <- data.frame(
  id               = V(g)$name,
  label            = V(g)$name,
  title            = paste0(
    "<b>", V(g)$name, "</b><br>",
    "Avg Activity: ", round(V(g)$activity, 2), "<br>",
    "Data Source: ",  V(g)$data_source
  ),
  value            = abs(V(g)$activity) + 1,
  color.background = ifelse(V(g)$activity > 0,  "#E74C3C",
                            ifelse(V(g)$activity < 0,  "#3498DB", "#95A5A6")),
  color.border     = "black",
  shape            = case_when(
    V(g)$data_source == "TF"             ~ "diamond",
    V(g)$data_source == "Protein"        ~ "circle",
    V(g)$data_source == "Phosphoprotein" ~ "triangle",
    TRUE                                  ~ "square"
  ),
  stringsAsFactors = FALSE
)

edges <- data.frame(
  from             = sif_active$Node1,
  to               = sif_active$Node2,
  color            = ifelse(sif_active$Sign == 1, "#E74C3C", "#3498DB"),
  title            = ifelse(sif_active$Sign == 1, "Activation", "Inhibition"),
  arrows           = "to",
  width            = 1.5,
  stringsAsFactors = FALSE
)

net <- visNetwork(nodes, edges,
                  main   = "CARNIVAL Network - TRAF7",
                  width  = "100%",
                  height = "800px") %>%
  visOptions(
    highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
    nodesIdSelection = TRUE,
    selectedBy       = "data_source"
  ) %>%
  visInteraction(navigationButtons = TRUE, tooltipDelay = 0) %>%
  visPhysics(
    solver        = "forceAtlas2Based",
    stabilization = list(iterations = 200)
  ) %>%
  visLegend(
    addNodes = list(
      list(label = "TF",             shape = "diamond",  color = "#95A5A6"),
      list(label = "Protein",        shape = "circle",   color = "#95A5A6"),
      list(label = "Phosphoprotein", shape = "triangle", color = "#95A5A6"),
      list(label = "Linker",         shape = "square",   color = "#95A5A6"),
      list(label = "Activated",      shape = "circle",   color = "#E74C3C"),
      list(label = "Inhibited",      shape = "circle",   color = "#3498DB")
    ),
    useGroups = FALSE
  )

visSave(net, file = "TRAF7_interactive_network.html")
cat("• TRAF7_interactive_network.html ← Interactive network (browser)\n")
#!/usr/bin/env Rscript
# ==========================================================
# cosmos_runner.R
# Runs a COSMOS analysis with MOFA2 and footprint analysis
#
# Usage:
#   Rscript cosmos_runner.R \
#       --rna       <path_to_RNA_CSV> \
#       --metab     <path_to_metabolite_CSV> \
#       --outdir    <output_directory> \
#       [--direction <signaling_to_metabolism | metabolism_to_signaling>] \
#       [--max_nodes <integer, default 50>] \
#       [--solver    <lpSolve, default lpSolve>]
#
# Input file formats:
#   RNA CSV:        Two columns – "gene" and "t_value" (or any numeric score)
#   Metabolite CSV: Two columns – "metabolite" and "score"
#
# Outputs are written as CSV files into --outdir.
# ============================================================

suppressPackageStartupMessages({
    library(cosmosR)
    library(dorothea)
    library(progeny)
    library(MOFA2)
    library(decoupleR)
    library(dorothea_hs)  # Assuming DoRothEA human database
    library(OmnipathR)
    library(LIANA)
    library(ComplexHeatmap)
    library(ggplot2)
})

# ---- Parse command-line arguments --------------------------
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
    idx <- which(args == flag)
    if (length(idx) == 0) return(default)
    return(args[idx + 1])
}

rna_path   <- get_arg("--rna")
metab_path <- get_arg("--metab")
outdir     <- get_arg("--outdir", "data/cosmos_output")
direction  <- get_arg("--direction", "signaling_to_metabolism")
max_nodes  <- as.integer(get_arg("--max_nodes", "50"))
solver     <- get_arg("--solver", "lpSolve")
csv_sep    <- get_arg("--sep", ","")

# ---- Validate inputs --------------------------------------
if (is.null(rna_path) || is.null(metab_path)) {
    stop("Both --rna and --metab arguments are required.")
}
if (!file.exists(rna_path))   stop(paste("RNA file not found:", rna_path))
if (!file.exists(metab_path)) stop(paste("Metabolite file not found:", metab_path))

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat("=== COSMOS Runner with Footprint Analysis ===\n")
cat("RNA file       :", rna_path, "\n")
cat("Metabolite file:", metab_path, "\n")
cat("Direction      :", direction, "\n")
cat("Output dir     :", outdir, "\n")
cat("Max nodes      :", max_nodes, "\n")
cat("Solver         :", solver, "\n")
cat("CSV separator  :", csv_sep, "\n")
cat("=====================\n\n")

# ---- Load data --------------------------------------------
cat("Loading RNA data...\n")
rna_df <- read.csv(rna_path, stringsAsFactors = FALSE, sep = csv_sep)
# Expect columns: gene, t_value
sig_input <- setNames(rna_df[[2]], rna_df[[1]])

cat("Loading metabolite data...\n")
metab_df <- read.csv(metab_path, stringsAsFactors = FALSE, sep = csv_sep)
# Expect columns: metabolite, score
metab_input <- setNames(metab_df[[2]], metab_df[[1]])

# ---- Estimate TF and pathway activities --------------------
cat("Estimating TF activities (dorothea)...\n")
tf_activities <- cosmosR::estimate_TF_activities(
    sig_input
)

cat("Estimating pathway activities (progeny)...\n")
pathway_activities <- cosmosR::estimate_pathway_activities(
    sig_input
)

# ---- Run COSMOS -------------------------------------------
cat("Running COSMOS (", direction, ")...\n")

tryCatch({
    if (direction == "signaling_to_metabolism") {
        cosmos_result <- cosmosR::run_COSMOS_signaling_to_metabolism(
            data = list(
                signaling      = sig_input,
                metabolomic    = metab_input,
                tf_activities  = tf_activities,
                pathway_scores = pathway_activities
            ),
            max_nodes = max_nodes,
            solver    = solver
        )
    } else {
        cosmos_result <- cosmosR::run_COSMOS_metabolism_to_signaling(
            data = list(
                signaling      = sig_input,
                metabolomic    = metab_input,
                tf_activities  = tf_activities,
                pathway_scores = pathway_activities
            ),
            max_nodes = max_nodes,
            solver    = solver
        )
    }

    # ---- Write outputs ----------------------------------------
    cat("Writing results...\n")

    # Network edges
    if (!is.null(cosmos_result$network)) {
        edges_file <- file.path(outdir, "cosmos_network_edges.csv")
        write.csv(cosmos_result$network, edges_file, row.names = FALSE)
        cat("  -> ", edges_file, "\n")
    }

    # Node activities
    if (!is.null(cosmos_result$node_activities)) {
        nodes_file <- file.path(outdir, "cosmos_node_activities.csv")
        write.csv(cosmos_result$node_activities, nodes_file, row.names = FALSE)
        cat("  -> ", nodes_file, "\n")
    }

    # Full result as RDS (for advanced R users)
    rds_file <- file.path(outdir, "cosmos_result.rds")
    saveRDS(cosmos_result, rds_file)
    cat("  -> ", rds_file, "\n")

    # ---- Multi-omics Factor Analysis (MOFA2) ---------------
    if (nrow(rna_df) >= 15) {
        cat("\n=== Multi-omics Factor Analysis with MOFA2 ===\n")
        
        # Prepare MOFA2 input
        # Get unique genes from both datasets
        rna_genes <- colnames(rna_df)[-1]  # Exclude 'gene' column
        metab_metabolites <- colnames(metab_df)[-1]  # Exclude 'metabolite' column
        
        # Combine genes and metabolites for MOFA
        common_features <- intersect(rna_genes, metab_metabolites)
        if (length(common_features) < 3) {
            cat("Warning: Insufficient common features for MOFA2. Proceeding with footprint analysis only.\n")
        } else {
            # Create MOFA input matrix
            mofa_data <- list(
                rna = setNames(rna_df[[2]], rna_genes),
                metabolite = setNames(metab_df[[2]], metab_metabolites)
            )
            
            # Create MOFA model
            tryCatch({
                # Save data for MOFA2
                temp_dir <- tempfile()
                dir.create(temp_dir)
                
                # Save as separate files
                write.csv(rna_df, file.path(temp_dir, "rna_data.csv"), row.names = FALSE)
                write.csv(metab_df, file.path(temp_dir, "metab_data.csv"), row.names = FALSE)
                
                # Create MOFA model
                cat("Training MOFA2 model...\n")
                mofa_model <- create_mofa(
                    targets = list(
                        "rna" = file.path(temp_dir, "rna_data.csv"),
                        "metabolite" = file.path(temp_dir, "metab_data.csv")
                    ),
                    factors = 3,  # Number of factors to extract
                    verbose = TRUE
                )
                
                # Extract factors
                factors <- get_factors(mofa_model)
                mofa_factors_file <- file.path(outdir, "mofa_factors.csv")
                write.csv(factors$views$rnas, mofa_factors_file, row.names = FALSE)
                cat("  -> ", mofa_factors_file, "\n")
                
                # Use MOFA factors as input for footprint analysis
                footprint_input <- factors$views$rnas
                
                cat("Running footprint analysis with MOFA factors...\n")
                
                # Run footprint analysis
                tf_activities_mofa <- run_wmean(
                    mat = footprint_input,
                    net = dorothea_hs,
                    .source = "source",
                    .target = "target",
                    .mor = "mor",
                    times = 100,
                    minsize = 5
                )
                
                # Save TF activities from MOFA
                mofa_tfs_file <- file.path(outdir, "mofa_tfs_activities.csv")
                write.csv(tf_activities_mofa, mofa_tfs_file, row.names = FALSE)
                cat("  -> ", mofa_tfs_file, "\n")
                
                # Plot footprint bipartite graph
                plot_footprint_bipartite(tf_activities_mofa, outdir, "mofa")
                
                # Plot heatmap
                plot_footprint_heatmap(tf_activities_mofa, outdir, "mofa")
                
                cat("=== MOFA2 analysis completed successfully ===\n")
                
            }, error = function(e) {
                cat("Warning: MOFA2 failed. Proceeding with footprint analysis only.\n")
                cat(conditionMessage(e), "\n")
            })
        }
    } else {
        cat("\n=== Running footprint analysis directly (n < 15 samples) ===\n")
    }
    
    # ---- Run footprint analysis (always) -------------------
    cat("\n=== Running footprint analysis ===\n")
    
    # Select specific TFs for visualization
    tf_list <- c("MBD2", "KLF5", "THAP1", "SREBF1", "SREBF2", "MAZ", "EGR1", "E2F4", "NR1H3")
    
    # Filter TF activities for selected TFs
    tf_activities_filtered <- tf_activities[tf_activities$tf %in% tf_list, ]
    
    # Create regulon matrix for footprint analysis
    footprint_file <- file.path(outdir, "footprint_activities.csv")
    write.csv(tf_activities_filtered, footprint_file, row.names = FALSE)
    cat("  -> ", footprint_file, "\n")
    
    # Plot footprint bipartite graph
    plot_footprint_bipartite(tf_activities_filtered, outdir, "cosmos")
    
    # Plot heatmap
    plot_footprint_heatmap(tf_activities_filtered, outdir, "cosmos")
    
    cat("\n=== COSMOS and footprint analysis completed successfully ===\n")

}, error = function(e) {
    cat("\n=== ERROR during COSMOS or footprint analysis ===\n")
    cat(conditionMessage(e), "\n")
    quit(status = 1)
})

# ---- Helper functions ---------------------------------------
plot_footprint_bipartite <- function(tf_activities, outdir, prefix) {
    cat("  Plotting footprint bipartite graph...\n")
    
    # Create a simplified bipartite graph
    tf_list <- tf_activities$tf
    target_list <- unique(tf_activities$target)
    
    # For each TF, find the top targets
    plot_data <- data.frame()
    
    for (tf in tf_list) {
        tf_data <- tf_activities[tf_activities$tf == tf, ]
        top_targets <- head(tf_data[order(abs(tf_data$Zscore), decreasing = TRUE), ], 3)
        
        for (i in 1:nrow(top_targets)) {
            plot_data <- rbind(plot_data, data.frame(
                TF = top_targets$target[i],
                Target = tf,
                Zscore = top_targets$Zscore[i],
                Activity = top_activities
            ))
        }
    }
    
    # Save plot data
    plot_data_file <- file.path(outdir, paste0(prefix, "_footprint_graph_data.csv"))
    write.csv(plot_data, plot_data_file, row.names = FALSE)
    
    # Create plot using ggplot2
    p <- ggplot(plot_data, aes(x = TF, y = Target, fill = Zscore)) +
        geom_tile() +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
        theme_minimal() +
        labs(title = paste(prefix, "Footprint Activity"),
             x = "Target Genes",
             y = "Transcription Factors") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(outdir, paste0(prefix, "_footprint_graph.png")), p, width = 12, height = 8)
    
    cat("  -> ", file.path(outdir, paste0(prefix, "_footprint_graph.png")), "\n")
}

plot_footprint_heatmap <- function(tf_activities, outdir, prefix) {
    cat("  Plotting footprint heatmap...\n")
    
    # Select top TFs and targets
    top_tfs <- head(tf_activities$tf, 10)
    top_targets <- head(tf_activities$target, 20)
    
    # Create matrix for heatmap
    matrix_data <- matrix(NA, nrow = length(top_tfs), ncol = length(top_targets))
    rownames(matrix_data) <- top_tfs
    colnames(matrix_data) <- top_targets
    
    for (i in 1:nrow(tf_activities)) {
        if (tf_activities$tf[i] %in% top_tfs && tf_activities$target[i] %in% top_targets) {
            matrix_data[tf_activities$tf[i], tf_activities$target[i]] <- tf_activities$Zscore[i]
        }
    }
    
    # Create heatmap
    p <- Heatmap(
        matrix_data,
        name = "Activity",
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 10),
        column_names_gp = grid::gpar(fontsize = 8),
        heatmap_legend_param = list(title = "Activity", 
                                    labels = c("Low", "High")),
        border = TRUE
    )
    
    pdf(file.path(outdir, paste0(prefix, "_footprint_heatmap.pdf")))
    draw(p)
    dev.off()
    
    cat("  -> ", file.path(outdir, paste0(prefix, "_footprint_heatmap.pdf")), "\n")
}
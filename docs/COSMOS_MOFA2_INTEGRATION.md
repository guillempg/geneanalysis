<arg_value># COSMOS MOFA2 Integration Guide

## Overview

This guide explains the enhanced COSMOS analysis system that now includes **MOFA2 (Multi-Omics Factor Analysis)** and **footprint analysis** alongside the traditional COSMOS approach.

## What's New

### 1. Multi-Omics Factor Analysis (MOFA2)
- Automatically extracts latent factors from RNA and metabolite data
- Provides a unified view of multi-omics patterns
- Generates factor scores and explains biological variance
- Creates MOFA2 models with tunable number of factors

### 2. Enhanced Footprint Analysis
- **Traditional approach**: Uses raw RNA data with DoRothEA TF-target networks
- **MOFA-enhanced approach**: Uses MOFA-derived factors to estimate TF activities
- Creates bipartite graph visualizations showing TF-target relationships
- Generates heatmaps of footprint activities
- Visualizes activity scores (positive = activation, negative = repression)

### 3. Backward Compatibility
- Original COSMOS R script is preserved as `cosmos_runner_new.R`
- UI remains unchanged - same input/output structure
- New R script is called via a Python wrapper script
- Maintains all existing features while adding new ones

## File Structure

```
scripts/
├── cosmos_runner.R           # Original COSMOS script (unchanged)
├── cosmos_runner_new.R       # NEW: Enhanced COSMOS with MOFA2 and footprint
└── cosmos_runner.py          # NEW: Python wrapper for compatibility
```

## Analysis Pipeline

### Step 1: Input Data
- **RNA data**: Gene expression values with columns `gene, t_value`
- **Metabolite data**: Metabolite concentrations with columns `metabolite, score`
- **CSV separator**: Configurable (default: comma)

### Step 2: COSMOS Analysis
1. **TF Activity Estimation**: Uses DoRothEA network to infer TF activities
2. **Pathway Activity Estimation**: Uses PROGENy network for pathway scores
3. **COSMOS Network Construction**: Builds regulatory network with:
   - Signaling pathways
   - Metabolomic inputs
   - TF activities
   - Pathway scores

### Step 3: MOFA2 Analysis (if sample count >= 15)
1. **Data Preparation**: Creates MOFA input matrices for RNA and metabolite data
2. **Factor Extraction**: Trains MOFA model to identify latent factors
3. **Factor Scores**: Extracts per-sample factor scores for each omic
4. **MOFA-Enhanced Footprint**: Uses factors to estimate TF activities

### Step 4: Footprint Analysis
1. **Traditional Footprint**: Direct TF activity from RNA data
2. **MOFA Footprint**: TF activity from MOFA factors
3. **Visualization**: Creates bipartite graphs and heatmaps

## Output Files

### COSMOS Results
- `cosmos_network_edges.csv`: Network edges with confidence scores
- `cosmos_node_activities.csv`: Node activities (TFs, metabolites, pathways)
- `cosmos_result.rds`: Full R object for advanced analysis

### MOFA2 Results
- `mofa_factors.csv`: Factor scores for RNA data
- `mofa_tfs_activities.csv`: TF activities estimated from MOFA factors

### Footprint Results
- `cosmos_footprint_graph_data.csv`: Graph data for bipartite visualization
- `cosmos_footprint_graph.png`: Bipartite graph plot
- `cosmos_footprint_heatmap.pdf`: Heatmap of TF activities
- `mofa_footprint_graph_data.csv`: Graph data for MOFA footprint
- `mofa_footprint_graph.png`: Bipartite graph for MOFA footprint
- `mofa_footprint_heatmap.pdf`: Heatmap for MOFA footprint

## Using the Enhanced System

### Option 1: Through UI (Recommended)
The Streamlit UI automatically uses the enhanced system:
1. Upload RNA and metabolite data
2. Choose direction (signaling-to-metabolism or vice versa)
3. Set parameters (max nodes, solver)
4. Run analysis
5. View all results in tabs

### Option 2: Direct R Script Usage
```bash
# Run COSMOS with MOFA2 and footprint analysis
Rscript scripts/cosmos_runner_new.R \
  --rna data/rna.csv \
  --metab data/metabolites.csv \
  --outdir results/ \
  --direction signaling_to_metabolism \
  --max_nodes 50 \
  --solver lpSolve \
  --sep ","
```

### Option 3: Python Wrapper
```bash
# Uses Python wrapper for compatibility
python scripts/cosmos_runner.py \
  data/rna.csv \
  data/metabolites.csv \
  results/ \
  signaling_to_metabolism \
  50 \
  lpSolve \
  ","
```

## Interpreting Results

### COSMOS Network
- **Nodes**: TFs, metabolites, pathways
- **Edges**: Regulatory relationships with confidence scores
- **Activity Scores**: Magnitude of regulation (positive = activation, negative = repression)

### MOFA Factors
- **Factor 1**: Primary source of variance (e.g., inflammation)
- **Factor 2**: Secondary source (e.g., metabolism)
- **Factor 3**: Tertiary source (e.g., cell cycle)
- **Factor Loadings**: How much each feature contributes to each factor

### Footprint Analysis
- **TF Activity**: Z-score of TF's influence on target genes
- **Bipartite Graph**: Shows top targets for each TF
- **Heatmap**: Color-coded activity matrix
  - Red: High activation
  - Blue: Repression
  - White: Neutral

## Comparison: Traditional vs MOFA-Enhanced

| Aspect | Traditional | MOFA-Enhanced |
|--------|-------------|---------------|
| Input | Raw RNA data | MOFA-derived factors |
| Robustness | Sensitive to noise | More stable |
| Biological insight | TF-centric | Multi-omics context |
| Sample requirement | No minimum | ≥15 samples |
| Visualization | Basic footprint | Enhanced footprint + factors |

## Troubleshooting

### MOFA2 Fails
- **Error**: "Insufficient common features for MOFA2"
- **Solution**: Reduce sample count or use traditional footprint analysis

### Low MOFA Quality
- **Error**: Low explained variance
- **Solution**: Check data normalization, ensure sufficient features

### Solver Issues
- **Error**: "lpSolve not found"
- **Solution**: Install lpSolve: `install.packages(\"lpSolve\")`

### Missing Packages
- **Error**: Package not found
- **Solution**: Install required packages:
```r
install.packages(c("cosmosR", "dorothea", "progeny", "MOFA2", "Seurat", "ComplexHeatmap", "ggplot2"))
```

## Best Practices

1. **Data Quality**: Normalize RNA and metabolite data before analysis
2. **Sample Size**: ≥15 samples recommended for MOFA2
3. **TF Selection**: Use biologically relevant TFs (e.g., MBD2, KLF5, EGR1)
4. **Visualization**: Examine both bipartite graphs and heatmaps
5. **Interpretation**: Combine COSMOS network with MOFA factors for comprehensive insights

## References

- COSMOS R package: https://github.com/cosmos-genomics/cosmosR
- MOFA2: https://github.com/gregorylab/MOFA2
- DoRothEA: https://github.com/saezlab/DoRothEA
- PROGENy: https://github.com/saezlab/PROGENy

## Contact & Support

For issues or questions, please refer to the main documentation or contact the development team."
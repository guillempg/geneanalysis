# GeneAnalysis — User Guide

This guide explains how to use the three pages of the GeneAnalysis app:
**GEN Explorer**, **GEN Boxplots**, and **COSMOS**. You switch between them with
the **Pàgines** radio at the top of the sidebar.

---

## Input file format (GEN Explorer & GEN Boxplots)

Both GEN Explorer and GEN Boxplots read **Excel `.xlsx` files with one or more
tabs (sheets)** from the app's `data/` folder. A few rules matter:

1. **Format: `.xlsx` with multiple tabs.** Only Excel `.xlsx` files are
   accepted — CSV and every other format are ignored by the file selectors.
   Each tab is treated as one **dataset**.

2. **No two tabs may share the same name** (this matters especially when GEN
   Boxplots loads *more than one* `.xlsx`). When the app aggregates the data it
   **prefixes every column with its tab name** (e.g. a `mean_logFCs` column in
   the `iAs` tab becomes `iAs_mean_logFCs`). If two tabs had the same name their
   columns would collide and one would overwrite the other.

3. **Each tab must have a column named exactly `Gene`.** The gene identifiers in
   that column are **case-sensitive**: `TRAF7`, `traf7`, and `Traf7` are treated
   as three *different* genes — they are never merged, and each appears
   separately in the gene selectors.

---

## GEN Explorer

GEN Explorer merges **all tabs of a single `.xlsx`** (outer-joined on `Gene`)
into one wide, filterable table.

### Choosing the input file

At the top of the sidebar, pick **one** `.xlsx` file:

![File selector](usage_assets/exp_file_selector.png)

### Choosing which datasets (tabs) to show

In the main area, **Selecciona datasets a mostrar** controls which tabs'
columns are displayed in the table:

![Datasets to show](usage_assets/exp_dataset_show.png)

### The filters

The sidebar's **Configuració de filtres** section holds the filters:

![Explorer filters](usage_assets/exp_filters.png)

- **Selecciona un o varis Gens** — restrict the table to the chosen gene
  symbols (case-sensitive). Leave empty to keep all genes.
- **Umbral p-valor** — keeps rows whose selected *p-value* column(s) are **below**
  this threshold.
- **Umbral FDR** — keeps rows whose selected *FDR* column(s) are **below** this
  threshold.
- **Umbral logFC** — keeps rows whose selected *logFC* column(s) have an
  **absolute value ≥** this threshold.

> **Important:** the three thresholds only take effect on the specific columns
> you enable per dataset (see *Configuració per dataset* below). Until you pick
> those columns, changing the thresholds has no visible effect.

### Does changing a filter really update the data?

Yes. Because the table only shows the **first ~200 rows**, tightening a filter
may not visibly change the top of the table — so the real indicator is the
**"Gens que compleixen"** counter above the table (and the **Download CSV**
button, which always reflects the *complete* filtered set).

Before applying any column filter, all genes pass:

![Count before filtering](usage_assets/exp_count_before.png)

After enabling one p-value column (see below) the counter drops immediately —
here from **18 896** to **1 915** — confirming the filter is applied even though
only 200 rows are displayed:

![Count after filtering](usage_assets/exp_count_after.png)

### Configuració per dataset

Each tab gets its own expander, **Configuració de &lt;tab&gt;**, in the sidebar.
This is where you tell the app *which* columns the global thresholds act on, and
apply per-dataset tag filters:

![Per-dataset configuration](usage_assets/exp_dataset_config.png)

- **Selecciona columnes pvalue/FDR de &lt;tab&gt;** — choose which of that tab's
  metric columns (those whose name contains `pvalue`, `fdr`, or `logfc`) the
  **Umbral p-valor / FDR / logFC** thresholds should filter on. This is the step
  that "arms" the thresholds.
- **Filtra per &lt;tab&gt;_genes_tag** (or `..._expr_pval_Patient_Ctrl` for the
  `ProteiNs` tab) — keep only rows whose categorical tag is one you select
  (e.g. `NOT_DEG` / `POSSIBLE_DEG` / `PREVALENT_DEG`, or `up` / `down`).

---

## GEN Boxplots

GEN Boxplots draws boxplots of a gene's expression, comparing conditions
**C** (control) and **P** (patient), per dataset.

### How datasets are aggregated

GEN Boxplots can load **several `.xlsx` files at once**. Every tab in every
selected file becomes a **dataset**, and — as in GEN Explorer — its columns are
**prefixed with the tab name**. For this reason **no two tabs (across all the
selected files) should share the same name**, or they would collide.

### Choosing input files

The sidebar shows a checkbox per `.xlsx` in `data/` — tick one or more
(selection order does not matter):

![Boxplots file selector](usage_assets/box_file_selector.png)

### Selecting genes and datasets

![Gene and dataset selectors](usage_assets/box_select_gene_dataset.png)

- **Selecciona gens** — one or more gene symbols (case-sensitive) to plot.
- **Selecciona datasets** — which tabs to include (all selected by default).

### The three display toggles

**Force Y-axis to include 0** — forces every plot's Y-axis to start at zero, so
bar heights are comparable to the origin:

![Force Y to include 0](usage_assets/box_toggle_force0.png)

**Every plot is set to highest Y value of all plots for that gene** — within a
gene, all its per-dataset plots share the *same* Y-axis maximum (the highest
value found among that gene's plots), making them directly comparable:

![Unify Y max per gene](usage_assets/box_toggle_unify.png)

**Every dataset of a gene in the same plot** — instead of a grid of separate
plots, draw **one plot per gene** containing all its datasets, each dataset as a
same-coloured C/P pair:

![Combine datasets per gene](usage_assets/box_toggle_combine.png)

### Accessible colour palette & colour pickers

Choose a **colour-vision-deficiency-safe palette** (Okabe–Ito, Paul Tol, IBM,
or the classic blue/green). The palette seeds the per-gene colour pickers, which
you can override individually — C and P per gene in the normal view, or one
colour per dataset in the combined view:

![Palette and colour pickers](usage_assets/box_palette_pickers.png)

### Example plots

A normal per-dataset plot (C vs P for one dataset of one gene):

![Normal boxplot](usage_assets/box_plot_normal.png)

The combined view (all datasets of a gene in one plot, one colour per dataset):

![Combined boxplot](usage_assets/box_plot_combined.png)

---

## COSMOS

The COSMOS page runs the **COSMOS-R** multi-omic workflow: footprint analysis →
(optional) MOFA → network integration (MOON or CARNIVAL) → plots.

> Unlike GEN Explorer / GEN Boxplots (which read `.xlsx`), COSMOS reads its input
> tables as **CSV files** chosen from dropdowns.

### Inputs

Pick how your data is provided and select the input CSVs:

![COSMOS inputs](usage_assets/cosmos_inputs.png)

- **Input mode** — *Precomputed stats (< 15 samples)* runs a direct footprint
  then CARNIVAL; *Sample matrices (≥ 15 → MOFA)* runs MOFA factor analysis then
  MOON.
- **RNA / Metabolite / Proteomics / Phosphoproteomics CSV** — the input tables
  (RNA and Metabolite are required; the other two are optional).

### Parameters

![COSMOS parameters](usage_assets/cosmos_params.png)

Analysis direction, ILP solver (`cbc` is faster than `lpSolve`), network depth,
MOFA factor count (matrix mode), an optional ligand-receptor footprint, the
output sub-folder, and the CSV separator.

### Running

Press **🚀 Run COSMOS**. Outputs (TF activities, footprint plots, optional MOFA
factors, the integrated network as tables + PNG + interactive HTML) are written
to the chosen output sub-folder and shown on the page.

![COSMOS page](usage_assets/cosmos_main.png)

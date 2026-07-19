import os
import glob
import subprocess

import streamlit as st
import pandas as pd
import streamlit.components.v1 as components

DATA_DIR = "data"
R_SCRIPT = "scripts/cosmos_runner.R"


def _list_csv_files(directory: str):
    """Return basenames of CSV files in the given directory."""
    pattern = os.path.join(directory, "*.csv")
    return sorted([os.path.basename(f) for f in glob.glob(pattern)])


def _select(label, files, *, optional=False, index=0, help=None):
    """A CSV selectbox; when optional, prepends a '(none)' choice."""
    choices = (["(none)"] + files) if optional else files
    idx = 0 if optional else min(index, len(files) - 1)
    chosen = st.sidebar.selectbox(label, choices, index=idx, help=help)
    return None if chosen == "(none)" else chosen


def _show_table_with_download(path, title, filename):
    if os.path.isfile(path):
        st.markdown(f"#### {title}")
        df = pd.read_csv(path)
        st.dataframe(df, use_container_width=True)
        st.download_button(f"⬇️ Download {filename}", data=df.to_csv(index=False),
                           file_name=filename, mime="text/csv")
        return True
    return False


def _show_image(path, caption):
    if os.path.isfile(path):
        st.image(path, caption=caption, use_container_width=True)
        return True
    return False


def main():
    st.title("🔬 COSMOS Analysis")
    st.markdown(
        """
        Run the **COSMOS-R** multi-omics workflow
        ([COSMOS](https://github.com/saezlab/cosmosR)): footprint analysis →
        (optional MOFA) → network integration (MOON or CARNIVAL) → plots.

        Place your input CSV files in the mounted **data/** folder.
        """
    )

    available_csvs = _list_csv_files(DATA_DIR)
    if not available_csvs:
        st.warning("No CSV files found in the `data/` folder.")
        st.info(
            "COSMOS accepts two input styles:\n\n"
            "**A. Precomputed stats (< 15 samples)** — one comparison per file:\n"
            "- RNA: columns `gene, t_value`\n"
            "- Metabolite: columns `metabolite, score` (metabolite = HMDB id)\n\n"
            "**B. Sample matrices (≥ 15 samples → MOFA)** — features × samples:\n"
            "- RNA: `gene, S01, S02, …`\n"
            "- Metabolite: `metabolite, S01, S02, …`\n\n"
            "Place the files in the folder mounted at `data/` and refresh."
        )
        return

    # ------------------------------------------------------------------
    # Sidebar — input configuration
    # ------------------------------------------------------------------
    st.sidebar.header("COSMOS – Input mode")
    mode_label = st.sidebar.radio(
        "How is your data provided?",
        ["Precomputed stats (< 15 samples)", "Sample matrices (≥ 15 → MOFA)"],
        index=0,
        help=(
            "Precomputed stats → direct footprint → CARNIVAL.  \n"
            "Sample matrices → MOFA factor analysis → footprint → MOON."
        ),
    )
    mode = "logfc" if mode_label.startswith("Precomputed") else "matrix"

    st.sidebar.header("COSMOS – Inputs")
    rna_file = _select("RNA / transcriptomics CSV", available_csvs,
                       help="gene + t_value (stats mode) or gene + sample columns (matrix mode).")
    metab_file = _select("Metabolite CSV", available_csvs, index=min(1, len(available_csvs) - 1),
                         help="metabolite (HMDB id) + score / sample columns.")
    prot_file = _select("Proteomics CSV (optional)", available_csvs, optional=True,
                        help="Used by CARNIVAL / MOON network integration.")
    phospho_file = _select("Phosphoproteomics CSV (optional)", available_csvs, optional=True,
                           help="Used for kinase/phosphatase footprint (when available).")

    st.sidebar.header("COSMOS – Parameters")
    direction = st.sidebar.radio(
        "Analysis direction",
        ["signaling_to_metabolism", "metabolism_to_signaling"],
        index=0,
    )
    solver = st.sidebar.selectbox(
        "ILP solver (CARNIVAL)", ["cbc", "lpSolve"], index=0,
        help="cbc (bundled) is much faster than lpSolve for real networks.",
    )
    max_depth = st.sidebar.number_input("Max network depth", 2, 12, 6, 1,
                                        help="Search depth for pruning / network integration.")
    n_factors = None
    if mode == "matrix":
        n_factors = st.sidebar.number_input("MOFA factors", 2, 30, 10, 1)
    ligand_receptor = st.sidebar.checkbox("Ligand-receptor footprint (LIANA)", value=False,
                                          help="Requires the liana package in the image.")
    output_subdir = st.sidebar.text_input("Output sub-folder (inside data/)", value="cosmos_output")
    csv_sep_label = st.sidebar.selectbox("CSV separator", [",", ";", "\\t"], index=0)
    actual_sep = "\t" if csv_sep_label == "\\t" else csv_sep_label

    # ------------------------------------------------------------------
    # Previews
    # ------------------------------------------------------------------
    if rna_file and metab_file:
        col1, col2 = st.columns(2)
        for col, f, name in ((col1, rna_file, "RNA"), (col2, metab_file, "Metabolite")):
            with col:
                st.subheader(f"{name} file preview")
                try:
                    df = pd.read_csv(os.path.join(DATA_DIR, f), sep=actual_sep)
                    st.dataframe(df.head(15), use_container_width=True)
                except Exception as exc:  # noqa: BLE001
                    st.error(f"Could not read {name} file: {exc}")

    # ------------------------------------------------------------------
    # Run
    # ------------------------------------------------------------------
    st.markdown("---")
    if not (rna_file and metab_file):
        st.info("Select at least an RNA and a Metabolite CSV to run.")
        return

    if st.button("🚀 Run COSMOS", type="primary"):
        outdir = os.path.join(DATA_DIR, output_subdir)
        cmd = [
            "Rscript", R_SCRIPT,
            "--rna", os.path.join(DATA_DIR, rna_file),
            "--metab", os.path.join(DATA_DIR, metab_file),
            "--mode", mode,
            "--direction", direction,
            "--outdir", outdir,
            "--max_depth", str(max_depth),
            "--solver", solver,
            "--sep", actual_sep,
        ]
        if prot_file:
            cmd += ["--prot", os.path.join(DATA_DIR, prot_file)]
        if phospho_file:
            cmd += ["--phospho", os.path.join(DATA_DIR, phospho_file)]
        if mode == "matrix":
            cmd += ["--n_factors", str(int(n_factors))]
        if ligand_receptor:
            cmd += ["--ligand_receptor"]

        with st.status("Running COSMOS analysis…", expanded=True) as status:
            st.code(" ".join(cmd), language="bash")
            process = subprocess.run(cmd, capture_output=True, text=True, cwd=os.getcwd())
            if process.stdout:
                st.text(process.stdout)
            if process.stderr:
                st.text(process.stderr)
            if process.returncode == 0:
                status.update(label="✅ COSMOS finished successfully!", state="complete")
            else:
                status.update(label="❌ COSMOS encountered an error", state="error")
                st.error("The R script returned a non-zero exit code. Check the log above.")
                return

        # --------------------------------------------------------------
        # Results
        # --------------------------------------------------------------
        st.markdown("---")
        st.subheader("Results")

        # Footprint
        st.markdown("### 1 · Footprint analysis")
        _show_table_with_download(os.path.join(outdir, "tf_activities.csv"),
                                  "TF activities", "tf_activities.csv")
        c1, c2 = st.columns(2)
        with c1:
            _show_image(os.path.join(outdir, "footprint_bipartite.png"), "Footprint bipartite graph")
        with c2:
            _show_image(os.path.join(outdir, "footprint_heatmap.png"), "Regulon heatmap")

        # MOFA (matrix mode)
        if mode == "matrix":
            st.markdown("### 2 · MOFA factors")
            _show_table_with_download(os.path.join(outdir, "mofa_factor_weights.csv"),
                                      "Factor weights (W)", "mofa_factor_weights.csv")
            _show_table_with_download(os.path.join(outdir, "mofa_sample_coordinates.csv"),
                                      "Sample coordinates (Z)", "mofa_sample_coordinates.csv")

        # Network integration
        st.markdown("### 3 · Network integration")
        _show_table_with_download(os.path.join(outdir, "cosmos_network_edges.csv"),
                                  "Network edges", "cosmos_network_edges.csv")
        _show_table_with_download(os.path.join(outdir, "cosmos_node_activities.csv"),
                                  "Node activities", "cosmos_node_activities.csv")
        _show_image(os.path.join(outdir, "network_plot.png"), "Integrated network (top nodes)")

        html_path = os.path.join(outdir, "network_interactive.html")
        if os.path.isfile(html_path):
            st.markdown("#### Interactive network")
            try:
                with open(html_path, "r", encoding="utf-8") as fh:
                    components.html(fh.read(), height=820, scrolling=True)
            except Exception:  # noqa: BLE001
                with open(html_path, "rb") as fh:
                    st.download_button("⬇️ Download interactive network (HTML)",
                                       data=fh.read(), file_name="network_interactive.html",
                                       mime="text/html")

        st.success(f"All output files are saved in `{outdir}/`.")


if __name__ == "__main__":
    main()

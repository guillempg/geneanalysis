import os
import glob
import subprocess
import streamlit as st
import pandas as pd

DATA_DIR = "data"
R_SCRIPT = "scripts/cosmos_runner.R"


def _list_csv_files(directory: str):
    """Return basenames of CSV files in the given directory."""
    pattern = os.path.join(directory, "*.csv")
    return sorted([os.path.basename(f) for f in glob.glob(pattern)])


def main():
    st.title("🔬 COSMOS Analysis")
    st.markdown(
        """
        Run **[COSMOS](https://github.com/saezlab/cosmosR)** (Causal Oriented Search
        of Multi-Omic Space) directly from this interface.

        Place your input CSV files in the mounted **data/** folder so they are visible here.
        """
    )

    # ------------------------------------------------------------------
    # Sidebar – input configuration
    # ------------------------------------------------------------------
    st.sidebar.header("COSMOS – Inputs")

    available_csvs = _list_csv_files(DATA_DIR)
    if not available_csvs:
        st.warning("No CSV files found in the `data/` folder.")
        st.info(
            "**COSMOS expects two CSV files** in the mounted `data/` directory:\n\n"
            "1. **RNA / transcriptomics CSV** — two columns:\n"
            "   - `gene` — gene identifier (e.g. HGNC symbol)\n"
            "   - `t_value` — numeric score (e.g. t-statistic from differential expression)\n\n"
            "   Example: `rna_data.csv`\n"
            "   ```\n"
            "   gene,t_value\n"
            "   EGFR,3.45\n"
            "   TP53,-2.10\n"
            "   ```\n\n"
            "2. **Metabolite CSV** — two columns:\n"
            "   - `metabolite` — metabolite identifier (HMDB or KEGG ID)\n"
            "   - `score` — numeric score\n\n"
            "   Example: `metabolite_data.csv`\n"
            "   ```\n"
            "   metabolite,score\n"
            "   HMDB0000122,1.87\n"
            "   HMDB0000064,-0.95\n"
            "   ```\n\n"
            "Place both files in the folder mounted at `data/` and refresh this page."
        )
        return

    rna_file = st.sidebar.selectbox(
        "RNA / transcriptomics CSV",
        available_csvs,
        help="CSV with two columns: **gene** (identifier) and **t_value** (numeric score, e.g. t-statistic).",
    )

    metab_file = st.sidebar.selectbox(
        "Metabolite CSV",
        available_csvs,
        index=min(1, len(available_csvs) - 1),
        help="CSV with two columns: **metabolite** (HMDB / KEGG id) and **score** (numeric).",
    )

    st.sidebar.header("COSMOS – Parameters")

    direction = st.sidebar.radio(
        "Analysis direction",
        ["signaling_to_metabolism", "metabolism_to_signaling"],
        index=0,
        help=(
            "**signaling → metabolism**: starts from signaling and maps to metabolic "
            "readouts.  \n"
            "**metabolism → signaling**: starts from metabolic measurements and maps "
            "back to signaling."
        ),
    )

    max_nodes = st.sidebar.number_input(
        "Max nodes",
        min_value=10,
        max_value=500,
        value=50,
        step=10,
        help="Maximum number of intermediate nodes in the COSMOS solution network.",
    )

    solver = st.sidebar.selectbox(
        "LP Solver",
        ["lpSolve"],
        index=0,
        help="Linear-programming solver used by CARNIVAL internally.",
    )

    output_subdir = st.sidebar.text_input(
        "Output sub-folder (inside data/)",
        value="cosmos_output",
        help="Results will be saved in `data/<this folder>`.",
    )

    csv_sep = st.sidebar.selectbox(
        "CSV separator",
        [",", ";", "\\t"],
        index=0,
        help="Column delimiter used in your CSV files. Common values: `,` (comma), `;` (semicolon), `\\t` (tab).",
    )
    # Resolve the display value to the actual character
    actual_sep = "\t" if csv_sep == "\\t" else csv_sep

    # ------------------------------------------------------------------
    # Previews
    # ------------------------------------------------------------------
    col1, col2 = st.columns(2)
    with col1:
        st.subheader("RNA file preview")
        try:
            rna_df = pd.read_csv(os.path.join(DATA_DIR, rna_file), sep=actual_sep)
            st.dataframe(rna_df.head(20), use_container_width=True)
        except Exception as exc:
            st.error(f"Could not read RNA file: {exc}")

    with col2:
        st.subheader("Metabolite file preview")
        try:
            metab_df = pd.read_csv(os.path.join(DATA_DIR, metab_file), sep=actual_sep)
            st.dataframe(metab_df.head(20), use_container_width=True)
        except Exception as exc:
            st.error(f"Could not read metabolite file: {exc}")

    # ------------------------------------------------------------------
    # Run button
    # ------------------------------------------------------------------
    st.markdown("---")

    if st.button("🚀 Run COSMOS", type="primary"):
        rna_path = os.path.join(DATA_DIR, rna_file)
        metab_path = os.path.join(DATA_DIR, metab_file)
        outdir = os.path.join(DATA_DIR, output_subdir)

        cmd = [
            "Rscript",
            R_SCRIPT,
            "--rna", rna_path,
            "--metab", metab_path,
            "--direction", direction,
            "--outdir", outdir,
            "--max_nodes", str(max_nodes),
            "--solver", solver,
            "--sep", actual_sep,
        ]

        with st.status("Running COSMOS analysis…", expanded=True) as status:
            st.code(" ".join(cmd), language="bash")

            process = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                cwd=os.getcwd(),
            )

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
        # Display results
        # --------------------------------------------------------------
        st.markdown("---")
        st.subheader("Results")

        edges_path = os.path.join(outdir, "cosmos_network_edges.csv")
        nodes_path = os.path.join(outdir, "cosmos_node_activities.csv")

        if os.path.isfile(edges_path):
            st.markdown("#### Network edges")
            edges_df = pd.read_csv(edges_path)
            st.dataframe(edges_df, use_container_width=True)
            st.download_button(
                "⬇️ Download edges CSV",
                data=edges_df.to_csv(index=False),
                file_name="cosmos_network_edges.csv",
                mime="text/csv",
            )
        else:
            st.info("No network edges file was produced.")

        if os.path.isfile(nodes_path):
            st.markdown("#### Node activities")
            nodes_df = pd.read_csv(nodes_path)
            st.dataframe(nodes_df, use_container_width=True)
            st.download_button(
                "⬇️ Download node activities CSV",
                data=nodes_df.to_csv(index=False),
                file_name="cosmos_node_activities.csv",
                mime="text/csv",
            )
        else:
            st.info("No node activities file was produced.")

        st.success(f"All output files are saved in `{outdir}/`.")


if __name__ == "__main__":
    main()


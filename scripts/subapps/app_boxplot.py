import os

import streamlit as st
import pandas as pd
import plotly.express as px

DATA_DIR = "data"


def list_data_files(directory=DATA_DIR):
    """Basenames of the .xlsx files in the data folder, sorted.

    Only Excel .xlsx files are usable as input; CSV and every other format are
    excluded."""
    if not os.path.isdir(directory):
        return []
    return sorted(
        f for f in os.listdir(directory)
        if os.path.isfile(os.path.join(directory, f)) and f.lower().endswith(".xlsx")
    )

# Accessible / colour-vision-deficiency-safe palettes. The first colours of
# each set are chosen to stay distinguishable under the common CVD types
# (deuteranopia, protanopia, tritanopia). Users start from one of these and can
# still fine-tune any individual colour with the pickers.
COLOR_PALETTES = {
    "Okabe–Ito (colour-blind safe)": [
        "#E69F00", "#56B4E9", "#009E73", "#F0E442",
        "#0072B2", "#D55E00", "#CC79A7", "#000000",
    ],
    "Paul Tol – bright (colour-blind safe)": [
        "#4477AA", "#EE6677", "#228833", "#CCBB44",
        "#66CCEE", "#AA3377", "#BBBBBB",
    ],
    "IBM (colour-blind safe)": [
        "#648FFF", "#785EF0", "#DC267F", "#FE6100", "#FFB000",
    ],
    "Classic (blue / green)": [
        "#bae1ff", "#daf7a6", "#ffb3ba", "#ffdfba",
        "#baffc9", "#c9c9ff", "#ffffba", "#e0bbff",
    ],
}


def build_color_pickers(selected_genes, selected_datasets, combined, palette):
    """Render the per-gene colour pickers and return the chosen colours.

    Returns a dict keyed by (gene, 'C'|'P') in normal mode, or (gene, dataset)
    in combined mode. Pickers default to successive palette colours (so distinct
    genes/datasets get distinct defaults) and can be overridden individually.
    """
    colors, idx = {}, 0
    for gene in selected_genes:
        with st.sidebar.expander(f"Colours — {gene}", expanded=False):
            if combined:
                for dataset_name in selected_datasets:
                    default = palette[idx % len(palette)]
                    idx += 1
                    colors[(gene, dataset_name)] = st.color_picker(
                        f"{dataset_name} (C & P)", value=default,
                        key=f"col::{gene}::{dataset_name}")
            else:
                for cond in ("C", "P"):
                    default = palette[idx % len(palette)]
                    idx += 1
                    colors[(gene, cond)] = st.color_picker(
                        f"{cond}", value=default, key=f"col::{gene}::{cond}")
    return colors


@st.cache_data
def load_sheets_info(file_paths):
    """
    Carrega només la columna 'Gene' de cada full i retorna:
      - Llista global ordenada de gens
      - Diccionari que mapeja {nom_full: file_path}
    """
    tots_gens = set()
    sheets_info = {}  # Map: nom_full -> file_path
    
    for file_path in file_paths:
        xls = pd.ExcelFile(file_path)
        for nom_full in xls.sheet_names:
            try:
                # Llegim només la columna 'Gene' per evitar carregar tot el full
                df_temp = pd.read_excel(file_path, sheet_name=nom_full, usecols=['Gene'])
            except ValueError:
                # El full pot no tenir la columna 'Gene'
                continue
            df_temp = df_temp.dropna(subset=['Gene'])
            df_temp['Gene'] = df_temp['Gene'].astype(str)
            tots_gens.update(df_temp['Gene'].unique().tolist())
            sheets_info[nom_full] = file_path

    return sorted(tots_gens), sheets_info

@st.cache_data
def load_full_sheet(file_path, sheet_name):
    """
    Carrega el full complet d'un Excel (totes les columnes).
    Retorna un DataFrame amb la columna 'Gene' com a string (si existeix).
    """
    df = pd.read_excel(file_path, sheet_name=sheet_name, decimal=",")
    if 'Gene' in df.columns:
        df['Gene'] = df['Gene'].astype(str)
    return df

def compute_sample_means(file_path, dataset_name, gene):
    """Per-sample mean expression for one gene in one dataset.

    Returns (DataFrame, None) on success or (None, reason) where reason is one
    of 'no_gene' | 'absent' | 'nonnumeric'. Shared by the max-Y pre-pass and the
    render loop so both agree on the values that are actually plotted.
    """
    df_full = load_full_sheet(file_path, dataset_name)
    if 'Gene' not in df_full.columns:
        return None, "no_gene"

    df_gene = df_full[df_full['Gene'] == gene].copy()
    if df_gene.empty:
        return None, "absent"

    df_melted = df_gene.melt(id_vars='Gene', var_name='Sample', value_name='Expression')
    df_melted['Condition'] = df_melted['Sample'].str.split('_').str[-1].str.upper()
    df_melted['Expression'] = pd.to_numeric(df_melted['Expression'], errors='coerce')
    df_melted = df_melted.dropna(subset=['Expression'])
    if df_melted.empty:
        return None, "nonnumeric"

    sample_means = df_melted.groupby(['Sample', 'Condition'])['Expression'].mean().reset_index()
    return sample_means, None


def render_gene_datasets_plot(gene, selected_datasets, sheets_info, dataset_colors):
    """One single boxplot holding every dataset of a single gene.

    Each dataset is one colour; its C and P conditions are drawn as an adjacent
    pair in that same colour, distinct from every other dataset of this gene.
    `dataset_colors` maps dataset name -> hex colour (user-chosen).
    """
    frames = []
    for dataset_name in selected_datasets:
        sample_means, _ = compute_sample_means(
            sheets_info[dataset_name], dataset_name, gene
        )
        if sample_means is None:
            continue
        sample_means = sample_means.copy()
        sample_means['Dataset'] = dataset_name
        # 'Dataset' drives the colour (same for C and P of this dataset);
        # 'XLab' is the unique per-box x position ("dataset · C" / "dataset · P").
        sample_means['XLab'] = sample_means['Dataset'] + " · " + sample_means['Condition']
        frames.append(sample_means)

    if not frames:
        st.warning(f"El gen **{gene}** no apareix a cap dataset seleccionat.")
        return

    combined = pd.concat(frames, ignore_index=True)

    # X order: datasets in selection order, C before P within each dataset.
    ds_order, x_order = [], []
    for dataset_name in selected_datasets:
        present = combined[combined['Dataset'] == dataset_name]
        if present.empty:
            continue
        ds_order.append(dataset_name)
        for cond in ["C", "P"]:
            if (present['Condition'] == cond).any():
                x_order.append(f"{dataset_name} · {cond}")

    fig = px.box(
        combined,
        x='XLab',
        y='Expression',
        color='Dataset',
        points='all',
        category_orders={'XLab': x_order, 'Dataset': ds_order},
        color_discrete_map=dataset_colors,
        hover_data=['Sample', 'Dataset', 'Condition'],
        labels={'Expression': 'Expression (Normalized Read Counts / Log2 abundances)',
                'Dataset': 'Dataset'},
        title="Every dataset (colour = dataset, C/P paired)",
    )
    fig.update_traces(jitter=0, pointpos=0, marker=dict(size=8, opacity=0.8), line=dict(width=1))
    # Each x holds a single dataset, so overlay keeps every box full-width and centred.
    fig.update_layout(boxmode='overlay', height=550)
    # Show only C / P on the axis; the dataset is conveyed by colour + legend.
    fig.update_xaxes(
        tickmode='array',
        tickvals=x_order,
        ticktext=[xl.split(' · ')[-1] for xl in x_order],
        title_text="Condition  (colour = dataset)",
    )
    if st.session_state.get("include_zero", True):
        fig.update_yaxes(rangemode="tozero")

    st.plotly_chart(fig, use_container_width=True)


def main():
    st.title("GEN Boxplots")

    # 0) Selector de fitxers (a dalt de tot de la barra lateral, sota el radio de pàgines)
    available_files = list_data_files()
    if not available_files:
        st.warning(f"No s'ha trobat cap fitxer .xlsx a la carpeta `{DATA_DIR}/`.")
        return
    defaults = {"data_normalized_counts.xlsx", "data_norm_counts_orgs.xlsx"}
    st.sidebar.markdown("**Fitxers de dades**")
    st.sidebar.caption(
        "Marca un o més fitxers .xlsx de data/ (només s'admet Excel .xlsx). "
        "L'ordre de selecció no és rellevant."
    )
    # Checkbox per fitxer: el nom complet sempre es llegeix (no es trunca) i la
    # selecció es deriva d'un ordre alfabètic fix, així l'ordre de clic no importa.
    selected_files = [
        f for f in available_files
        if st.sidebar.checkbox(f, value=(f in defaults), key=f"file::{f}")
    ]
    if not selected_files:
        st.info("Selecciona com a mínim un fitxer de dades per continuar.")
        return

    # 1) Rutes dels fitxers Excel seleccionats
    file_paths = [os.path.join(DATA_DIR, f) for f in selected_files]

    # 2) Carrega la informació mínima (només la columna 'Gene')
    tots_gens, sheets_info = load_sheets_info(file_paths)
    if not sheets_info:
        st.error("No s'han trobat fulles amb la columna 'Gene' als fitxers.")
        return

    # 3) Selecció de gens (a la barra lateral)
    selected_genes = st.sidebar.multiselect(
        "Selecciona gens:",
        tots_gens,
        default=[]
    )

    # 4) Selecció de datasets (a la barra lateral)
    # Ordenem els datasets segons l'ordre fix: iNs, iAs, iPSCs, Fibros, i després la resta (ordenada alfabèticament)
    preferred_order = ["iNs", "iAs", "iPSCs", "Fibros"]
    preferred_datasets = [ds for ds in preferred_order if ds in sheets_info]
    other_datasets = [ds for ds in sheets_info.keys() if ds not in preferred_order]
    other_datasets = sorted(other_datasets)
    all_dataset_names = preferred_datasets + other_datasets

    selected_datasets = st.sidebar.multiselect(
        "Selecciona datasets:",
        all_dataset_names,
        default=all_dataset_names
    )

    st.sidebar.toggle("Force Y-axis to include 0", value=True, key="include_zero")
    st.sidebar.toggle(
        "Every plot is set to highest Y value of all plots for that gene",
        value=False,
        key="unify_ymax",
    )
    st.sidebar.toggle(
        "Every dataset of a gene in the same plot",
        value=False,
        key="combine_datasets",
    )

    # Paleta accessible (per defecte segura per a daltonisme); en canviar-la,
    # es reinicien els selectors de color perquè agafin els nous valors.
    palette_name = st.sidebar.selectbox(
        "Accessible colour palette",
        list(COLOR_PALETTES),
        key="palette_name",
        help="Colour-vision-deficiency-safe defaults. Fine-tune any colour with the pickers below.",
    )
    palette = COLOR_PALETTES[palette_name]
    if st.session_state.get("_last_palette") != palette_name:
        for k in [k for k in list(st.session_state.keys()) if k.startswith("col::")]:
            del st.session_state[k]
        st.session_state["_last_palette"] = palette_name

    # 5) Si no s'ha seleccionat com a mínim un gen i un dataset, no es fa res
    if not selected_genes or not selected_datasets:
        st.info("Selecciona com a mínim un gen i un dataset per veure els boxplots.")
        return

    combined = st.session_state.get("combine_datasets", False)
    # Selectors de color: en mode combinat, un color per dataset i gen; en mode
    # normal, C i P per gen.
    colors = build_color_pickers(selected_genes, selected_datasets, combined, palette)

    # Mode combinat: un gràfic per gen, amb tots els seus datasets a dins.
    if combined:
        for gene in selected_genes:
            st.markdown(f"## Gen: {gene}")
            gene_ds_colors = {ds: colors[(gene, ds)] for ds in selected_datasets}
            render_gene_datasets_plot(gene, selected_datasets, sheets_info, gene_ds_colors)
        return

    unify_ymax = st.session_state.get("unify_ymax", False)

    # 6) Per cada gen seleccionat, es mostren els boxplots de cada dataset en files (màxim 4 per fila)
    for gene in selected_genes:
        st.markdown(f"## Gen: {gene}")

        # Quan el toggle està actiu, tots els gràfics D'AQUEST GEN comparteixen
        # el mateix rang Y, amb el màxim igual al valor Y més alt de tots els
        # gràfics d'aquest gen.
        shared_yrange = None
        if unify_ymax:
            gene_values = []
            for dataset_name in selected_datasets:
                sample_means, _ = compute_sample_means(
                    sheets_info[dataset_name], dataset_name, gene
                )
                if sample_means is not None:
                    gene_values.append(sample_means['Expression'])
            if gene_values:
                all_expr = pd.concat(gene_values)
                gmax, gmin = float(all_expr.max()), float(all_expr.min())
                span = (gmax - gmin) if gmax > gmin else (abs(gmax) or 1.0)
                pad = span * 0.05
                lo = 0 if st.session_state.get("include_zero", True) else gmin - pad
                shared_yrange = [lo, gmax + pad]

        # Processem els datasets en grups de 4 per crear files
        for i in range(0, len(selected_datasets), 4):
            dataset_chunk = selected_datasets[i:i+4]
            cols = st.columns(len(dataset_chunk))
            for j, dataset_name in enumerate(dataset_chunk):
                with cols[j]:
                    file_path = sheets_info[dataset_name]
                    sample_means, reason = compute_sample_means(file_path, dataset_name, gene)

                    if reason == "no_gene":
                        st.warning(f"El dataset **{dataset_name}** no té la columna 'Gene'.")
                        continue
                    if reason == "absent":
                        st.warning(f"El gen **{gene}** no apareix a **{dataset_name}**.")
                        continue
                    if reason == "nonnumeric":
                        st.warning(f"El gen **{gene}** a **{dataset_name}** té valors no numèrics o tots NaN.")
                        continue

                    # Creem el boxplot amb títol "Dataset - Gen" i amb l'ordre fix de 'Condition': C, P
                    fig = px.box(
                        sample_means,
                        x='Condition',
                        y='Expression',
                        color='Condition',
                        points='all',
                        hover_data=['Sample'],
                        title=f"{dataset_name} : {gene}",
                        category_orders={"Condition": ["C", "P"]},
                        color_discrete_map={"C": colors[(gene, "C")], "P": colors[(gene, "P")]},
                        labels={'Expression': 'Log2 abundances' if dataset_name == "ProteiNs" else 'mRNA Expression <br> (Normalized Read Counts)'}
                    )
                    fig.update_traces(
                        jitter=0,
                        pointpos=0,
                        marker=dict(size=10, opacity=0.8),
                        line=dict(width=1)
                    )

                    # Rang Y compartit (màxim global) té prioritat; si no, centrat a 0.
                    if shared_yrange is not None:
                        fig.update_yaxes(range=shared_yrange)
                    elif st.session_state.get("include_zero", True):
                        fig.update_yaxes(rangemode="tozero")

                    st.plotly_chart(fig, use_container_width=True)

if __name__ == "__main__":
    main()

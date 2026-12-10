import json
import os
import altair as alt
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
import streamlit as st
from pipeline.a1.network_analysis import generate_network
from ui_theme import STRETCH, footer, get_palette, hero, inject_css, is_dark, section

st.set_page_config(
    page_title="Assignment 1 - Conservation & Connectivity",
    page_icon="🕸️",
    layout="wide",
)
inject_css()
palette = get_palette()
dark_mode = is_dark()
hero("Assignment 1 · Conservation & Connectivity (GSK3B Network)")

DATA_DIR = "data/a1"


@st.cache_data(show_spinner=False)
def load_assignment_data():
    with open(os.path.join(DATA_DIR, "metadata.json"), "r", encoding="utf-8") as f:
        meta = json.load(f)
    with open(os.path.join(DATA_DIR, "conservation_results.json"), "r", encoding="utf-8") as f:
        cons_results = json.load(f)
    with open(os.path.join(DATA_DIR, "network_results.json"), "r", encoding="utf-8") as f:
        net_results = json.load(f)
    partners_df = pd.read_csv(os.path.join(DATA_DIR, "partners_ppi.csv"))
    net_df = pd.read_csv(os.path.join(DATA_DIR, "network_ppi.csv"))
    summary_df = pd.read_csv(os.path.join(DATA_DIR, "summary_table.csv"))
    return meta, cons_results, net_results, partners_df, net_df, summary_df


required_files = [
    os.path.join(DATA_DIR, "metadata.json"),
    os.path.join(DATA_DIR, "conservation_results.json"),
    os.path.join(DATA_DIR, "network_results.json"),
    os.path.join(DATA_DIR, "partners_ppi.csv"),
    os.path.join(DATA_DIR, "network_ppi.csv"),
    os.path.join(DATA_DIR, "summary_table.csv"),
]

if not all(os.path.exists(p) for p in required_files):
    st.error(
        "Cached Assignment 1 data files were not found in `data/a1/`. "
        "Please run `fetch_data.py`, `msa_conservation.py`, and `network_analysis.py` first."
    )
    st.stop()

meta, cons_results, net_results, partners_df, net_df, summary_df = load_assignment_data()
seed_protein = meta["seed"]

# Seed Input Form (gating results until user enters GSK3B and clicks Load Pipeline)
with st.form("a1_seed_form"):
    in_col, btn_col = st.columns([4, 1], vertical_alignment="bottom")
    with in_col:
        entered_seed = st.text_input(
            "Enter Seed Protein (Matric A24CS0259 · Last Digit 9):",
            value=st.session_state.get("a1_seed_input", ""),
            placeholder="e.g. GSK3B",
        )
    with btn_col:
        submitted = st.form_submit_button("Load Pipeline", type="primary", **STRETCH)

if submitted:
    cleaned_seed = entered_seed.strip().upper()
    st.session_state["a1_seed_input"] = cleaned_seed
    if not cleaned_seed:
        st.session_state["a1_loaded"] = False
        st.warning("Please enter your assigned seed protein (GSK3B).")
    elif cleaned_seed != seed_protein:
        st.session_state["a1_loaded"] = False
        st.error(
            f"Offline cache in `data/a1/` only contains precomputed data for **{seed_protein}** "
            f"(Matric A24CS0259, last digit 9). Please enter **{seed_protein}** to load the results."
        )
    else:
        st.session_state["a1_loaded"] = True

if not st.session_state.get("a1_loaded", False):
    st.info(
        f"Enter **{seed_protein}** above and click **Load Pipeline** to load the cached "
        f"STRING/UniProt dataset (retrieved {meta['retrieval_date']}) and display the analysis."
    )
    footer()
    st.stop()

st.success(
    f"Loaded cached pipeline results for **{seed_protein}** (retrieved {meta['retrieval_date']} · offline mode)."
)

with st.expander("View Retrieved Raw Data (STRING Partners & 21 Filtered UniProt Families)"):
    r_col1, r_col2 = st.columns(2, gap="medium")
    with r_col1:
        st.caption(f"Top STRING Human Partners for {seed_protein} (combined score >= 0.700)")
        st.dataframe(
            partners_df[["preferredName_A", "preferredName_B", "score"]].head(25),
            hide_index=True,
            height=220,
            **STRETCH,
        )
    with r_col2:
        st.caption("21 Validated Protein Families (Human <= 1,000 aa, >= 3 Reviewed Species)")
        st.dataframe(
            summary_df[["Protein", "Species_Count", "Alignment_Length"]],
            hide_index=True,
            height=220,
            **STRETCH,
        )

# Top KPI Cards
m1, m2, m3, m4 = st.columns(4)
m1.metric("Seed Protein", seed_protein)
m2.metric("Network Size", f"{net_results['num_nodes']} Nodes · {net_results['num_edges']} Edges")
m3.metric(
    "Most Conserved",
    f"{summary_df.loc[summary_df['Conservation'].idxmax(), 'Protein']} "
    f"({summary_df['Conservation'].max():.3f})",
)
m4.metric("Data Retrieval Date", meta["retrieval_date"])

tab_net, tab_corr, tab_msa, tab_table, tab_discussion = st.tabs(
    [
        "🕸️ PPI Network",
        "📈 Conservation vs Centrality",
        "🧬 Family MSA",
        "📊 Summary Table",
        "📝 Discussion & AI Declaration",
    ]
)

# ==============================================================================
# Tab 1: PPI Network Visualization & Internal Network Edges
# ==============================================================================
with tab_net:
    section(
        "GSK3B Protein-Protein Interaction Network",
        "Human high-confidence STRING interactions (combined score >= 0.700). "
        "Node colour encodes evolutionary conservation; node size scales with the selected centrality metric.",
    )

    ctrl1, ctrl2 = st.columns([1.2, 2], gap="large")
    with ctrl1:
        size_metric = st.selectbox(
            "Scale node size by centrality metric:",
            ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"],
            index=0,
        )
    with ctrl2:
        st.info(
            f"The seed protein **{seed_protein}** is outlined in red. "
            "Darker teal/blue nodes indicate higher mean sequence conservation across orthologous species."
        )

    G = generate_network(net_df)
    for p in meta["proteins"]:
        if p not in G:
            G.add_node(p)

    cons_map = dict(zip(summary_df["Protein"], summary_df["Conservation"]))
    metric_map = dict(zip(summary_df["Protein"], summary_df[size_metric]))

    fig, ax = plt.subplots(figsize=(10.5, 6.2), dpi=150)
    fig.patch.set_facecolor(palette["PLOT_BG"])
    ax.set_facecolor(palette["PLOT_BG"])

    pos = nx.spring_layout(G, seed=42, k=0.98)

    # Edge widths proportional to STRING combined score
    edge_weights = [G[u][v]["weight"] for u, v in G.edges()]
    edge_widths = [0.9 + 2.8 * (w - 0.7) / 0.3 for w in edge_weights]
    nx.draw_networkx_edges(
        G,
        pos,
        ax=ax,
        width=edge_widths,
        alpha=0.45 if dark_mode else 0.35,
        edge_color=palette["EDGE_COLOR"],
    )

    # Node colours by conservation score
    nodes = list(G.nodes())
    cons_vals = [cons_map[n] for n in nodes]
    norm = mcolors.Normalize(vmin=min(cons_vals), vmax=max(cons_vals))
    cmap = cm.YlGnBu
    node_colors = [cmap(norm(cons_map[n])) for n in nodes]

    # Node sizes by chosen centrality
    m_vals = [metric_map[n] for n in nodes]
    m_min, m_max = min(m_vals), max(m_vals)
    denom = (m_max - m_min) if (m_max - m_min) > 1e-9 else 1.0
    node_sizes = [440 + 1350 * ((metric_map[n] - m_min) / denom) for n in nodes]

    node_border_default = "#e2e8f0" if dark_mode else "#1e293b"
    edge_colors = ["#ef4444" if n == seed_protein else node_border_default for n in nodes]
    line_widths = [2.8 if n == seed_protein else 1.2 for n in nodes]

    nx.draw_networkx_nodes(
        G,
        pos,
        nodelist=nodes,
        node_color=node_colors,
        node_size=node_sizes,
        edgecolors=edge_colors,
        linewidths=line_widths,
        ax=ax,
    )

    # High-contrast stroked labels so every protein name is readable on any node shade or theme
    labels = nx.draw_networkx_labels(
        G,
        pos,
        font_size=8.8,
        font_weight="bold",
        font_color=palette["TEXT"],
        ax=ax,
    )
    for text_obj in labels.values():
        text_obj.set_path_effects(
            [path_effects.withStroke(linewidth=2.6, foreground=palette["PLOT_STROKE"])]
        )

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, shrink=0.72, pad=0.02)
    cbar.set_label("Conservation Score (bits)", fontsize=9.5, color=palette["TEXT"])
    cbar.ax.yaxis.set_tick_params(color=palette["TEXT"])
    plt.setp(plt.getp(cbar.ax.axes, "yticklabels"), color=palette["TEXT"], fontsize=8.5)
    cbar.outline.set_edgecolor(palette["EDGE_COLOR"])

    ax.set_title(
        f"PPI Network of {seed_protein} & 20 Partners (Node Size = {size_metric} Centrality)",
        fontsize=11.5,
        fontweight="bold",
        color=palette["TEXT"],
        pad=12,
    )
    ax.axis("off")
    st.pyplot(fig, **STRETCH)
    plt.close(fig)

    with st.expander("View Internal 21-Protein Network Edges (78 Unique Undirected Edges)"):
        edges_df = pd.DataFrame(net_results["edges"]).sort_values(by="weight", ascending=False)
        edges_df.columns = ["Protein A", "Protein B", "STRING Combined Score"]
        st.dataframe(edges_df, hide_index=True, **STRETCH)

# ==============================================================================
# Tab 2: Conservation vs Centrality Correlation Plot
# ==============================================================================
with tab_corr:
    section(
        "Conservation Score vs. Network Centrality",
        "Evaluate whether highly connected proteins in the GSK3B network evolve more slowly across species.",
    )

    selected_metric = st.selectbox(
        "Select Centrality Metric (X-axis):",
        ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"],
        key="corr_metric_select",
    )

    corr_info = net_results["correlations"][selected_metric]
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Pearson r", f"{corr_info['pearson_r']:.4f}")
    c2.metric("Pearson p-value", f"{corr_info['pearson_p']:.4f}")
    c3.metric("Spearman ρ", f"{corr_info['spearman_rho']:.4f}")
    c4.metric("Spearman p-value", f"{corr_info['spearman_p']:.4f}")

    plot_df = summary_df.copy()
    plot_df["Role"] = plot_df["Protein"].apply(
        lambda p: "Seed (GSK3B)" if p == seed_protein else "Interacting Partner"
    )

    scatter = (
        alt.Chart(plot_df)
        .mark_circle(size=130, opacity=0.92, stroke=palette["PLOT_BG"], strokeWidth=1.2)
        .encode(
            x=alt.X(f"{selected_metric}:Q", title=f"{selected_metric} Centrality", scale=alt.Scale(zero=False)),
            y=alt.Y("Conservation:Q", title="Family Conservation Score (bits)", scale=alt.Scale(zero=False)),
            color=alt.Color(
                "Role:N",
                scale=alt.Scale(
                    domain=["Seed (GSK3B)", "Interacting Partner"],
                    range=["#ef4444", palette["ACCENT"]],
                ),
            ),
            tooltip=[
                "Protein",
                alt.Tooltip("Conservation:Q", format=".4f"),
                alt.Tooltip("Degree:Q", format=".4f"),
                alt.Tooltip("Betweenness:Q", format=".4f"),
                alt.Tooltip("Closeness:Q", format=".4f"),
                alt.Tooltip("Eigenvector:Q", format=".4f"),
                alt.Tooltip("PageRank:Q", format=".4f"),
                "Species_Count",
            ],
        )
    )

    labels_chart = (
        alt.Chart(plot_df)
        .mark_text(align="left", dx=9, dy=-4, fontSize=11.5, fontWeight="bold", color=palette["TEXT"])
        .encode(
            x=alt.X(f"{selected_metric}:Q"),
            y=alt.Y("Conservation:Q"),
            text="Protein:N",
        )
    )

    reg_line = scatter.transform_regression(selected_metric, "Conservation").mark_line(
        color=palette["MUTED"], strokeDash=[5, 4], strokeWidth=2
    )

    st.altair_chart((reg_line + scatter + labels_chart).properties(height=430), **STRETCH)

    st.subheader("All 5 Centrality Correlation Summary")
    corr_rows = []
    for m_name, stats in net_results["correlations"].items():
        corr_rows.append(
            {
                "Centrality Metric": m_name,
                "Pearson r": round(stats["pearson_r"], 4),
                "Pearson p-value": round(stats["pearson_p"], 4),
                "Spearman rho": round(stats["spearman_rho"], 4),
                "Spearman p-value": round(stats["spearman_p"], 4),
            }
        )
    st.dataframe(pd.DataFrame(corr_rows), hide_index=True, **STRETCH)

# ==============================================================================
# Tab 3: Family Multiple Sequence Alignment Viewer
# ==============================================================================
with tab_msa:
    section(
        "Orthologous Family Multiple Sequence Alignment",
        "Inspect the pure-Python Centre-Star MSA, Sum-of-Pairs (SP) score, and per-column conservation profile.",
    )

    chosen_prot = st.selectbox(
        "Select Protein Family (21 total):",
        meta["proteins"],
        index=0,
    )
    fam_info = cons_results[chosen_prot]

    fm1, fm2, fm3, fm4 = st.columns(4)
    fm1.metric("Species Aligned", fam_info["num_species"])
    fm2.metric("Alignment Columns", fam_info["alignment_length"])
    fm3.metric("Sum-of-Pairs (SP) Score", f"{fam_info['sp_score']:,}")
    fm4.metric("Conservation Score", f"{fam_info['conservation_score']:.4f} bits")

    st.markdown(f"**Per-Column Sequence Conservation Profile — {chosen_prot}**")

    col_vals = fam_info["per_column_conservation"]
    excluded_bar_color = "#334155" if dark_mode else "#cbd5e1"
    col_df = pd.DataFrame(
        {
            "Column": list(range(1, len(col_vals) + 1)),
            "Conservation": [v if v is not None else 0.0 for v in col_vals],
            "Status": ["Included (<=50% gaps)" if v is not None else "Excluded (>50% gaps)" for v in col_vals],
        }
    )

    col_chart = (
        alt.Chart(col_df)
        .mark_bar(width=2)
        .encode(
            x=alt.X(
                "Column:Q",
                title="Alignment Column Position",
                scale=alt.Scale(domain=[1, len(col_vals)], nice=False),
            ),
            y=alt.Y(
                "Conservation:Q",
                title="Conservation (log2(20) - H)",
                scale=alt.Scale(domain=[0, 4.35]),
            ),
            color=alt.Color(
                "Status:N",
                scale=alt.Scale(
                    domain=["Included (<=50% gaps)", "Excluded (>50% gaps)"],
                    range=[palette["ACCENT"], excluded_bar_color],
                ),
            ),
            tooltip=["Column", alt.Tooltip("Conservation:Q", format=".3f"), "Status"],
        )
        .properties(height=240)
    )
    st.altair_chart(col_chart, **STRETCH)

    msa_lines = []
    for header, seq in zip(fam_info["headers"], fam_info["aligned_sequences"]):
        short_lbl = header.split("|")[0] + "_" + header.split("|")[2].replace("taxid:", "tax")
        msa_lines.append(f"{short_lbl:<18} {seq}")
    st.text_area(
        "Aligned Orthologous Sequences (Centre-Star MSA)",
        value="\n".join(msa_lines),
        height=230,
    )

# ==============================================================================
# Tab 4: Summary Table & Export
# ==============================================================================
with tab_table:
    section(
        "Complete Conservation & Network Centrality Summary",
        "All 21 proteins ranked by Degree Centrality with sequence conservation and all 5 network metrics.",
    )

    display_df = summary_df.copy()
    for col in ["Conservation", "Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]:
        display_df[col] = display_df[col].round(4)

    st.dataframe(display_df, hide_index=True, **STRETCH)

    st.info(
        "**Centrality Interpretation:** **GSK3B** (Degree = 1.00, Betweenness = 0.3698) and **CTNNB1** "
        "(Degree = 0.80, Betweenness = 0.1181) act as primary hubs and shortest-path bridges connecting "
        "the Wnt destruction complex (`AXIN1`, `AXIN2`, `CSNK1A1`, `DVL1/2`) with `AKT1` and transcriptional "
        "regulators (`MYC`, `CREB1`). Peripheral nodes (`GSKIP`, `PRUNE1`, `DPYSL2`, Degree = 0.10) have "
        "Betweenness = 0.00 because they connect only to core hubs without bridging separate modules."
    )

    st.download_button(
        "Download Summary Table (.csv)",
        summary_df.to_csv(index=False),
        file_name="GSK3B_conservation_centrality_summary.csv",
        mime="text/csv",
        type="primary",
    )

# ==============================================================================
# Tab 5: Biological Discussion & Academic Declaration
# ==============================================================================
with tab_discussion:
    section(
        "Biological Interpretation & Synthesis",
        "Concise answer to the biologist's question (under 200 words) and academic integrity declaration.",
    )

    with st.container(border=True):
        st.markdown(
            """
**Are highly connected proteins more conserved in the GSK3B network?**

**No—in this 21-protein GSK3B subnetwork, network connectivity shows only a weak, non-significant positive correlation with sequence conservation** (Spearman $\\rho = 0.25\\text{–}0.29$, $p > 0.20$ across all five centrality measures). While catalytic core hubs such as **GSK3B** ($4.311\\text{ bits}$, degree $= 1.00$) and **CTNNB1** ($4.301\\text{ bits}$, degree $= 0.80$) are strongly conserved, moderately connected proteins like **CSNK1A1** ($4.318\\text{ bits}$) and **CREB1** ($4.313\\text{ bits}$) exhibit even higher conservation, whereas major hubs such as **AXIN1** ($3.937\\text{ bits}$) and **MYC** ($3.715\\text{ bits}$) are among the least conserved.

**Two reasons this relationship may not hold in general:**
1. **Intrinsically Disordered Regions (IDRs):** Scaffold and transcription hubs (`AXIN1`, `MYC`) interact via short linear motifs embedded within long disordered regions that tolerate rapid amino acid substitutions without losing binding function.
2. **Ego-Network Sampling Bias:** Constructing a local subnetwork around a single seed (`GSK3B`) artificially inflates the seed's degree while omitting peripheral proteins' broader proteome-wide interactions.
"""
        )

    with st.container(border=True):
        st.subheader("Academic Integrity & AI Usage Declaration")
        st.markdown(
            """
* **Author:** LEE HUI ZHEN (Matric No.: A24CS0259)  
* **Course:** SECB3103 Bioinformatics II — Assignment 1  
* **AI Tool Acknowledgement:** An AI coding assistant (Gemini) was used to help structure modular Python code, refine Streamlit UI components, and debug API data-filtering logic. All algorithmic designs (Needleman–Wunsch, Centre-Star MSA, Sum-of-Pairs, Shannon entropy, and NetworkX centrality pipelines) were verified against lecture exercises and executed directly on the retrieved `GSK3B` dataset.
"""
        )

footer()
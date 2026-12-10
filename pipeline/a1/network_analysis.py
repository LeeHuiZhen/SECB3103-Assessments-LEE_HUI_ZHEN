import json
import os
import networkx as nx
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def generate_network(dataframe: pd.DataFrame) -> nx.Graph:
    """Build an undirected, deduplicated PPI graph from a STRING network DataFrame."""
    G = nx.Graph()
    if dataframe.empty:
        return G

    for _, row in dataframe.iterrows():
        prot_a = str(row["preferredName_A"]).strip()
        prot_b = str(row["preferredName_B"]).strip()
        if prot_a == prot_b:
            continue
        weight = float(row["score"])
        if G.has_edge(prot_a, prot_b):
            if weight > G[prot_a][prot_b]["weight"]:
                G[prot_a][prot_b]["weight"] = weight
        else:
            G.add_edge(prot_a, prot_b, weight=weight)
    return G


def get_centralities(network_graph: nx.Graph) -> pd.DataFrame:
    """Compute Degree, Betweenness, Closeness, Eigenvector, and PageRank centralities."""
    if network_graph.number_of_nodes() == 0:
        return pd.DataFrame()

    degree = nx.degree_centrality(network_graph)
    betweenness = nx.betweenness_centrality(network_graph, normalized=True)
    closeness = nx.closeness_centrality(network_graph)
    try:
        eigenvector = nx.eigenvector_centrality(network_graph, max_iter=1000, tol=1e-6)
    except nx.PowerIterationFailedConvergence:
        eigenvector = nx.eigenvector_centrality_numpy(network_graph)
    pagerank = nx.pagerank(network_graph, alpha=0.85)

    rows = []
    for node in network_graph.nodes():
        rows.append(
            {
                "Protein": node,
                "Degree_Count": network_graph.degree(node),
                "Degree": degree[node],
                "Betweenness": betweenness[node],
                "Closeness": closeness[node],
                "Eigenvector": eigenvector[node],
                "PageRank": pagerank[node],
            }
        )
    df = pd.DataFrame(rows).sort_values(by="Degree", ascending=False).reset_index(drop=True)
    return df


def run_task3_and_cache():
    data_dir = "data/a1"
    with open(os.path.join(data_dir, "metadata.json"), "r", encoding="utf-8") as f:
        meta = json.load(f)
    with open(os.path.join(data_dir, "conservation_results.json"), "r", encoding="utf-8") as f:
        cons_data = json.load(f)

    net_df = pd.read_csv(os.path.join(data_dir, "network_ppi.csv"))
    G = generate_network(net_df)

    # Ensure all 21 selected proteins exist as nodes even if isolated
    for prot in meta["proteins"]:
        if prot not in G:
            G.add_node(prot)

    cent_df = get_centralities(G)

    # Merge conservation & MSA metrics with centrality metrics
    cons_rows = []
    for prot in meta["proteins"]:
        info = cons_data[prot]
        cons_rows.append(
            {
                "Protein": prot,
                "Species_Count": info["num_species"],
                "Alignment_Length": info["alignment_length"],
                "SP_Score": info["sp_score"],
                "Conservation": info["conservation_score"],
            }
        )
    cons_df = pd.DataFrame(cons_rows)
    summary_df = pd.merge(cons_df, cent_df, on="Protein", how="left")
    summary_df = summary_df.sort_values(by="Degree", ascending=False).reset_index(drop=True)
    summary_df.to_csv(os.path.join(data_dir, "summary_table.csv"), index=False)

    # Compute Pearson and Spearman correlations between Conservation and each centrality metric
    metrics = ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]
    correlations = {}
    print("Correlation between Evolutionary Conservation and Network Centrality (n = 21):\n")
    print(f"{'Metric':<15} | {'Pearson r':>10} | {'Pearson p':>10} | {'Spearman rho':>12} | {'Spearman p':>10}")
    print("-" * 70)
    for m in metrics:
        r_val, p_r = pearsonr(summary_df["Conservation"], summary_df[m])
        rho_val, p_rho = spearmanr(summary_df["Conservation"], summary_df[m])
        correlations[m] = {
            "pearson_r": float(r_val),
            "pearson_p": float(p_r),
            "spearman_rho": float(rho_val),
            "spearman_p": float(p_rho),
        }
        print(f"{m:<15} | {r_val:>10.4f} | {p_r:>10.4f} | {rho_val:>12.4f} | {p_rho:>10.4f}")

    edges_list = [
        {"source": u, "target": v, "weight": float(d["weight"])}
        for u, v, d in G.edges(data=True)
    ]
    network_payload = {
        "seed": meta["seed"],
        "retrieval_date": meta["retrieval_date"],
        "num_nodes": G.number_of_nodes(),
        "num_edges": G.number_of_edges(),
        "edges": edges_list,
        "correlations": correlations,
    }
    with open(os.path.join(data_dir, "network_results.json"), "w", encoding="utf-8") as f:
        json.dump(network_payload, f, indent=2)

    print(f"\nNetwork nodes: {G.number_of_nodes()}, unique undirected edges: {G.number_of_edges()}")
    print("Cached summary_table.csv and network_results.json in data/a1/!")


if __name__ == "__main__":
    run_task3_and_cache()
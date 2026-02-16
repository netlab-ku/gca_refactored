from __future__ import annotations
import pandas as pd
import networkx as nx

# Legacy Reference.csv uses 'Interactor 1' / 'Interactor 2' column names.
# Some forks may use 'Source' / 'Target'. We support both.
EDGE_SRC_CANDIDATES = ("Interactor 1", "Source")
EDGE_TGT_CANDIDATES = ("Interactor 2", "Target")

EDGE_ATTRS = ("Confidence", "is_directed", "BIOGRID", "pathway", "complex")

def build_reference_graph(reference_df: pd.DataFrame) -> nx.DiGraph:
    src_col = next((c for c in EDGE_SRC_CANDIDATES if c in reference_df.columns), None)
    tgt_col = next((c for c in EDGE_TGT_CANDIDATES if c in reference_df.columns), None)
    if not src_col or not tgt_col:
        raise ValueError(f"Reference.csv must contain one of {EDGE_SRC_CANDIDATES} and one of {EDGE_TGT_CANDIDATES}")
    missing_attrs = [c for c in EDGE_ATTRS if c not in reference_df.columns]
    if missing_attrs:
        raise ValueError(f"Reference.csv missing columns: {missing_attrs}")

    G = nx.from_pandas_edgelist(
        reference_df,
        source=src_col,
        target=tgt_col,
        edge_attr=list(EDGE_ATTRS),
        create_using=nx.DiGraph(),
    )
    return G

def prune_graph_to_expression_genes(G: nx.DiGraph, expressions: pd.DataFrame) -> nx.DiGraph:
    """Remove nodes not present as expression columns and drop isolates."""
    genes = set(expressions.columns) - {"DepMap_ID"}
    G = G.copy()
    G.remove_nodes_from([n for n in G.nodes if n not in genes])
    G.remove_nodes_from(list(nx.isolates(G)))
    return G

def set_activity_from_lineage_mean(G: nx.DiGraph, expressions: pd.DataFrame, sample_info: pd.DataFrame, depmap_id: str) -> str:
    """Initialize node activity to mean expression over the sample's lineage.

    Returns lineage name.
    Expects sample_info to contain columns: DepMap_ID, lineage.
    """
    if "DepMap_ID" not in expressions.columns:
        raise ValueError("CCLE_expression.csv must contain a 'DepMap_ID' column.")
    if "DepMap_ID" not in sample_info.columns or "lineage" not in sample_info.columns:
        raise ValueError("sample_info.csv must contain columns 'DepMap_ID' and 'lineage'.")

    lineage = sample_info.loc[sample_info["DepMap_ID"] == depmap_id, "lineage"].values[0]
    lineage_ids = list(sample_info.loc[sample_info["lineage"] == lineage, "DepMap_ID"])
    activity_dict = (
        expressions.loc[expressions["DepMap_ID"].isin(lineage_ids)]
        .drop("DepMap_ID", axis=1)
        .mean()
        .to_dict()
    )
    nx.set_node_attributes(G, activity_dict, "activity")
    return str(lineage)

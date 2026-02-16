from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Any, List
from copy import deepcopy
import json
import numpy as np
import pandas as pd
import networkx as nx

from .estimator import EdgeEstimator
from ..graph.reference import build_reference_graph, prune_graph_to_expression_genes

def _max_expr_per_gene(expressions: pd.DataFrame) -> Dict[str, float]:
    df = expressions.drop("DepMap_ID", axis=1) if "DepMap_ID" in expressions.columns else expressions
    maxv = df.max(axis=0, numeric_only=True).replace(0, np.nan)
    return {str(k): float(v) if pd.notna(v) else 1.0 for k, v in maxv.to_dict().items()}


def lineage_mean_activity(expressions: pd.DataFrame, sample_info: pd.DataFrame, lineage: str) -> Dict[str, float]:
    if "DepMap_ID" not in expressions.columns:
        raise ValueError("CCLE_expression.csv must contain a 'DepMap_ID' column.")
    if "DepMap_ID" not in sample_info.columns or "lineage" not in sample_info.columns:
        raise ValueError("sample_info.csv must contain columns 'DepMap_ID' and 'lineage'.")
    lineage_ids = list(sample_info.loc[sample_info["lineage"] == lineage, "DepMap_ID"])
    return (
        expressions.loc[expressions["DepMap_ID"].isin(lineage_ids)]
        .drop("DepMap_ID", axis=1)
        .mean()
        .fillna(0.0) # Added .fillna(0.0) here
        .to_dict()
    )

def run_lineage_baseline(
    lineage: str,
    reference_df: pd.DataFrame,
    expressions: pd.DataFrame,
    sample_info: pd.DataFrame,
    estimator: EdgeEstimator,
    num_iter: int = 30,
    exp_thr: float = 0.585,
) -> List[Dict[str, float]]:
    G0 = build_reference_graph(reference_df)
    G0 = prune_graph_to_expression_genes(G0, expressions)
    activity = lineage_mean_activity(expressions, sample_info, lineage)
    nx.set_node_attributes(G0, activity, "activity")

    list_of_graphs = [G0, deepcopy(G0)]
    states: List[Dict[str, float]] = [nx.get_node_attributes(G0, "activity")]

    max_expr = _max_expr_per_gene(expressions)

    for _ in range(num_iter):
        prev = list_of_graphs[-2]
        cur = list_of_graphs[-1]
        for node in cur.nodes:
            estimated_change = 0.0
            weights = 0.0
            for edge in prev.in_edges(node):
                src = edge[0]
                src_act = float(prev.nodes[src].get("activity", 0.0))
                if src_act <= exp_thr:
                    continue
                if prev.edges[edge].get("is_directed", 0) != 0:
                    est = estimator.estimate(src, edge[1], src_act)
                    if est is None:
                        continue
                    conf = float(prev.edges[edge].get("Confidence", 1.0))
                    norm = src_act / max_expr.get(src, 1.0)
                    estimated_change += est * conf * norm
                    weights += conf * norm
            if weights > 0:
                prev_act = float(prev.nodes[node].get("activity", 0.0))
                cur.nodes[node]["activity"] = max(((estimated_change / weights) + prev_act) / 2.0, 0.0)

        list_of_graphs.append(deepcopy(list_of_graphs[-1]))
        states.append(nx.get_node_attributes(list_of_graphs[-2], "activity"))
    return states

def save_baseline(states: List[Dict[str, float]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(states))

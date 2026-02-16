from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Any, List, Tuple
from copy import deepcopy
import json
import numpy as np
import pandas as pd
import networkx as nx

from .estimator import EdgeEstimator
from .mutation import MutationModel, Mutation
from ..graph.reference import build_reference_graph, prune_graph_to_expression_genes, set_activity_from_lineage_mean

@dataclass
class SimulationResult:
    sample_id: str
    lineage: str
    states: List[Dict[str, float]]                    # iteration -> {gene: activity}
    mutated_nodes: List[Tuple[int, Mutation]]         # (iter, mutation)
    isolated_nodes: List[str]
    metadata: Dict[str, Any]

def _max_expr_per_gene(expressions: pd.DataFrame) -> Dict[str, float]:
    df = expressions.drop("DepMap_ID", axis=1) if "DepMap_ID" in expressions.columns else expressions
    maxv = df.max(axis=0, numeric_only=True).replace(0, np.nan)
    return {str(k): float(v) if pd.notna(v) else 1.0 for k, v in maxv.to_dict().items()}

def run_cell_line_simulation(
    depmap_id: str,
    reference_df: pd.DataFrame,
    expressions: pd.DataFrame,
    sample_info: pd.DataFrame,
    estimator: EdgeEstimator,
    mut_model: MutationModel,
    mutation_list: List[Mutation],
    num_iter: int = 30,
    exp_thr: float = 0.585,
    mutations_at: int = 15,
) -> SimulationResult:
    """Run the legacy CCLE simulation (refactored but logic-preserving)."""
    G0 = build_reference_graph(reference_df)
    G0 = prune_graph_to_expression_genes(G0, expressions)
    lineage = set_activity_from_lineage_mean(G0, expressions, sample_info, depmap_id)

    list_of_graphs = [G0, deepcopy(G0)]
    states: List[Dict[str, float]] = [nx.get_node_attributes(G0, "activity")]
    mutated_nodes: List[Tuple[int, Mutation]] = []
    isolated_nodes: List[str] = []

    max_expr = _max_expr_per_gene(expressions)

    for i in range(num_iter):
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
                # legacy: only consider edges with a nonzero directed flag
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

        # legacy: store state after each iteration by copying the graph
        list_of_graphs.append(deepcopy(list_of_graphs[-1]))
        states.append(nx.get_node_attributes(list_of_graphs[-2], "activity"))

        if i == mutations_at:
            # Apply mutations to the graph used for subsequent iterations (legacy: list_of_graphs[-2])
            while mutation_list:
                mut = mutation_list.pop(0)
                effected_edges = mut_model.apply_single_mutation(list_of_graphs[-2], mut)
                if effected_edges != 0:
                    mutated_nodes.append((i, mut))
            isolated_nodes = mut_model.determine_isolated_nodes(list_of_graphs[-2])

    return SimulationResult(
        sample_id=depmap_id,
        lineage=lineage,
        states=states,
        mutated_nodes=mutated_nodes,
        isolated_nodes=isolated_nodes,
        metadata={"num_iter": num_iter, "exp_thr": exp_thr, "mutations_at": mutations_at},
    )

def save_simulation_result(result: SimulationResult, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "sample_id": result.sample_id,
        "lineage": result.lineage,
        "states": result.states,
        "mutated_nodes": result.mutated_nodes,
        "isolated_nodes": result.isolated_nodes,
        "metadata": result.metadata,
    }
    out_path.write_text(json.dumps(payload))

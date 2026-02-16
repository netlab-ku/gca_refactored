from pathlib import Path
import json
import numpy as np
import pandas as pd
import networkx as nx
from copy import deepcopy
from tqdm.notebook import tqdm # Use notebook tqdm for Colab

# gca package imports
from gca.io.loaders import DataStore
from gca.sim.estimator import EdgeEstimator
from gca.sim.mutation import MutationResources, MutationModel
from gca.graph.reference import build_reference_graph, prune_graph_to_expression_genes, set_activity_from_lineage_mean
from gca.modules.extract import ModuleSets  # just the dataclass for clarity


# -----------------------------
# Helpers (copied from the original simulation script)
# -----------------------------
def max_expr_per_gene(expressions: pd.DataFrame) -> dict[str, float]:
    df = expressions.drop(columns=["DepMap_ID"], errors="ignore")
    maxv = df.max(axis=0, numeric_only=True).replace(0, np.nan)
    return {str(k): float(v) if pd.notna(v) else 1.0 for k, v in maxv.to_dict().items()}

def set_edge_on_pre_mutation(G: nx.DiGraph) -> None:
    """Before mutations, mimic legacy 'active directed edge' as ON."""
    for u, v, a in G.edges(data=True):
        a["edge_on"] = (a.get("is_directed", 0) != 0)

def update_edge_on_dynamic(
    G: nx.DiGraph,
    estimator: EdgeEstimator,
    exp_thr: float = 0.585,
) -> None:
    """
    Time-varying edge states after mutations.
    Edge ON depends on current node activities and per-edge estimator threshold.

    Rule (effective for directed edges):
      - require src_act > exp_thr and tgt_act > exp_thr
      - thr = estimator.estimate(src, tgt, src_act)
      - if is_directed ==  1: ON if tgt_act <= thr
      - if is_directed == -1: ON if tgt_act >= thr
      - else: OFF
    """
    # read activities once
    act = nx.get_node_attributes(G, "activity")

    for u, v, a in G.edges(data=True):
        d = a.get("is_directed", 0)
        if d == 0:
            a["edge_on"] = False
            continue

        src_act = float(act.get(u, 0.0))
        tgt_act = float(act.get(v, 0.0))

        if src_act <= exp_thr or tgt_act <= exp_thr:
            a["edge_on"] = False
            continue

        thr = estimator.estimate(u, v, src_act)
        if thr is None:
            a["edge_on"] = False
            continue

        if d == 1:
            a["edge_on"] = (tgt_act <= float(thr))
        elif d == -1:
            a["edge_on"] = (tgt_act >= float(thr))
        else:
            a["edge_on"] = False

def gca_update_step(
    prev: nx.DiGraph,
    cur: nx.DiGraph,
    estimator: EdgeEstimator,
    max_expr: dict[str, float],
    exp_thr: float = 0.585,
    use_edge_on: bool = False,
) -> None:
    """
    One synchronous node-activity update step.
    Matches the refactored engine logic, but can optionally gate edges by 'edge_on'.
    """
    for node in cur.nodes:
        estimated_change = 0.0
        weights = 0.0

        for (src, _) in prev.in_edges(node):
            src_act = float(prev.nodes[src].get("activity", 0.0))
            if src_act <= exp_thr:
                continue

            a = prev.edges[(src, node)]
            if a.get("is_directed", 0) == 0:
                continue

            if use_edge_on and not bool(a.get("edge_on", False)):
                continue

            est = estimator.estimate(src, node, src_act)
            if est is None:
                continue

            conf = float(a.get("Confidence", 1.0))
            norm = src_act / max_expr.get(src, 1.0)
            estimated_change += float(est) * conf * norm
            weights += conf * norm

        if weights > 0:
            prev_act = float(prev.nodes[node].get("activity", 0.0))
            cur.nodes[node]["activity"] = max(((estimated_change / weights) + prev_act) / 2.0, 0.0)

def on_edge_subgraph(G: nx.DiGraph, nodes: set[str] | None = None) -> nx.DiGraph:
    """Return a copy of the subgraph containing only edges with edge_on=True, optionally induced on `nodes`."""
    edges_on = [(u, v) for u, v, a in G.edges(data=True) if bool(a.get("edge_on", False))]
    H = G.edge_subgraph(edges_on).copy()
    if nodes is not None:
        H = H.subgraph(nodes).copy()
    return H

def write_network_tsv(G: nx.DiGraph, out_path: Path) -> None:
    """Write all ON edges with all attributes as a TSV (u,v + attrs)."""
    rows = []
    for u, v, a in G.edges(data=True):
        rows.append({"Interactor 1": u, "Interactor 2": v, **a})
    pd.DataFrame(rows).to_csv(out_path, sep="\t", index=False)

def compute_module_nodes(
    states: list[dict[str, float]],
    baseline_states: list[dict[str, float]],
    mutated_nodes: list[tuple[int, tuple[str, str]]],
    isolated_nodes: list[str],
    exp_thr: float = 0.585,
) -> ModuleSets:
    """Same concept as gca-extract-modules: mutated \u222a isolated \u222a (nodes deviating from baseline)."""
    mutated_genes = {m[1][0] for m in mutated_nodes}  # (t, (gene, protein_change))
    isolated = set(isolated_nodes)

    # gca-affected = any timepoint differs from baseline by > exp_thr
    gca = set()
    n = min(len(states), len(baseline_states))
    genes = set(states[0].keys()).intersection(set(baseline_states[0].keys()))
    for g in genes:
        for t in range(n):
            if abs(float(states[t].get(g, 0.0)) - float(baseline_states[t].get(g, 0.0))) > exp_thr:
                gca.add(g)
                break

    return ModuleSets(mutated=mutated_genes, isolated=isolated, gca_affected=gca)


def run_dynamic_simulation(
    root_path: Path,
    depmap_id: str,
    num_iter: int,
    mutations_at: int,
    exp_thr: float,
    expressions_df: pd.DataFrame,
    reference_df: pd.DataFrame,
    sample_info_df: pd.DataFrame
) -> tuple[set[str], list[dict[str, float]], list[int]]:
    """
    Orchestrates the dynamic GCA simulation, returning module nodes, all states, and on-edge counts.
    """
    # output locations
    out_dir = root_path / "outputs" / "dynamic_edge_run" / depmap_id
    out_dir.mkdir(parents=True, exist_ok=True)

    # -----------------------------
    # Load data/resources via DataStore
    # -----------------------------
    ds = DataStore(root_path)

    expressions = expressions_df  # Use passed DataFrame
    sample_info = sample_info_df  # Use passed DataFrame
    reference_df = reference_df # Use passed DataFrame

    # estimator.json
    estimator = EdgeEstimator(mapping=ds.estimator_dict("estimator.json"))

    # mutation resources + model
    resources = MutationResources(
        effective_mutations=ds.effective_mutations("Effective_mutations.csv"),
        in_complexes=ds.in_complexes("In_complexes.csv"),
        in_pathways=ds.in_pathways("In_pathways.csv"),
    )
    mut_model = MutationModel(resources)

    # curate this sample's mutation list (legacy behavior: intersect with effective mutations list)
    ccle_mut = ds.ccle_mutations()
    mutation_list = mut_model.curate_ccle_mutations(ccle_mut, depmap_id)

    # -----------------------------
    # Build graph + init activities (lineage mean)
    # -----------------------------
    G0 = build_reference_graph(reference_df)
    G0 = prune_graph_to_expression_genes(G0, expressions)
    lineage = set_activity_from_lineage_mean(G0, expressions, sample_info, depmap_id)

    max_expr = max_expr_per_gene(expressions)

    # We use the legacy 2-graph synchronous update style
    graphs = [G0, deepcopy(G0)]
    states = [nx.get_node_attributes(G0, "activity")]
    mutated_nodes = []
    isolated_nodes = []

    # Track ON edges each iteration (counts + optional deltas)
    on_edge_counts = []

    # -----------------------------
    # Run simulation
    # -----------------------------
    for t in tqdm(range(num_iter), desc="Running dynamic simulation iterations"):
        prev = graphs[-2]
        cur = graphs[-1]

        # Edge states
        if t < mutations_at:
            # before mutation, define ON as "directed edge exists"
            set_edge_on_pre_mutation(prev)
            use_edge_on = False  # keep legacy behavior pre-mutation
        else:
            # after mutation, update edge_on dynamically each iteration
            update_edge_on_dynamic(prev, estimator, exp_thr=exp_thr)
            use_edge_on = True   # now node updates use only ON edges

        # (optional) record ON edges
        on_edges_t = [(u, v) for u, v, a in prev.edges(data=True) if bool(a.get("edge_on", False))]
        on_edge_counts.append(len(on_edges_t))

        # Update node activities
        gca_update_step(prev, cur, estimator, max_expr, exp_thr=exp_thr, use_edge_on=use_edge_on)

        # Store state (legacy pattern: copy cur to new, and snapshot prev after update)
        graphs.append(deepcopy(graphs[-1]))
        states.append(nx.get_node_attributes(graphs[-2], "activity"))

        # Apply mutations exactly at t==MUTATIONS_AT (same timing as package engine)
        # This means the state at t==MUTATIONS_AT is "pre-mutation steady state".
        if t == mutations_at:
            # Apply all curated effective mutations to the graph used for subsequent iterations (prev = graphs[-2])
            # NOTE: apply to graphs[-2] so the next iteration sees mutated edges.
            while mutation_list:
                mut = mutation_list.pop(0)
                n_inactivated = mut_model.apply_single_mutation(graphs[-2], mut)
                if n_inactivated != 0:
                    mutated_nodes.append((t, mut))
            isolated_nodes = mut_model.determine_isolated_nodes(graphs[-2])

    # -----------------------------
    # Load baseline states for this lineage (from outputs/baselines/<lineage>.json)
    # -----------------------------
    baseline_path = root_path / "outputs" / "baselines" / f"{lineage}.json"
    if not baseline_path.exists():
        raise FileNotFoundError(
            f"Missing baseline for lineage '{lineage}'. Expected: {baseline_path}\n"
            f"Run: gca baseline  (or generate baseline states first)."
        )
    baseline_payload = json.loads(baseline_path.read_text())
    baseline_states = baseline_payload # Corrected: baseline_payload is already the list of states

    # -----------------------------
    # Compute module nodes (mutated \u222a isolated \u222a gca_affected)
    # -----------------------------
    module_sets = compute_module_nodes(states, baseline_states, mutated_nodes, isolated_nodes, exp_thr=exp_thr)
    module_nodes = module_sets.union()

    # -----------------------------
    # Export ON-edge subnetworks per iteration (dynamic) (for last frame)
    # -----------------------------
    G_last = graphs[-2]
    update_edge_on_dynamic(G_last, estimator, exp_thr=exp_thr) # Ensure edge_on computed for the graph we are exporting
    G_on_module_last = on_edge_subgraph(G_last, nodes=module_nodes)
    write_network_tsv(G_on_module_last, out_dir / "module_ON_edges_last.tsv")

    # Also save module node list (two columns optional if you later supply specificity)
    with (out_dir / "module_nodes.txt").open("w") as f:
        for g in sorted(module_nodes):
            f.write(f"{g}\n")

    # Save edge-on counts per iteration
    pd.DataFrame({"t": list(range(num_iter)), "n_on_edges": on_edge_counts}).to_csv(out_dir / "on_edge_counts.tsv", sep="\t", index=False)

    print("Done.")
    print("Lineage:", lineage)
    print("Module nodes:", len(module_nodes))
    print("Exported ON-edge module network:", out_dir / "module_ON_edges_last.tsv")
    print("Saved ON-edge counts:", out_dir / "on_edge_counts.tsv")


    # NEW SECTION: Export Module ON Edges per Iteration from t=14 to NUM_ITER-1
    print("\n--- Exporting module ON-edge subnetworks per iteration (dynamic) ---")
    for t_loop_idx in range(mutations_at - 1, num_iter):
        time_point_1_indexed = t_loop_idx + 1
        graph_at_t_point = deepcopy(graphs[time_point_1_indexed])
        activities_at_t_point = states[time_point_1_indexed]

        nx.set_node_attributes(graph_at_t_point, activities_at_t_point, "activity")

        if t_loop_idx < mutations_at:
            set_edge_on_pre_mutation(graph_at_t_point)
        else:
            update_edge_on_dynamic(graph_at_t_point, estimator, exp_thr=exp_thr)

        subgraph_on_module = on_edge_subgraph(graph_at_t_point, nodes=module_nodes)

        output_filename = out_dir / f"module_ON_edges_iter_{time_point_1_indexed}.tsv"
        write_network_tsv(subgraph_on_module, output_filename)
        print(f"Wrote module ON-edge network for time point {time_point_1_indexed}: {len(subgraph_on_module.edges)} edges and {len(subgraph_on_module.nodes)} nodes")

    print("Done exporting all dynamic module ON-edge subnetworks.")

    return module_nodes, states, on_edge_counts

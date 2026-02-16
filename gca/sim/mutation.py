from __future__ import annotations
from dataclasses import dataclass
from typing import List, Tuple, Dict, Set, Optional
from copy import deepcopy
import random
import numpy as np
import pandas as pd
import networkx as nx

Mutation = Tuple[str, str]  # (Hugo_Symbol, Protein_Change)

@dataclass
class MutationResources:
    """Preprocessed tables required for mutation application."""
    effective_mutations: pd.DataFrame
    in_complexes: pd.DataFrame
    in_pathways: pd.DataFrame

    def __post_init__(self):
        required = {"Hugo_Symbol", "Protein_Change", "effected_aa", "effected_interaction"}
        missing = required - set(self.effective_mutations.columns)
        if missing:
            raise ValueError(f"Effective_mutations.csv missing columns: {sorted(missing)}")

@dataclass
class MutationModel:
    resources: MutationResources
    rng_seed: int = 42

    def __post_init__(self):
        self._rng = random.Random(self.rng_seed)
        em = self.resources.effective_mutations
        self.mutation_effects: List[Mutation] = list(zip(list(em["Hugo_Symbol"]), list(em["Protein_Change"])))
        self.effected_interaction: List[object] = list(em["effected_interaction"])
        # dict maps gene -> 'a;b;c' string
        self.in_complexes: Dict[str, str] = dict(zip(self.resources.in_complexes["Hugo_Symbol"],
                                                     self.resources.in_complexes["Complexes"]))
        self.in_pathways: Dict[str, str] = dict(zip(self.resources.in_pathways["Hugo_Symbol"],
                                                    self.resources.in_pathways["Pathways"]))

    def curate_ccle_mutations(self, ccle_mutations: pd.DataFrame, depmap_id: str) -> List[Mutation]:
        """Legacy behavior: intersect sample mutations with effective mutation list."""
        # expected cols: DepMap_ID, Hugo_Symbol, Protein_Change
        req = {"DepMap_ID", "Hugo_Symbol", "Protein_Change"}
        missing = req - set(ccle_mutations.columns)
        if missing:
            raise ValueError(f"CCLE_mutations.csv missing columns: {sorted(missing)}")
        m = ccle_mutations.loc[ccle_mutations["DepMap_ID"] == depmap_id, ["Hugo_Symbol", "Protein_Change"]]
        all_mut = list(zip(list(m["Hugo_Symbol"]), list(m["Protein_Change"])))
        all_mut = list(set(all_mut).intersection(set(self.mutation_effects)))
        return all_mut

    @staticmethod
    def determine_isolated_nodes(G: nx.DiGraph) -> List[str]:
        isolated = []
        for node in G.nodes:
            has_effective = False
            for edge in list(G.out_edges(node)) + list(G.in_edges(node)):
                attrs = G.edges[edge]
                if attrs.get("is_directed", 0) != 0 or attrs.get("BIOGRID", False) or attrs.get("pathway", False) or attrs.get("complex", False):
                    has_effective = True
                    break
            if not has_effective:
                isolated.append(node)
        return isolated

    def apply_single_mutation(self, G: nx.DiGraph, mutation: Mutation, randomize: bool = False) -> int:
        """Port of legacy apply_single_mutation with explicit dependencies.

        Returns the number of edges inactivated (counter in legacy).
        """
        effected_paths_comps: List[Set[str]] = []
        effected: List[str] = []
        counter = 0

        if mutation[0] not in G.nodes:
            return 0
        if mutation not in self.mutation_effects:
            return 0

        em = self.resources.effective_mutations
        idx = self.mutation_effects.index(mutation)

        # deleterious?
        if int(em["effected_aa"].iloc[idx]) != -1:
            return 0

        if randomize:
            mutation = (self._rng.choice(list(G.nodes)), mutation[1])

        # --- first cycle: outgoing edges of mutated gene ---
        if pd.notna(self.effected_interaction[idx]):
            neighs = str(self.effected_interaction[idx]).split(";")
        else:
            neighs = []

        for edge in list(G.out_edges(mutation[0])):
            # candidate if effective
            if G.edges[edge].get("is_directed", 0) != 0 or G.edges[edge].get("BIOGRID", False) or                G.edges[edge].get("pathway", False) or G.edges[edge].get("complex", False):
                # if mutation affects specific neighbor, restrict
                if neighs and edge[1] not in neighs:
                    continue

                # determine common complexes/pathways for this broken edge
                src_complexes = set(self.in_complexes.get(mutation[0], "").split(";")) if mutation[0] in self.in_complexes else set()
                tgt_complexes = set(self.in_complexes.get(edge[1], "").split(";")) if edge[1] in self.in_complexes else set()
                common_complexes = src_complexes.intersection(tgt_complexes)

                src_pathways = set(self.in_pathways.get(mutation[0], "").split(";")) if mutation[0] in self.in_pathways else set()
                tgt_pathways = set(self.in_pathways.get(edge[1], "").split(";")) if edge[1] in self.in_pathways else set()
                common_pathways = src_pathways.intersection(tgt_pathways)

                effected_paths_comps.append(set(list(common_complexes) + list(common_pathways)))
                effected.append(edge[1])

                # inactivate edge in both directions by setting attributes to neutral
                nx.set_edge_attributes(G, {edge: 0}, "is_directed")
                nx.set_edge_attributes(G, {edge: False}, "BIOGRID")
                nx.set_edge_attributes(G, {edge: False}, "pathway")
                nx.set_edge_attributes(G, {edge: False}, "complex")

                reverse_edge = (edge[1], edge[0])
                if reverse_edge in G.edges:
                    nx.set_edge_attributes(G, {reverse_edge: 0}, "is_directed")
                    nx.set_edge_attributes(G, {reverse_edge: False}, "BIOGRID")
                    nx.set_edge_attributes(G, {reverse_edge: False}, "pathway")
                    nx.set_edge_attributes(G, {reverse_edge: False}, "complex")

        sources: List[List[str]] = [[i] for i in effected]
        counter = len(effected)

        # --- downstream propagation ---
        while len(np.array(deepcopy(sources), dtype=object).flatten()) != 0:
            new_sources: List[List[str]] = [[] for _ in range(len(effected))]
            for t, source_group in enumerate(sources):
                for s_node in source_group:
                    for edge in list(G.out_edges(s_node)):
                        attrs = G.edges[edge]
                        if attrs.get("is_directed", 0) != 0 or attrs.get("BIOGRID", False) or attrs.get("pathway", False) or attrs.get("complex", False):
                            # only propagate if shares pathway/complex with the initial broken edge
                            s_complexes = set(self.in_complexes.get(s_node, "").split(";")) if s_node in self.in_complexes else set()
                            t_complexes = set(self.in_complexes.get(edge[1], "").split(";")) if edge[1] in self.in_complexes else set()
                            common_complexes = s_complexes.intersection(t_complexes)

                            s_pathways = set(self.in_pathways.get(s_node, "").split(";")) if s_node in self.in_pathways else set()
                            t_pathways = set(self.in_pathways.get(edge[1], "").split(";")) if edge[1] in self.in_pathways else set()
                            common_pathways = s_pathways.intersection(t_pathways)

                            common = set(list(common_complexes) + list(common_pathways))
                            if len(common.intersection(effected_paths_comps[t])) == 0:
                                continue

                            # inactivate this edge
                            nx.set_edge_attributes(G, {edge: 0}, "is_directed")
                            nx.set_edge_attributes(G, {edge: False}, "BIOGRID")
                            nx.set_edge_attributes(G, {edge: False}, "pathway")
                            nx.set_edge_attributes(G, {edge: False}, "complex")

                            rev = (edge[1], edge[0])
                            if rev in G.edges:
                                nx.set_edge_attributes(G, {rev: 0}, "is_directed")
                                nx.set_edge_attributes(G, {rev: False}, "BIOGRID")
                                nx.set_edge_attributes(G, {rev: False}, "pathway")
                                nx.set_edge_attributes(G, {rev: False}, "complex")

                            new_sources[t].append(edge[1])
                            counter += 1
            sources = new_sources

        return counter

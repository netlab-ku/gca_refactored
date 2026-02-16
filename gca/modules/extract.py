from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Any, Set, Tuple, List
import json

@dataclass(frozen=True)
class ModuleSets:
    mutated: Set[str]
    isolated: Set[str]
    gca_affected: Set[str]

    def union(self) -> Set[str]:
        return set(self.mutated) | set(self.isolated) | set(self.gca_affected)

def load_simulation(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text())

def load_baseline(path: Path) -> List[Dict[str, float]]:
    return json.loads(path.read_text())

def extract_modules(sim: Dict[str, Any], baseline_states: List[Dict[str, float]], exp_thr: float = 0.585) -> ModuleSets:
    """Compute (mutated, isolated, gca_affected) node sets vs baseline."""
    mutated_nodes = sim.get("mutated_nodes", [])
    # mutated_nodes stored as [(iter, (gene, protein_change)), ...]
    mutated_genes = {m[1][0] if isinstance(m[1], (list, tuple)) else m[1].split(",")[0] for m in mutated_nodes}

    isolated = set(sim.get("isolated_nodes") or [])

    states = sim["states"]
    # gca affected: any gene where |with - without| > exp_thr at any iteration
    gca = set()
    # guard length mismatch
    n = min(len(states), len(baseline_states))
    if n == 0:
        return ModuleSets(mutated=mutated_genes, isolated=isolated, gca_affected=set())

    genes = states[0].keys()
    for g in genes:
        for i in range(n):
            if g not in baseline_states[i] or g not in states[i]:
                continue
            if abs(float(baseline_states[i][g]) - float(states[i][g])) > exp_thr:
                gca.add(g)
                break

    return ModuleSets(mutated=mutated_genes, isolated=isolated, gca_affected=gca)

def write_module_file(module_nodes: Set[str], out_path: Path, specificity: Dict[str, float] | None = None) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        for gene in sorted(module_nodes):
            if specificity and gene in specificity:
                f.write(f"{gene}\t{specificity[gene]}\n")
            else:
                f.write(f"{gene}\n")

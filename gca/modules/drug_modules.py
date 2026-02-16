from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Set, List, Tuple
import pandas as pd

def read_module_genes(path: Path) -> Set[str]:
    genes = set()
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        genes.add(line.split()[0])
    return genes

def majority_nodes(modules: List[Set[str]]) -> Set[str]:
    if not modules:
        return set()
    counts: Dict[str, int] = {}
    for m in modules:
        for g in m:
            counts[g] = counts.get(g, 0) + 1
    threshold = len(modules) / 2.0
    return {g for g,c in counts.items() if c > threshold}

def build_drug_modules(
    sorted_drugs: pd.DataFrame,
    cell_line_modules_dir: Path,
) -> Dict[str, Dict[str, Set[str]]]:
    """Return dict: DRUG_ID -> { 'sensitive': set, 'resistant': set } for unique majority nodes."""
    req = {"DRUG_ID", "DepMap_ID", "Z_SCORE"}
    missing = req - set(sorted_drugs.columns)
    if missing:
        raise ValueError(f"sorted_drugs.csv missing columns: {sorted(missing)}")

    out: Dict[str, Dict[str, Set[str]]] = {}
    for drug_id, df in sorted_drugs.groupby("DRUG_ID"):
        sens_ids = list(df.loc[df["Z_SCORE"] < 0, "DepMap_ID"])
        res_ids  = list(df.loc[df["Z_SCORE"] > 0, "DepMap_ID"])

        sens_modules = []
        for cid in sens_ids:
            p = cell_line_modules_dir / f"{cid}.txt"
            if p.exists():
                sens_modules.append(read_module_genes(p))
        res_modules = []
        for cid in res_ids:
            p = cell_line_modules_dir / f"{cid}.txt"
            if p.exists():
                res_modules.append(read_module_genes(p))

        sens_major = majority_nodes(sens_modules)
        res_major = majority_nodes(res_modules)

        out[str(drug_id)] = {
            "sensitive": sens_major - res_major,
            "resistant": res_major - sens_major,
        }
    return out

def write_drug_modules(drug_modules: Dict[str, Dict[str, Set[str]]], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for drug_id, d in drug_modules.items():
        for label in ("sensitive", "resistant"):
            p = out_dir / f"{drug_id}{label}.txt"
            with p.open("w") as f:
                for gene in sorted(d[label]):
                    f.write(f"{gene}\n")

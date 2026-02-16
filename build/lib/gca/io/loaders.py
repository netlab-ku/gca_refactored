from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Any
import json
import pandas as pd

@dataclass
class DataStore:
    """Lazy-loading access to on-disk artifacts.

    This removes import-time CSV loads and makes it easy to validate inputs.
    """
    root: Path

    # ---------- raw data ----------
    def ccle_expression(self) -> pd.DataFrame:
        return pd.read_csv(self.root / "raw_data" / "CCLE_expression.csv", low_memory=False)

    def ccle_mutations(self) -> pd.DataFrame:
        return pd.read_csv(self.root / "raw_data" / "CCLE_mutations.csv", low_memory=False)

    def tcga_mutations(self) -> pd.DataFrame:
        return pd.read_csv(self.root / "raw_data" / "data_mutations.txt", sep="\t", low_memory=False)

    def sorted_drugs(self) -> pd.DataFrame:
        return pd.read_csv(self.root / "sorted_drugs.csv", low_memory=False)

    # ---------- processed artifacts ----------
    def effective_mutations(self, filename: str = "Effective_mutations.csv") -> pd.DataFrame:
        return pd.read_csv(self.root / filename, low_memory=False)

    def in_complexes(self, filename: str = "In_complexes.csv") -> pd.DataFrame:
        return pd.read_csv(self.root / filename, low_memory=False)

    def in_pathways(self, filename: str = "In_pathways.csv") -> pd.DataFrame:
        return pd.read_csv(self.root / filename, low_memory=False)

    def estimator_dict(self, filename: str = "estimator.json") -> Dict[str, Any]:
        with open(self.root / filename, "r") as f:
            return json.load(f)

    def reference(self, filename: str = "Reference.csv") -> pd.DataFrame:
        return pd.read_csv(self.root / filename, low_memory=False)

    # ---------- helpers ----------
    def ensure_dirs(self, *relative_dirs: str) -> None:
        for d in relative_dirs:
            (self.root / d).mkdir(parents=True, exist_ok=True)

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Any
import json
import logging
import sys

import pandas as pd

log = logging.getLogger(__name__)


class DataFileNotFoundError(FileNotFoundError):
    """Raised when a required data file is missing, with guidance on how to fix it."""


def _require_file(path: Path, hint: str = "") -> Path:
    """Check that *path* exists and return it, or raise with an actionable message."""
    if not path.exists():
        msg = f"Required data file not found: {path}"
        if hint:
            msg += f"\n  Hint: {hint}"
        raise DataFileNotFoundError(msg)
    return path


@dataclass
class DataStore:
    """Lazy-loading access to on-disk artifacts.

    Every accessor validates that the file exists before reading and gives an
    actionable error message when something is missing.
    """
    root: Path

    # ---------- raw data ----------
    def ccle_expression(self) -> pd.DataFrame:
        p = _require_file(
            self.root / "raw_data" / "CCLE_expression.csv",
            "Download CCLE_expression.csv from DepMap and place it in raw_data/",
        )
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def ccle_mutations(self) -> pd.DataFrame:
        p = _require_file(
            self.root / "raw_data" / "CCLE_mutations.csv",
            "Download CCLE_mutations.csv from DepMap and place it in raw_data/",
        )
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def tcga_mutations(self) -> pd.DataFrame:
        p = _require_file(
            self.root / "raw_data" / "data_mutations.txt",
            "Download data_mutations.txt (TCGA) and place it in raw_data/",
        )
        log.debug("Loading %s", p)
        return pd.read_csv(p, sep="\t", low_memory=False)

    def sorted_drugs(self) -> pd.DataFrame:
        p = _require_file(self.root / "sorted_drugs.csv")
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    # ---------- processed artifacts ----------
    def effective_mutations(self, filename: str = "Effective_mutations.csv") -> pd.DataFrame:
        p = _require_file(self.root / filename)
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def in_complexes(self, filename: str = "In_complexes.csv") -> pd.DataFrame:
        p = _require_file(self.root / filename)
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def in_pathways(self, filename: str = "In_pathways.csv") -> pd.DataFrame:
        p = _require_file(self.root / filename)
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def estimator_dict(self, filename: str = "estimator.json") -> Dict[str, Any]:
        p = _require_file(self.root / filename)
        log.debug("Loading %s", p)
        with open(p, "r") as f:
            return json.load(f)

    def reference(self, filename: str = "Reference.csv") -> pd.DataFrame:
        p = _require_file(self.root / filename)
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    def sample_info(self) -> pd.DataFrame:
        p = _require_file(
            self.root / "raw_data" / "sample_info.csv",
            "Download sample_info.csv from DepMap and place it in raw_data/",
        )
        log.debug("Loading %s", p)
        return pd.read_csv(p, low_memory=False)

    # ---------- helpers ----------
    def ensure_dirs(self, *relative_dirs: str) -> None:
        for d in relative_dirs:
            (self.root / d).mkdir(parents=True, exist_ok=True)

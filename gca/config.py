from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import json
import os
from typing import Any, Dict, Optional


@dataclass(frozen=True)
class Paths:
    """Centralized filesystem layout."""
    root: Path
    raw_data: Path
    outputs: Path

    @staticmethod
    def from_root(root: Path, raw_data: str = "raw_data", outputs: str = "outputs") -> "Paths":
        return Paths(root=root, raw_data=root / raw_data, outputs=root / outputs)


@dataclass(frozen=True)
class SimConfig:
    iterations: int = 30
    mutations_at: int = 15
    exp_thr: float = 0.585
    n_jobs: int = -1
    seed: int = 42


@dataclass(frozen=True)
class Config:
    paths: Paths
    sim: SimConfig = SimConfig()

    @staticmethod
    def load(path: Path) -> "Config":
        """Load config from a JSON file.

        Example JSON::

            {
              "paths": {"root": ".", "raw_data": "raw_data", "outputs": "outputs"},
              "sim":   {"iterations": 30, "mutations_at": 15, "exp_thr": 0.585, "seed": 42}
            }
        """
        try:
            obj = json.loads(path.read_text())
        except json.JSONDecodeError as exc:
            raise SystemExit(f"Error: config file {path} is not valid JSON: {exc}") from exc

        root = Path(obj.get("paths", {}).get("root", ".")).resolve()
        raw_data = obj.get("paths", {}).get("raw_data", "raw_data")
        outputs = obj.get("paths", {}).get("outputs", "outputs")
        sim_obj = obj.get("sim", {})
        sim = SimConfig(
            iterations=int(sim_obj.get("iterations", 30)),
            mutations_at=int(sim_obj.get("mutations_at", 15)),
            exp_thr=float(sim_obj.get("exp_thr", 0.585)),
            n_jobs=int(sim_obj.get("n_jobs", -1)),
            seed=int(sim_obj.get("seed", 42)),
        )
        return Config(paths=Paths.from_root(root, raw_data=raw_data, outputs=outputs), sim=sim)

    @staticmethod
    def default(root: Path) -> "Config":
        """Return a default config rooted at *root*."""
        return Config(paths=Paths.from_root(root))

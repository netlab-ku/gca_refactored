from __future__ import annotations
from dataclasses import dataclass
from typing import Any, Dict, Optional
import numpy as np

@dataclass(frozen=True)
class EdgeEstimator:
    """Lightweight wrapper around estimator.json.

    estimator.json is expected to map 'SRC_TGT' -> { '0': value0, '1': value1, ... }.
    We match the legacy behavior: linear interpolation between integer bins, and clamp to max bin.
    """
    mapping: Dict[str, Dict[str, float]]

    def estimate(self, src: str, tgt: str, src_activity: float) -> Optional[float]:
        key = f"{src}_{tgt}"
        if key not in self.mapping:
            return None

        exact = float(src_activity)
        lo = int(exact)
        per_edge = self.mapping[key]
        try:
            lower = float(per_edge[str(lo)])
            upper = float(per_edge[str(lo + 1)])
            return (exact - lo) * (upper - lower) + lower
        except KeyError:
            # clamp to the max available bin
            max_bin = int(np.max(np.array(list(per_edge.keys()), dtype=int)))
            return float(per_edge[str(max_bin)])

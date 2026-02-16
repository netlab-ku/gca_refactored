from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path
from typing import List

import pandas as pd

from .io.loaders import DataStore, DataFileNotFoundError
from .config import Config, Paths, SimConfig
from .sim.estimator import EdgeEstimator
from .sim.mutation import MutationResources, MutationModel
from .sim.engine import run_cell_line_simulation, save_simulation_result
from .sim.baseline import run_lineage_baseline, save_baseline
from .modules.extract import load_simulation, load_baseline, extract_modules, write_module_file
from .modules.drug_modules import build_drug_modules, write_drug_modules

log = logging.getLogger("gca")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _setup_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    root_logger = logging.getLogger("gca")
    root_logger.setLevel(level)
    root_logger.addHandler(handler)


def _resolve_config(args: argparse.Namespace) -> Config:
    """Build a Config from --config file or --root flag."""
    if getattr(args, "config", None):
        cfg_path = Path(args.config).resolve()
        if not cfg_path.exists():
            log.error("Config file not found: %s", cfg_path)
            raise SystemExit(1)
        cfg = Config.load(cfg_path)
        log.debug("Loaded config from %s", cfg_path)
        return cfg
    return Config.default(Path(args.root).resolve())


def _require_outputs(root: Path) -> None:
    """Validate that `gca init` has been run."""
    outputs = root / "outputs"
    if not outputs.exists():
        log.error("outputs/ directory not found. Please run 'gca init' first.")
        raise SystemExit(1)


def _require_baselines(root: Path) -> None:
    """Validate that baselines exist."""
    baselines_dir = root / "outputs" / "baselines"
    if not baselines_dir.exists() or not any(baselines_dir.glob("*.json")):
        log.error(
            "No baseline files found in outputs/baselines/. "
            "Please run 'gca baseline' first."
        )
        raise SystemExit(1)


def _require_simulations(root: Path) -> None:
    """Validate that simulations exist."""
    sim_dir = root / "outputs" / "simulations" / "cell_line"
    if not sim_dir.exists() or not any(sim_dir.glob("*.json")):
        log.error(
            "No simulation files found in outputs/simulations/cell_line/. "
            "Please run 'gca simulate-cell-line' first."
        )
        raise SystemExit(1)


def _require_cell_line_modules(root: Path) -> None:
    """Validate that cell-line modules exist."""
    mod_dir = root / "outputs" / "modules" / "cell_line"
    if not mod_dir.exists() or not any(mod_dir.glob("*.txt")):
        log.error(
            "No cell-line module files found in outputs/modules/cell_line/. "
            "Please run 'gca extract-modules' first."
        )
        raise SystemExit(1)


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def cmd_init(args: argparse.Namespace) -> None:
    cfg = _resolve_config(args)
    root = cfg.paths.root
    ds = DataStore(root)
    ds.ensure_dirs(
        "outputs/simulations/cell_line",
        "outputs/baselines",
        "outputs/modules/cell_line",
        "outputs/modules/drug",
    )
    log.info("Created outputs/ structure under: %s", root)


def cmd_baseline(args: argparse.Namespace) -> None:
    cfg = _resolve_config(args)
    root = cfg.paths.root
    _require_outputs(root)
    ds = DataStore(root)

    log.info("Loading reference data ...")
    ref = ds.reference()
    expr = ds.ccle_expression()
    info = ds.sample_info()
    estimator = EdgeEstimator(ds.estimator_dict())

    lineages: List[str]
    if args.lineage:
        lineages = [args.lineage]
    else:
        lineages = sorted(set(info["lineage"].dropna().astype(str)))

    total = len(lineages)
    log.info("Computing baselines for %d lineage(s) ...", total)

    for idx, lin in enumerate(lineages, 1):
        log.info("[%d/%d] Baseline: %s", idx, total, lin)
        states = run_lineage_baseline(
            lineage=lin,
            reference_df=ref,
            expressions=expr,
            sample_info=info,
            estimator=estimator,
            num_iter=args.iterations,
            exp_thr=args.exp_thr,
        )
        out_path = root / "outputs" / "baselines" / f"{lin}.json"
        save_baseline(states, out_path)
        log.info("  -> %s", out_path)

    log.info("Done. %d baseline(s) written.", total)


def cmd_sim_cell_line(args: argparse.Namespace) -> None:
    cfg = _resolve_config(args)
    root = cfg.paths.root
    _require_outputs(root)
    _require_baselines(root)
    ds = DataStore(root)

    log.info("Loading reference data ...")
    ref = ds.reference()
    expr = ds.ccle_expression()
    info = ds.sample_info()
    ccle_mut = ds.ccle_mutations()
    estimator = EdgeEstimator(ds.estimator_dict())

    resources = MutationResources(
        effective_mutations=ds.effective_mutations(),
        in_complexes=ds.in_complexes(),
        in_pathways=ds.in_pathways(),
    )
    mut_model = MutationModel(resources, rng_seed=args.seed)

    if args.depmap_id:
        depmap_ids = [args.depmap_id]
    else:
        drugs = ds.sorted_drugs()
        depmap_ids = sorted(set(drugs["DepMap_ID"]))

    total = len(depmap_ids)
    log.info("Simulating %d cell line(s) ...", total)

    for idx, depmap_id in enumerate(depmap_ids, 1):
        log.info("[%d/%d] Simulating: %s", idx, total, depmap_id)
        muts = mut_model.curate_ccle_mutations(ccle_mut, depmap_id)
        result = run_cell_line_simulation(
            depmap_id=depmap_id,
            reference_df=ref,
            expressions=expr,
            sample_info=info,
            estimator=estimator,
            mut_model=mut_model,
            mutation_list=list(muts),
            num_iter=args.iterations,
            exp_thr=args.exp_thr,
            mutations_at=args.mutations_at,
        )
        out_path = root / "outputs" / "simulations" / "cell_line" / f"{depmap_id}.json"
        save_simulation_result(result, out_path)
        log.info("  -> %s", out_path)

    log.info("Done. %d simulation(s) written.", total)


def cmd_extract_modules(args: argparse.Namespace) -> None:
    cfg = _resolve_config(args)
    root = cfg.paths.root
    _require_outputs(root)
    _require_simulations(root)
    _require_baselines(root)

    sim_dir = root / "outputs" / "simulations" / "cell_line"
    out_dir = root / "outputs" / "modules" / "cell_line"
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.depmap_id:
        sim_files = [sim_dir / f"{args.depmap_id}.json"]
        if not sim_files[0].exists():
            log.error("Simulation file not found: %s", sim_files[0])
            raise SystemExit(1)
    else:
        sim_files = sorted(sim_dir.glob("*.json"))

    total = len(sim_files)
    log.info("Extracting modules from %d simulation(s) ...", total)

    for idx, sf in enumerate(sim_files, 1):
        sim = load_simulation(sf)
        lineage = sim["lineage"]
        baseline_path = root / "outputs" / "baselines" / f"{lineage}.json"
        if not baseline_path.exists():
            log.error(
                "Missing baseline for lineage '%s': %s\n"
                "  Run: gca baseline --lineage %s",
                lineage, baseline_path, lineage,
            )
            raise SystemExit(1)
        baseline = load_baseline(baseline_path)
        mods = extract_modules(sim, baseline_states=baseline, exp_thr=args.exp_thr)
        module_nodes = mods.union()
        out_path = out_dir / f"{sim['sample_id']}.txt"
        write_module_file(module_nodes, out_path)
        log.info("[%d/%d] %s -> %s (%d nodes)", idx, total, sf.stem, out_path.name, len(module_nodes))

    log.info("Done. %d module file(s) written.", total)


def cmd_build_drug_modules(args: argparse.Namespace) -> None:
    cfg = _resolve_config(args)
    root = cfg.paths.root
    _require_outputs(root)
    _require_cell_line_modules(root)
    ds = DataStore(root)

    log.info("Loading sorted_drugs.csv ...")
    drugs = ds.sorted_drugs()
    cell_line_modules_dir = root / "outputs" / "modules" / "cell_line"
    drug_mods = build_drug_modules(drugs, cell_line_modules_dir)
    out_dir = root / "outputs" / "modules" / "drug"
    write_drug_modules(drug_mods, out_dir)
    log.info("Done. Drug modules written to: %s", out_dir)


# ---------------------------------------------------------------------------
# CLI argument parser
# ---------------------------------------------------------------------------

def main() -> None:
    p = argparse.ArgumentParser(
        prog="gca",
        description=(
            "Graph-based Cellular Automata (GCA) pipeline.\n\n"
            "Simulates cellular automata on protein-interaction networks to model\n"
            "cancer cell lines and predict drug sensitivity/resistance."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--root", default=".", help="Repository root directory (default: current dir)")
    p.add_argument("--config", default=None, help="Path to a JSON config file (overrides --root and defaults)")
    p.add_argument("-v", "--verbose", action="store_true", help="Enable debug logging")
    sub = p.add_subparsers(dest="cmd", required=True, metavar="COMMAND")

    # -- init ---------------------------------------------------------------
    sp = sub.add_parser("init", help="Create the outputs/ directory structure")
    sp.set_defaults(func=cmd_init)

    # -- baseline -----------------------------------------------------------
    sp = sub.add_parser(
        "baseline",
        help="Compute lineage baselines (no-mutation simulation runs)",
        description=(
            "Run GCA simulation without mutations for each cell-line lineage.\n"
            "Results are saved to outputs/baselines/<lineage>.json."
        ),
    )
    sp.add_argument("--lineage", default=None, help="Run only this lineage (default: all)")
    sp.add_argument("--iterations", type=int, default=30, help="Number of simulation iterations (default: 30)")
    sp.add_argument(
        "--exp-thr", type=float, default=0.585,
        help="Expression threshold: edges from genes with activity <= this value are ignored (default: 0.585)",
    )
    sp.set_defaults(func=cmd_baseline)

    # -- simulate-cell-line -------------------------------------------------
    sp = sub.add_parser(
        "simulate-cell-line",
        help="Run cell-line simulations with mutations",
        description=(
            "Run GCA simulation with mutations applied at a specific iteration.\n"
            "Results are saved to outputs/simulations/cell_line/<DepMap_ID>.json."
        ),
    )
    sp.add_argument("--depmap-id", default=None, help="Simulate only this DepMap ID (default: all in sorted_drugs.csv)")
    sp.add_argument("--iterations", type=int, default=30, help="Number of simulation iterations (default: 30)")
    sp.add_argument(
        "--mutations-at", type=int, default=15,
        help="Iteration at which mutations are applied (default: 15)",
    )
    sp.add_argument(
        "--exp-thr", type=float, default=0.585,
        help="Expression threshold (default: 0.585)",
    )
    sp.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility (default: 42)")
    sp.set_defaults(func=cmd_sim_cell_line)

    # -- extract-modules ----------------------------------------------------
    sp = sub.add_parser(
        "extract-modules",
        help="Extract module gene sets from simulation results",
        description=(
            "Identify mutated, isolated, and GCA-affected genes for each cell line.\n"
            "Results are saved to outputs/modules/cell_line/<DepMap_ID>.txt."
        ),
    )
    sp.add_argument("--depmap-id", default=None, help="Extract for only this DepMap ID (default: all)")
    sp.add_argument(
        "--exp-thr", type=float, default=0.585,
        help="Expression threshold for module detection (default: 0.585)",
    )
    sp.set_defaults(func=cmd_extract_modules)

    # -- build-drug-modules -------------------------------------------------
    sp = sub.add_parser(
        "build-drug-modules",
        help="Build drug-level sensitive/resistant modules from cell-line modules",
        description=(
            "Group cell-line modules by drug and Z-score to identify majority\n"
            "sensitive and resistant gene sets. Uses sorted_drugs.csv."
        ),
    )
    sp.set_defaults(func=cmd_build_drug_modules)

    # -- parse & dispatch ---------------------------------------------------
    args = p.parse_args()
    _setup_logging(verbose=args.verbose)

    try:
        args.func(args)
    except DataFileNotFoundError as exc:
        log.error("%s", exc)
        raise SystemExit(1) from exc
    except KeyboardInterrupt:
        log.info("Interrupted.")
        raise SystemExit(130)


if __name__ == "__main__":
    main()

from __future__ import annotations
import argparse
from pathlib import Path
from typing import List
import json
import pandas as pd

from .io.loaders import DataStore
from .config import Config, Paths, SimConfig
from .sim.estimator import EdgeEstimator
from .sim.mutation import MutationResources, MutationModel
from .sim.engine import run_cell_line_simulation, save_simulation_result
from .sim.baseline import run_lineage_baseline, save_baseline
from .modules.extract import load_simulation, load_baseline, extract_modules, write_module_file
from .modules.drug_modules import build_drug_modules, write_drug_modules

def _default_config(root: Path) -> Config:
    return Config(paths=Paths.from_root(root))

def cmd_init(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    ds = DataStore(root)
    ds.ensure_dirs(
        "outputs/simulations/cell_line",
        "outputs/baselines",
        "outputs/modules/cell_line",
        "outputs/modules/drug",
    )
    print(f"Created outputs/ structure under: {root}")

def cmd_baseline(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    ds = DataStore(root)

    ref = ds.reference()
    expr = ds.ccle_expression()
    info = pd.read_csv(root / "raw_data" / "sample_info.csv", low_memory=False)
    estimator = EdgeEstimator(ds.estimator_dict())

    lineages: List[str]
    if args.lineage:
        lineages = [args.lineage]
    else:
        lineages = sorted(set(info["lineage"].dropna().astype(str)))

    for lin in lineages:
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
        print(f"Wrote baseline: {out_path}")

def cmd_sim_cell_line(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    ds = DataStore(root)

    ref = ds.reference()
    expr = ds.ccle_expression()
    info = pd.read_csv(root / "raw_data" / "sample_info.csv", low_memory=False)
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

    for depmap_id in depmap_ids:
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
        print(f"Wrote simulation: {out_path}")

def cmd_extract_modules(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    sim_dir = root / "outputs" / "simulations" / "cell_line"
    out_dir = root / "outputs" / "modules" / "cell_line"
    out_dir.mkdir(parents=True, exist_ok=True)

    sim_files = [root / "outputs" / "simulations" / "cell_line" / f"{args.depmap_id}.json"] if args.depmap_id else sorted(sim_dir.glob("*.json"))
    for sf in sim_files:
        sim = load_simulation(sf)
        lineage = sim["lineage"]
        baseline_path = root / "outputs" / "baselines" / f"{lineage}.json"
        if not baseline_path.exists():
            raise FileNotFoundError(f"Missing baseline for lineage '{lineage}': {baseline_path}. Run: gca baseline")
        baseline = load_baseline(baseline_path)
        mods = extract_modules(sim, baseline_states=baseline, exp_thr=args.exp_thr)
        module_nodes = mods.union()
        out_path = out_dir / f"{sim['sample_id']}.txt"
        write_module_file(module_nodes, out_path)
        print(f"Wrote module: {out_path}")

def cmd_build_drug_modules(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    ds = DataStore(root)
    drugs = ds.sorted_drugs()
    cell_line_modules_dir = root / "outputs" / "modules" / "cell_line"
    drug_mods = build_drug_modules(drugs, cell_line_modules_dir)
    out_dir = root / "outputs" / "modules" / "drug"
    write_drug_modules(drug_mods, out_dir)
    print(f"Wrote drug modules into: {out_dir}")

def main() -> None:
    p = argparse.ArgumentParser(prog="gca", description="Refactored GCA pipeline CLI")
    p.add_argument("--root", default=".", help="Repository root (default: .)")
    sub = p.add_subparsers(dest="cmd", required=True)

    sp = sub.add_parser("init", help="Create outputs folder structure")
    sp.set_defaults(func=cmd_init)

    sp = sub.add_parser("baseline", help="Compute lineage baselines (no-mutation runs)")
    sp.add_argument("--lineage", default=None, help="Run only this lineage (default: all)")
    sp.add_argument("--iterations", type=int, default=30)
    sp.add_argument("--exp-thr", type=float, default=0.585)
    sp.set_defaults(func=cmd_baseline)

    sp = sub.add_parser("simulate-cell-line", help="Run CCLE simulations")
    sp.add_argument("--depmap-id", default=None, help="Run only this DepMap_ID (default: all in sorted_drugs.csv)")
    sp.add_argument("--iterations", type=int, default=30)
    sp.add_argument("--mutations-at", type=int, default=15)
    sp.add_argument("--exp-thr", type=float, default=0.585)
    sp.add_argument("--seed", type=int, default=42)
    sp.set_defaults(func=cmd_sim_cell_line)

    sp = sub.add_parser("extract-modules", help="Extract module nodes from simulations")
    sp.add_argument("--depmap-id", default=None)
    sp.add_argument("--exp-thr", type=float, default=0.585)
    sp.set_defaults(func=cmd_extract_modules)

    sp = sub.add_parser("build-drug-modules", help="Build drug modules from cell-line modules and sorted_drugs.csv")
    sp.set_defaults(func=cmd_build_drug_modules)

    args = p.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()

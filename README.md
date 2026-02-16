# Refactored Graph-based Cellular Automata (GCA)

A **refactored** version of the original
[`Graph-based_Cellular_Automata`](https://github.com/netlab-ku/Graph-based_Cellular_Automata)
pipeline, restructured for usability and reproducibility.

## What does GCA do?

GCA simulates cellular automata on protein-interaction networks to model
**cancer cell lines** (using DepMap/CCLE data).  The pipeline:

1. Builds a directed reference graph of protein interactions.
2. Initialises node activity from gene-expression data per lineage.
3. Iteratively updates node activities using an edge-activity estimator.
4. Applies genetic mutations at a configurable iteration to perturb the
   network.
5. Extracts **functional modules** — genes affected by mutations.
6. Aggregates cell-line modules into **drug sensitivity/resistance** profiles.

## Install

```bash
pip install -r requirements.txt
pip install -e .
```

**Requirements:** Python >= 3.9, plus `numpy`, `pandas`, `networkx`, `joblib`,
`matplotlib`.

## Quick start

```bash
# 1. Create the output directory structure
gca init

# 2. Compute baselines (one per lineage, no mutations)
gca baseline

# 3. Simulate cell lines with mutations
gca simulate-cell-line                  # all cell lines
gca simulate-cell-line --depmap-id ACH-000001   # single cell line

# 4. Extract gene modules from simulations
gca extract-modules

# 5. Build drug-level sensitive/resistant modules
gca build-drug-modules
```

Each step validates that the previous step has been run and prints clear error
messages if prerequisites are missing.

Use `gca <command> --help` for detailed usage of each command, or `gca -v <command>`
for verbose/debug output.

## Expected input data

Place the data files as shown below (relative to the repository root):

```text
<root>/
  raw_data/
    CCLE_expression.csv       # Gene expression (DepMap)
    CCLE_mutations.csv        # Mutation calls  (DepMap)
    sample_info.csv           # Cell-line metadata (DepMap)
  Reference.csv               # ~63 k protein-protein interactions
  Effective_mutations.csv     # Curated mutation catalog
  In_complexes.csv            # Gene-complex memberships
  In_pathways.csv             # Pathway annotations
  estimator.json              # Pre-trained edge-activity estimator
  sorted_drugs.csv            # Drug sensitivity Z-scores
```

## Output structure

```text
outputs/
  baselines/<lineage>.json                          # Baseline state trajectories
  simulations/cell_line/<DepMap_ID>.json             # Per-cell-line simulation results
  modules/cell_line/<DepMap_ID>.txt                  # Gene module lists
  modules/drug/<DRUG_ID>{sensitive,resistant}.txt    # Drug modules
```

## Configuration

### CLI flags

Every simulation parameter can be overridden on the command line:

| Flag | Default | Meaning |
|------|---------|---------|
| `--iterations` | 30 | Number of GCA update iterations |
| `--mutations-at` | 15 | Iteration at which mutations are applied |
| `--exp-thr` | 0.585 | Expression threshold — edges from genes with activity <= this are ignored |
| `--seed` | 42 | Random seed for reproducibility |
| `--root` | `.` | Repository root directory |

### JSON config file

For reproducible runs you can store all settings in a JSON file and pass it
with `--config`:

```bash
gca --config my_run.json simulate-cell-line
```

Example `my_run.json`:

```json
{
  "paths": {
    "root": "/data/gca_project",
    "raw_data": "raw_data",
    "outputs": "outputs"
  },
  "sim": {
    "iterations": 30,
    "mutations_at": 15,
    "exp_thr": 0.585,
    "seed": 42
  }
}
```

## Package layout

```text
gca/
  cli.py               # CLI entry point  (gca.cli:main)
  config.py            # Config / Paths / SimConfig dataclasses
  io/loaders.py        # DataStore — lazy-loading data accessors
  graph/reference.py   # Reference graph construction & pruning
  sim/
    baseline.py        # Lineage baseline (no-mutation) simulation
    engine.py          # Core cell-line simulation with mutations
    estimator.py       # Edge-activity estimator wrapper
    mutation.py        # Mutation model & downstream propagation
    dynamic_engine.py  # Dynamic edge-state simulation (advanced)
  modules/
    extract.py         # Module extraction (mutated / isolated / GCA-affected)
    drug_modules.py    # Drug module aggregation
  viz/dynamic_viz.py   # Matplotlib animation for notebooks
  proximity/proximity.py  # Network proximity Z-scores
```

## Legacy code

The original unmodified scripts are preserved in `legacy_source/` for reference.

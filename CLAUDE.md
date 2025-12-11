# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

NPBench is a benchmarking library for evaluating 3D biomolecular structure prediction models, specifically designed for NeuralPLexer3 and related models. It provides turnkey evaluation on three datasets:
1. **Posebusters** - protein-ligand complex evaluation (pocket-aligned RMSD, global TM-score, Posebusters checks)
2. **Recent PDB Evaluation Set** - diverse biomolecular complex evaluation (DockQ scores, generalized RMSD, TM-scores)
3. **ConfBench** - conformational change evaluation (apo/holo conformational accuracy scoring)

## Development Environment Setup

### Installation

```bash
# Production environment
make install
conda activate np-bench-env

# Development environment (includes formatting, type checking, linting)
make install-dev
conda activate np-bench-dev
```

### Key Dependencies
- Python 3.12
- PyMOL, USalign, Posebusters, DockQ for metrics computation
- RDKit for molecular structure handling
- Pydantic for data models

## Common Commands

### Testing
```bash
# Run all tests
make test

# Run tests with verbose output (already included in test target)
pytest -vvs --durations=10 neuralplexer_benchmarks/

# Re-run only failed tests
make test-failed
# or: pytest -v --lf neuralplexer_benchmarks/

# Run a single test file
pytest -vvs neuralplexer_benchmarks/metrics/tests/test_ligand_rmsd.py

# Run a specific test
pytest -vvs neuralplexer_benchmarks/metrics/tests/test_ligand_rmsd.py::test_specific_function
```

### Code Quality
```bash
# Format code (autoflake, isort, black via ruff)
make format

# Check formatting without modifying
make format-check

# See formatting diff
make format-diff

# Run static checks (formatting + mypy)
make checks

# Run mypy only
make mypy

# Lint with pylint
make lint

# Upgrade Python syntax
make pyupgrade
```

## Architecture

### Core Data Model: NPLXV3Input

The central dataclass (`neuralplexer_benchmarks/neuralplexer_data/datamodels.py`) represents biomolecular structures with:
- Atomic coordinates, numbers, types, B-factors
- Chain sequences and polymer types (peptides, DNA, RNA, saccharides)
- Bond connectivity with types (including disulfide bonds)
- Entity classification (polymers, nonpolymers, branches, ligands, ions, solvents)
- Residue identifiers with chain IDs, numbers, insertion codes
- SMILES representations for ligands

**Key validation rules:**
- Residue IDs must be unique across sequences
- Chain IDs must be non-blank and unique per sequence
- No duplicate bonds
- Residue names in atoms must match sequence definitions

### Module Organization

**`neuralplexer_benchmarks/neuralplexer_data/`** - Data I/O and models
- `datamodels.py`: Core NPLXV3Input dataclass with save/load (NPZ format)
- `cif_utils.py`: mmCIF file parsing
- `pdb_sdf_io.py`: PDB and SDF file I/O
- `smiles_utils.py`: SMILES handling utilities
- `augmentation.py`: Data augmentation operations

**`neuralplexer_benchmarks/metrics/`** - Posebusters benchmark metrics
- `all_metrics.py`: Main entry point, computes ligand RMSD, pocket RMSD, protein TM-score, Posebusters checks
- `align_pocket.py`: Pocket-aligned RMSD computation (default cutoff: 6Å)
- `ligand_rmsd.py`: Ligand RMSD computation
- `tm_score.py`: Protein TM-score via USalign
- `posebusters_metrics.py`: Posebusters validation checks
- `dockq.py`: DockQ scoring

**`neuralplexer_benchmarks/internal_evaluation/`** - Recent PDB Evaluation Set metrics
- `internal_metrics.py`: Main entry point for DockQ, generalized RMSD, chain-wise and global TM-scores
- `dockq_scores.py`: DockQ scoring for protein-protein interfaces
- `generalized_rmsd.py`: RMSD computation for various entity types
- `tm_scores.py`: TM-score computation using USalign
- `parse_interfaces.py`: Interface parsing and chain extraction

**`neuralplexer_benchmarks/cli.py`** - Command-line interface (Typer-based)
- Entry point: `np-bench` command
- Subcommands: `posebusters`, `recent-pdb-eval`, `confbench`, `plot-stats`

**`neuralplexer_benchmarks/metrics/confbench_*.py`** - ConfBench conformational metrics
- `confbench_metrics.py`: Main scoring function, computes ConfBench scores at three levels
- `confbench_alignment.py`: Multi-level RMSD computation (global Cα, pocket Cα, pocket all-atom)

### Metric Computation Flow

**Posebusters workflow:**
1. Rewrite reference/predicted PDB and SDF files using NPLXV3Input format
2. Compute pocket-aligned RMSD (ligand and pocket)
3. Compute protein TM-score and RMSD
4. Run Posebusters validation checks
5. Return metrics and failures as DataFrames

**Recent PDB Eval workflow:**
1. Load reference mmCIF and convert to NPZ format
2. Load predicted CIF/PDB and convert to NPZ format
3. Parse interfaces/chains from dataset index CSV
4. Compute DockQ, generalized RMSD, and TM-scores per interface/chain
5. Support both conformer-indexed and top-ranked evaluation modes

## CLI Usage

### Posebusters Benchmarking
```bash
np-bench posebusters \
  --dataset /path/to/posebusters/dataset \
  --predictions /path/to/predictions \
  --num-conf 5  # or --conf-idx 0 for single conformer
  # --score-top-ranked  # for evaluating best_LG1 conformers
  # --use-cache  # to reuse cached results
```

### Recent PDB Evaluation
```bash
np-bench recent-pdb-eval \
  --dataset /path/to/recent_pdb_eval_set \
  --predictions /path/to/predictions \
  --index results/recent_pdb_eval_set_v2_w_CASP15RNA_reduced.csv \
  --num-conf 5  # or --conf-idx 0
  # --score-top-ranked  # for evaluating best_{chain_or_interface_id}
```

### ConfBench (Conformational Change Evaluation)
```bash
np-bench confbench \
  --dataset /path/to/confbench_linkages.csv \
  --predictions /path/to/predictions \
  --structures /path/to/apo_holo_structures \
  --num-conf 5  # or --conf-idx 0 for single conformer
  # --score-top-ranked  # for evaluating best_LG1 conformers
  # --use-cache  # to reuse cached results
```

**Dataset CSV Format** (PLINDER linkages):
- Required columns: `query_pdb_id`, `query_protein_chain`, `query_ligand_chain`, `query_pdb_conf`, `linked_pdb_id`, `linked_protein_chain`, `linked_ligand_chain`, `linked_pdb_conf`, `pocket_fident`, `lddt`, `bb_lddt`
- Evaluates apo→holo predictions (query=apo, reference=holo)

**ConfBench Scoring**:
- Computes conformational accuracy at three levels: global Cα, pocket Cα, pocket+sidechain
- Score formula: `score = (RMSD_alt - RMSD_ref) / sqrt(0.5 * (RMSD_alt² + RMSD_ref² + RMSD_between²))`
- Score > 0: prediction closer to holo (correct)
- Score < 0: prediction closer to apo (incorrect)
- Score ≈ 0: prediction equidistant from both states

### Visualization
```bash
np-bench plot-stats \
  --method-name "AF2M 2.3" --scoring-df results/af2m_results/metrics/conf_1_metrics.csv \
  --method-name "NP3" --scoring-df results/NPv3-base-ranked/metrics/top_ranked_metrics.csv \
  --index-file results/recent_pdb_eval_set_v2_w_CASP15RNA_reduced.csv
```

## File Format Conventions

### Posebusters Dataset Structure
```
dataset_folder/
├── target_id/
│   ├── target_id_protein.pdb
│   └── target_id_ligand.sdf
```

### Posebusters Predictions Structure
```
predictions_folder/
├── target_id/
│   ├── conf_0/
│   │   ├── prot.pdb
│   │   └── lig_0.sdf
│   ├── best_LG1/  # top-ranked conformer
│   │   ├── prot.pdb
│   │   └── lig_0.sdf
```

### ConfBench Dataset Structure
```
dataset_csv: linkages.csv with columns:
  query_pdb_id, query_protein_chain, query_ligand_chain, query_pdb_conf,
  linked_pdb_id, linked_protein_chain, linked_ligand_chain, linked_pdb_conf,
  pocket_fident, lddt, bb_lddt

structures_folder/:
  ├── {pdb_id}_chain{chain}_protein.pdb
  └── {pdb_id}_chain{chain}_ligand.sdf

predictions_folder/:
  ├── {linkage_id}/
  │   ├── conf_0/
  │   │   ├── prot.pdb
  │   │   └── lig_0.sdf
  │   ├── best_LG1/  # top-ranked
  │   │   ├── prot.pdb
  │   │   └── lig_0.sdf
```

### Recent PDB Eval Dataset Structure
```
dataset_folder/
├── mmcif_id_eval.cif
├── mmcif_id_eval.fasta
```

### Recent PDB Eval Predictions Structure
```
predictions_folder/
├── mmcif_id/
│   ├── conf_0/
│   │   └── output.cif  # or output.pdb
│   ├── best_{chain_or_interface_id}/  # top-ranked
│   │   └── output.cif
```

### Recent PDB Eval Index CSV Format
Required fields: `mmcif_id`, `this_chain_or_ccd_id`, `this_interface_id`, `eval_type`

Supported eval_type values:
- Single entities: `DNA`, `RNA`, `protein`
- Interfaces: `protein:protein`, `peptide:protein`, `ligand:protein`, `RNA:protein`, `DNA:protein`, `DNA:ligand`, `RNA:ligand`

## Code Style

- Line length: 120 characters (defined in `pyproject.toml` and `setup.cfg`)
- Python 3.12+ with type annotations (mypy strict settings in `setup.cfg`)
- Formatting: Ruff (combines autoflake, isort, black functionality)
- Use Pydantic for data validation where applicable
- NumPy arrays are extensively used with proper typing via `np.ndarray[Any, np.dtype[...]]`

## Important Implementation Details

### NPZ File Caching
- Both benchmarking commands generate `.scoring.npz` files from CIF/PDB inputs
- NPZ files are cached alongside the original files to speed up re-runs
- Use `--use-cache` flag to skip recomputation when metrics already exist

### Error Handling Pattern
- Metrics functions return `(metrics_df, failures_df)` tuples
- Individual metric failures are logged and stored in failures DataFrame
- Use `return_exceptions=True` to collect all errors instead of raising

### Conformer Indexing
- Standard conformers: `conf_0`, `conf_1`, ...
- Top-ranked conformers: `best_LG1` (Posebusters) or `best_{chain_or_interface_id}` (Recent PDB Eval)

### Validation
- All NPLXV3Input instances should be validated via `validate_nplx_v3_input()`
- Residue IDs are three-component tuples: `(chain_id, residue_number, insertion_code)`
- Bond types use RDKit's BondType enum extended with `DISULFIDE = 99`

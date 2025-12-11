import logging
from logging import Logger, LoggerAdapter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from neuralplexer_benchmarks.exceptions import ConfBenchError
from neuralplexer_benchmarks.metrics.confbench_alignment import compute_multi_level_rmsds
from neuralplexer_benchmarks.pdb_sdf_io import (
    rewrite_ligand_sdf_with_reference_sdf,
    rewrite_pdb_with_nplx_v3_input,
)

LOGGER = logging.getLogger(__name__)


def calculate_confbench_score(
    rmsd_query_ref: float,
    rmsd_query_alt: float,
    rmsd_ref_alt: float,
) -> float:
    """
    Calculate ConfBench score using formula from NP3 paper.

    Score formula:
        score = (rmsd_query_alt - rmsd_query_ref) / sqrt(0.5 * (rmsd_query_alt² + rmsd_query_ref² + rmsd_ref_alt²))

    Where:
        - rmsd_query_ref: RMSD between query and reference structure
        - rmsd_query_alt: RMSD between query and alternative structure
        - rmsd_ref_alt: RMSD between reference and alternative structures

    Returns:
        score ∈ [-1, 1] where:
        - score = 1.0: query identical to reference
        - score = -1.0: query identical to alternative
        - score = 0.0: query equidistant from both
    """
    numerator = rmsd_query_alt - rmsd_query_ref
    denominator = np.sqrt(0.5 * (rmsd_query_alt**2 + rmsd_query_ref**2 + rmsd_ref_alt**2))

    if denominator == 0.0:
        # All structures are identical
        return 0.0

    return numerator / denominator


def compute_confbench_metrics(
    linkage_id: str,
    query_pdb_path: Path,
    query_ligand_sdf_path: Path,
    apo_ref_pdb_path: Path,
    apo_ref_ligand_sdf_path: Path,
    holo_ref_pdb_path: Path,
    holo_ref_ligand_sdf_path: Path,
    output_dir: Path,
    pocket_cutoff: float = 10.0,
    logger: Logger | LoggerAdapter | None = None,
    return_exceptions: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compute ConfBench conformational change scores.

    Evaluates how well a predicted structure (query) matches conformational
    states by comparing RMSDs to both apo and holo reference structures.

    For apo→holo prediction (query is predicted holo from apo input):
        - rmsd_query_ref = RMSD(query, holo_ref)
        - rmsd_query_alt = RMSD(query, apo_ref)
        - rmsd_ref_alt = RMSD(holo_ref, apo_ref)

    Returns three-level scoring:
        - Global Cα RMSD-based score
        - Pocket Cα RMSD-based score
        - Pocket+sidechain RMSD-based score

    Args:
        linkage_id: Unique identifier for apo-holo linkage
        query_pdb_path: Path to predicted/query protein PDB
        query_ligand_sdf_path: Path to predicted/query ligand SDF
        apo_ref_pdb_path: Path to apo reference protein PDB
        apo_ref_ligand_sdf_path: Path to apo reference ligand SDF
        holo_ref_pdb_path: Path to holo reference protein PDB
        holo_ref_ligand_sdf_path: Path to holo reference ligand SDF
        output_dir: Directory for output files
        pocket_cutoff: Distance cutoff for pocket definition (Angstroms)
        logger: Logger instance
        return_exceptions: If True, collect exceptions in failures_df instead of raising

    Returns:
        (metrics_df, failures_df):
            - metrics_df: DataFrame with columns [linkage_id, global_score,
                          pocket_score, pocket_sidechain_score]
            - failures_df: DataFrame with error information
    """
    if logger is None:
        logger = LOGGER

    exceptions: list[Exception] = []
    metrics_dict = {
        "linkage_id": linkage_id,
        "global_score": None,
        "pocket_score": None,
        "pocket_sidechain_score": None,
    }

    try:
        # Create output directory
        output_dir.mkdir(parents=True, exist_ok=True)

        # Use temporary directory for working files
        with TemporaryDirectory(dir=output_dir) as work_dir_str:
            work_dir = Path(work_dir_str)

            # Rewrite PDBs and SDFs with NPLXV3Input format for consistency
            logger.info(f"Rewriting structures for linkage {linkage_id}")
            query_pdb_rewritten = work_dir / "query_protein.pdb"
            query_sdf_rewritten = work_dir / "query_ligand.sdf"
            apo_ref_pdb_rewritten = work_dir / "apo_ref_protein.pdb"
            apo_ref_sdf_rewritten = work_dir / "apo_ref_ligand.sdf"
            holo_ref_pdb_rewritten = work_dir / "holo_ref_protein.pdb"
            holo_ref_sdf_rewritten = work_dir / "holo_ref_ligand.sdf"

            # Rewrite all structures
            rewrite_pdb_with_nplx_v3_input(query_pdb_path, query_pdb_rewritten)
            rewrite_pdb_with_nplx_v3_input(apo_ref_pdb_path, apo_ref_pdb_rewritten)
            rewrite_pdb_with_nplx_v3_input(holo_ref_pdb_path, holo_ref_pdb_rewritten)

            # Rewrite SDFs to match reference atom ordering (using holo as ref)
            rewrite_ligand_sdf_with_reference_sdf(
                query_ligand_sdf_path, holo_ref_ligand_sdf_path, query_sdf_rewritten
            )
            rewrite_ligand_sdf_with_reference_sdf(
                apo_ref_ligand_sdf_path, holo_ref_ligand_sdf_path, apo_ref_sdf_rewritten
            )
            rewrite_ligand_sdf_with_reference_sdf(
                holo_ref_ligand_sdf_path, holo_ref_ligand_sdf_path, holo_ref_sdf_rewritten
            )

            logger.info(f"Computing RMSDs for linkage {linkage_id}")

            # Compute RMSDs: query vs holo (reference for apo→holo)
            global_ca_rmsd_query_holo, pocket_ca_rmsd_query_holo, pocket_allatom_rmsd_query_holo = (
                compute_multi_level_rmsds(
                    query_pdb=query_pdb_rewritten,
                    query_ligand_sdf=query_sdf_rewritten,
                    ref_pdb=holo_ref_pdb_rewritten,
                    ref_ligand_sdf=holo_ref_sdf_rewritten,
                    work_dir=work_dir,
                    pocket_cutoff=pocket_cutoff,
                )
            )

            # Compute RMSDs: query vs apo (alternative for apo→holo)
            global_ca_rmsd_query_apo, pocket_ca_rmsd_query_apo, pocket_allatom_rmsd_query_apo = (
                compute_multi_level_rmsds(
                    query_pdb=query_pdb_rewritten,
                    query_ligand_sdf=query_sdf_rewritten,
                    ref_pdb=apo_ref_pdb_rewritten,
                    ref_ligand_sdf=apo_ref_sdf_rewritten,
                    work_dir=work_dir,
                    pocket_cutoff=pocket_cutoff,
                )
            )

            # Compute RMSDs: apo vs holo (reference pair)
            global_ca_rmsd_apo_holo, pocket_ca_rmsd_apo_holo, pocket_allatom_rmsd_apo_holo = (
                compute_multi_level_rmsds(
                    query_pdb=apo_ref_pdb_rewritten,
                    query_ligand_sdf=apo_ref_sdf_rewritten,
                    ref_pdb=holo_ref_pdb_rewritten,
                    ref_ligand_sdf=holo_ref_sdf_rewritten,
                    work_dir=work_dir,
                    pocket_cutoff=pocket_cutoff,
                )
            )

            logger.info(f"Calculating ConfBench scores for linkage {linkage_id}")

            # Calculate ConfBench scores (apo→holo direction)
            # score = (rmsd_alt - rmsd_ref) / sqrt(...)
            # where ref=holo, alt=apo for apo→holo prediction
            global_score = calculate_confbench_score(
                rmsd_query_ref=global_ca_rmsd_query_holo,
                rmsd_query_alt=global_ca_rmsd_query_apo,
                rmsd_ref_alt=global_ca_rmsd_apo_holo,
            )

            pocket_score = calculate_confbench_score(
                rmsd_query_ref=pocket_ca_rmsd_query_holo,
                rmsd_query_alt=pocket_ca_rmsd_query_apo,
                rmsd_ref_alt=pocket_ca_rmsd_apo_holo,
            )

            pocket_sidechain_score = calculate_confbench_score(
                rmsd_query_ref=pocket_allatom_rmsd_query_holo,
                rmsd_query_alt=pocket_allatom_rmsd_query_apo,
                rmsd_ref_alt=pocket_allatom_rmsd_apo_holo,
            )

            metrics_dict["global_score"] = global_score
            metrics_dict["pocket_score"] = pocket_score
            metrics_dict["pocket_sidechain_score"] = pocket_sidechain_score

    except Exception as e:
        error_msg = f"Error computing ConfBench metrics for {linkage_id}: {str(e)}"
        logger.warning(error_msg)
        exceptions.append(ConfBenchError(error_msg))

    # Create DataFrames
    metrics_df = pd.DataFrame([metrics_dict])

    if len(exceptions) > 0:
        failures_df = pd.DataFrame(
            {"linkage_id": [linkage_id] * len(exceptions), "error_msg": [str(exc) for exc in exceptions]}
        )

        if not return_exceptions:
            raise ValueError(f"Exceptions occurred while computing ConfBench metrics: {exceptions}")
    else:
        failures_df = pd.DataFrame()

    return metrics_df, failures_df

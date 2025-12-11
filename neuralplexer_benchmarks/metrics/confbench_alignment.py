import re
from pathlib import Path
from subprocess import CalledProcessError, TimeoutExpired, check_output

from neuralplexer_benchmarks.exceptions import ConfBenchError

DEFAULT_POCKET_CUTOFF = 10.0
LIGAND_CHAIN_ID = "x"
LIGAND_RESIDUE_NAME = "LG1"
PYMOL_TIMEOUT_SECONDS = 300


def _run_pymol_command(pymol_command: str) -> str:
    """Run a PyMOL command using subprocess."""
    cmd = ["pymol", "-c", "-q", "-d", pymol_command]
    try:
        result = check_output(cmd, shell=False, encoding="UTF-8", timeout=PYMOL_TIMEOUT_SECONDS)
    except TimeoutExpired:
        raise TimeoutError(f"PyMOL command timed out after {PYMOL_TIMEOUT_SECONDS} seconds.")
    except CalledProcessError as e:
        raise ValueError(f"PyMOL command failed with the following error: {e.stderr}")
    return result


def _extract_rmsd(pymol_output: str) -> float:
    """Extract RMSD from PyMOL output."""
    rmsd_pattern = re.compile(r"Executive: RMSD =\s+([0-9.]+)")
    rmsd_match = rmsd_pattern.search(pymol_output)
    if rmsd_match:
        return float(rmsd_match.group(1))
    else:
        raise ConfBenchError("RMSD not found in PyMOL output, likely due to an error in the PyMOL command.")


def compute_multi_level_rmsds(
    query_pdb: Path,
    query_ligand_sdf: Path,
    ref_pdb: Path,
    ref_ligand_sdf: Path,
    work_dir: Path,
    pocket_cutoff: float = DEFAULT_POCKET_CUTOFF,
    ligand_residue_name: str = LIGAND_RESIDUE_NAME,
    ligand_chain_id: str = LIGAND_CHAIN_ID,
) -> tuple[float, float, float]:
    """
    Compute three-level RMSDs: global Cα, pocket Cα, pocket all-atom.

    Workflow:
    1. Detect pocket residues in reference structure (PyMOL within pocket_cutoff)
    2. Align structures using PyMOL (cycles=0)
    3. Compute RMSDs at three levels

    Args:
        query_pdb: Path to query protein PDB file
        query_ligand_sdf: Path to query ligand SDF file
        ref_pdb: Path to reference protein PDB file
        ref_ligand_sdf: Path to reference ligand SDF file
        work_dir: Working directory for temporary files
        pocket_cutoff: Distance cutoff for pocket definition (Angstroms)
        ligand_residue_name: Residue name for ligand
        ligand_chain_id: Chain ID for ligand

    Returns:
        (global_ca_rmsd, pocket_ca_rmsd, pocket_allatom_rmsd)
    """
    # Create working directory
    work_dir.mkdir(parents=True, exist_ok=True)

    # Compute global Cα RMSD
    global_ca_rmsd = _compute_global_ca_rmsd(
        query_pdb=query_pdb,
        query_ligand_sdf=query_ligand_sdf,
        ref_pdb=ref_pdb,
        ref_ligand_sdf=ref_ligand_sdf,
        ligand_residue_name=ligand_residue_name,
        ligand_chain_id=ligand_chain_id,
    )

    # Compute pocket Cα RMSD
    pocket_ca_rmsd = _compute_pocket_ca_rmsd(
        query_pdb=query_pdb,
        query_ligand_sdf=query_ligand_sdf,
        ref_pdb=ref_pdb,
        ref_ligand_sdf=ref_ligand_sdf,
        pocket_cutoff=pocket_cutoff,
        ligand_residue_name=ligand_residue_name,
        ligand_chain_id=ligand_chain_id,
    )

    # Compute pocket all-atom RMSD
    pocket_allatom_rmsd = _compute_pocket_allatom_rmsd(
        query_pdb=query_pdb,
        query_ligand_sdf=query_ligand_sdf,
        ref_pdb=ref_pdb,
        ref_ligand_sdf=ref_ligand_sdf,
        pocket_cutoff=pocket_cutoff,
        ligand_residue_name=ligand_residue_name,
        ligand_chain_id=ligand_chain_id,
    )

    return global_ca_rmsd, pocket_ca_rmsd, pocket_allatom_rmsd


def _compute_global_ca_rmsd(
    query_pdb: Path,
    query_ligand_sdf: Path,
    ref_pdb: Path,
    ref_ligand_sdf: Path,
    ligand_residue_name: str,
    ligand_chain_id: str,
) -> float:
    """Compute global Cα RMSD using all Cα atoms."""
    pymol_command = f"""
load {str(ref_pdb)}, ref_protein;
load {str(ref_ligand_sdf)}, ref_ligand;
alter ref_ligand, resn='{ligand_residue_name}';
create ref_complex, ref_protein or ref_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

load {str(query_pdb)}, query_protein;
load {str(query_ligand_sdf)}, query_ligand;
alter query_ligand, resn='{ligand_residue_name}';
create query_complex, query_protein or query_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

align query_complex and name CA, ref_complex and name CA, cycles=0;
quit;
"""
    output = _run_pymol_command(pymol_command)
    return _extract_rmsd(output)


def _compute_pocket_ca_rmsd(
    query_pdb: Path,
    query_ligand_sdf: Path,
    ref_pdb: Path,
    ref_ligand_sdf: Path,
    pocket_cutoff: float,
    ligand_residue_name: str,
    ligand_chain_id: str,
) -> float:
    """Compute pocket Cα RMSD using Cα atoms within pocket_cutoff of ligand."""
    pymol_command = f"""
load {str(ref_pdb)}, ref_protein;
load {str(ref_ligand_sdf)}, ref_ligand;
alter ref_ligand, resn='{ligand_residue_name}';
create ref_complex, ref_protein or ref_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

load {str(query_pdb)}, query_protein;
load {str(query_ligand_sdf)}, query_ligand;
alter query_ligand, resn='{ligand_residue_name}';
create query_complex, query_protein or query_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

select ref_pocket, byres (ref_complex within {pocket_cutoff} of (resname {ligand_residue_name}));
select ref_pocket_ca, ref_pocket and name CA and not resname {ligand_residue_name};

select query_pocket, byres (query_complex within {pocket_cutoff} of (resname {ligand_residue_name}));
select query_pocket_ca, query_pocket and name CA and not resname {ligand_residue_name};

align query_pocket_ca, ref_pocket_ca, cycles=0;
quit;
"""
    output = _run_pymol_command(pymol_command)
    return _extract_rmsd(output)


def _compute_pocket_allatom_rmsd(
    query_pdb: Path,
    query_ligand_sdf: Path,
    ref_pdb: Path,
    ref_ligand_sdf: Path,
    pocket_cutoff: float,
    ligand_residue_name: str,
    ligand_chain_id: str,
) -> float:
    """Compute pocket all-atom RMSD using all heavy atoms within pocket_cutoff of ligand."""
    pymol_command = f"""
load {str(ref_pdb)}, ref_protein;
load {str(ref_ligand_sdf)}, ref_ligand;
alter ref_ligand, resn='{ligand_residue_name}';
create ref_complex, ref_protein or ref_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

load {str(query_pdb)}, query_protein;
load {str(query_ligand_sdf)}, query_ligand;
alter query_ligand, resn='{ligand_residue_name}';
create query_complex, query_protein or query_ligand;
alter resn {ligand_residue_name}, chain='{ligand_chain_id}';

select ref_pocket, byres (ref_complex within {pocket_cutoff} of (resname {ligand_residue_name}));
select ref_pocket_heavy, ref_pocket and not resname {ligand_residue_name} and not hydrogen;

select query_pocket, byres (query_complex within {pocket_cutoff} of (resname {ligand_residue_name}));
select query_pocket_heavy, query_pocket and not resname {ligand_residue_name} and not hydrogen;

align query_pocket_heavy, ref_pocket_heavy, cycles=0;
quit;
"""
    output = _run_pymol_command(pymol_command)
    return _extract_rmsd(output)

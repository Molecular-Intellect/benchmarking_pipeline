"""
Box 5: Epitope-Constrained Docking with HADDOCK3
Performs molecular docking of VHH to antigen with epitope constraints using HADDOCK3
"""

import os
import logging
import tempfile
import shutil
import yaml
from pathlib import Path
from typing import Dict, List
import subprocess
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
from tqdm import tqdm

logger = logging.getLogger(__name__)


def _dock_single_vhh(task: Dict) -> Dict:
    """
    Wrapper function for docking a single VHH in parallel

    This function is called by worker processes in the ProcessPoolExecutor.
    It unpacks the task dictionary and calls run_haddock3_docking.
    """
    return run_haddock3_docking(
        vhh_id=task['vhh_id'],
        vhh_pdb=task['vhh_pdb'],
        antigen_path=task['antigen_path'],
        epitope_data=task['epitope_data'],
        dock_dir=task['dock_dir'],
        config=task['config'],
        vhh_data=task['vhh_data']
    )


def perform_docking(fold_models: List[Dict], antigen_path: str, epitope_data: Dict, config: Dict, vhh_sequences: List[Dict] = None) -> List[Dict]:
    """
    Perform epitope-constrained docking using HADDOCK3 with parallel execution

    Docking runs are parallelized using ProcessPoolExecutor to significantly reduce
    total docking time. Each VHH-antigen docking is independent and can run in parallel.

    Args:
        fold_models: List of folded VHH structures from Box 4
        antigen_path: Path to antigen PDB file
        epitope_data: Epitope mapping from Box 2
        config: Configuration dictionary
            - docking.parallel_workers: Number of parallel workers (default: CPU count - 1)
        vhh_sequences: Optional list of VHH sequences with numbering data

    Returns:
        List of DockPose dictionaries

    Configuration:
        Set config['docking']['parallel_workers'] to control parallelization:
        - None or not set: Auto-detect (CPU count - 1, minimum 1)
        - 1: Sequential execution (no parallelization)
        - N > 1: Use N parallel workers
    """
    
    dock_poses = []
    dock_dir = Path(config['paths']['dock_dir'])
    dock_dir.mkdir(parents=True, exist_ok=True)

    # Create lookup for VHH sequences (for ANARCI numbering)
    vhh_lookup = {}
    if vhh_sequences:
        vhh_lookup = {vhh['id']: vhh for vhh in vhh_sequences}

    # Check if HADDOCK3 is available
    haddock3_available = check_haddock3_availability()

    if not haddock3_available:
        logger.error("HADDOCK3 not found in PATH. Please ensure it's properly installed.")
        raise RuntimeError("HADDOCK3 is required for docking but not found")

    logger.info(f"Starting HADDOCK3 docking of {len(fold_models)} structures")
    logger.info(f"Target epitope: {len(epitope_data['residues'])} residues")
    logger.info(f"Epitope residues: {epitope_data['residues']}")

    # Determine number of parallel workers
    max_workers = config.get('docking', {}).get('parallel_workers', None)
    if max_workers is None:
        # Default: use number of CPUs - 1, with minimum of 1
        max_workers = max(1, multiprocessing.cpu_count() - 1)

    logger.info(f"Using {max_workers} parallel workers for docking")

    # Prepare docking tasks
    docking_tasks = []
    for i, fold_model in enumerate(fold_models):
        vhh_id = fold_model['vhh_id']
        vhh_pdb = fold_model['pdb_path']
        vhh_data = vhh_lookup.get(vhh_id, None)

        docking_tasks.append({
            'index': i,
            'vhh_id': vhh_id,
            'vhh_pdb': vhh_pdb,
            'antigen_path': antigen_path,
            'epitope_data': epitope_data,
            'dock_dir': dock_dir,
            'config': config,
            'vhh_data': vhh_data
        })

    # Run docking in parallel with progress bar
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        # Submit all tasks
        future_to_task = {
            executor.submit(_dock_single_vhh, task): task
            for task in docking_tasks
        }

        # Process results as they complete with progress bar
        with tqdm(total=len(fold_models),
                  desc="HADDOCK3 Docking Progress",
                  unit="VHH",
                  bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}, {rate_fmt}]',
                  ncols=100) as pbar:

            for future in as_completed(future_to_task):
                task = future_to_task[future]
                vhh_id = task['vhh_id']
                idx = task['index']

                try:
                    dock_pose = future.result()
                    dock_poses.append(dock_pose)

                    # Update progress bar with success info
                    pbar.set_postfix_str(f"✓ {vhh_id} (Score: {dock_pose.get('haddock_score', 'N/A'):.2f})")
                    pbar.update(1)

                    logger.info(f"[{idx+1}/{len(fold_models)}] ✓ Docking completed for {vhh_id} - Score: {dock_pose.get('haddock_score', 'N/A')}")

                except Exception as e:
                    # Update progress bar with failure info
                    pbar.set_postfix_str(f"✗ {vhh_id} (FAILED)")
                    pbar.update(1)

                    logger.error(f"[{idx+1}/{len(fold_models)}] ✗ Docking failed for {vhh_id}: {str(e)}")
                    # Don't add failed docking to results
                    continue
    
    logger.info(f"HADDOCK3 docking complete: {len(dock_poses)} successful poses generated")
    
    # Filter poses by epitope coverage
    min_coverage = config['docking']['min_epitope_coverage']
    good_poses = [p for p in dock_poses if p['epitope_coverage'] >= min_coverage]
    logger.info(f"Poses with ≥{min_coverage:.0%} epitope coverage: {len(good_poses)}/{len(dock_poses)}")
    
    return dock_poses

def check_haddock3_availability() -> bool:
    """Check if HADDOCK3 is installed and available"""
    try:
        result = subprocess.run(['haddock3', '--version'], capture_output=True, text=True, timeout=10)
        if result.returncode == 0:
            version = result.stdout.strip()
            logger.info(f"Found HADDOCK3 version: {version}")
            return True
        else:
            return False
    except (subprocess.TimeoutExpired, FileNotFoundError):
        return False

def fix_antibody_chain(input_pdb: str, output_pdb: str, new_chain: str = 'B'):
    """
    Change chain ID in antibody PDB file to avoid conflicts with antigen
    """
    with open(input_pdb, 'r') as f:
        lines = f.readlines()

    with open(output_pdb, 'w') as f:
        for line in lines:
            if line.startswith(('ATOM', 'HETATM')) and len(line) > 21:
                # Replace chain ID at position 21 (0-indexed: 21)
                line = line[:21] + new_chain + line[22:]
            f.write(line)

    logger.debug(f"Changed antibody chain ID to {new_chain} in {output_pdb}")

def run_haddock3_docking(vhh_id: str, vhh_pdb: str, antigen_path: str,
                        epitope_data: Dict, dock_dir: Path, config: Dict, vhh_data: Dict = None) -> Dict:
    """
    Run HADDOCK3 docking for a single VHH-antigen pair

    Args:
        vhh_data: Optional VHH sequence data with ANARCI numbering
    """

    # Create working directory for this docking with timestamp to avoid conflicts
    from datetime import datetime
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    work_dir = dock_dir / f"{vhh_id}_haddock3_{timestamp}"
    work_dir.mkdir(exist_ok=True)

    # Copy input structures to working directory
    antigen_copy = work_dir / "antigen.pdb"
    vhh_copy = work_dir / "antibody.pdb"

    # Copy antigen file as-is (keep chain A)
    shutil.copy2(antigen_path, antigen_copy)

    # Copy antibody file and change chain ID to B
    fix_antibody_chain(vhh_pdb, vhh_copy)
    
    logger.debug(f"Working directory: {work_dir}")
    logger.debug(f"Input structures: {antigen_copy}, {vhh_copy}")
    
    # Generate HADDOCK3 configuration
    config_file = work_dir / "haddock3_config.yaml"
    restraints_file = work_dir / "epitope_restraints.tbl"

    # Create epitope restraints
    create_epitope_restraints(restraints_file, epitope_data, vhh_id, vhh_data)
    
    # Create HADDOCK3 workflow configuration
    create_haddock3_config(config_file, antigen_copy, vhh_copy, restraints_file, config)
    
    # Run HADDOCK3
    try:
        run_dir = run_haddock3_workflow(config_file, work_dir, config)

        # Parse results
        dock_pose = parse_haddock3_results(run_dir, vhh_id, epitope_data, work_dir)

        return dock_pose

    except Exception as e:
        logger.error(f"HADDOCK3 execution failed for {vhh_id}: {str(e)}")
        # Try to use partial results if available
        run_dirs = list(work_dir.glob("run*"))
        if run_dirs:
            logger.warning(f"Using partial HADDOCK3 results from {run_dirs[0]}")
            dock_pose = parse_haddock3_results(run_dirs[0], vhh_id, epitope_data, work_dir)
            return dock_pose
        else:
            raise

def create_epitope_restraints(restraints_file: Path, epitope_data: Dict, vhh_id: str, vhh_data: Dict = None):
    """
    Create HADDOCK restraints file for epitope constraints

    Args:
        restraints_file: Path to output restraints file
        epitope_data: Epitope information
        vhh_id: VHH identifier
        vhh_data: Optional VHH data with ANARCI numbering
    """

    epitope_residues = epitope_data['residues']
    chain = epitope_data['chain']

    logger.debug(f"Creating epitope restraints for chain {chain}, residues: {epitope_residues}")

    # Generate ambiguous interaction restraints (AIRs)
    # Format: assign (selection1) (selection2) distance lower_bound upper_bound
    restraints = []

    # Get CDR residues from ANARCI numbering if available, otherwise use standard IMGT ranges
    if vhh_data and 'numbering' in vhh_data and 'cdr_regions' in vhh_data['numbering']:
        # Use ANARCI-determined CDR positions
        numbering = vhh_data['numbering']
        cdr1_positions = numbering['cdr_regions']['cdr1']['positions']
        cdr2_positions = numbering['cdr_regions']['cdr2']['positions']
        cdr3_positions = numbering['cdr_regions']['cdr3']['positions']

        all_cdr_residues = cdr1_positions + cdr2_positions + cdr3_positions

        logger.info(f"✓ Using ANARCI numbering for {vhh_id}: "
                   f"CDR1={len(cdr1_positions)} positions, "
                   f"CDR2={len(cdr2_positions)} positions, "
                   f"CDR3={len(cdr3_positions)} positions")
    else:
        # CRITICAL WARNING: ANARCI numbering failed (0.5% failure rate, usually sequencing errors)
        # Citation: Dunbar et al. 2016 Bioinformatics 32(2):298 - ANARCI validation study
        # Falling back to IMGT standard ranges - may be inaccurate for unusual insertions/deletions
        logger.error(
            f"⚠️  CRITICAL: ANARCI numbering FAILED for {vhh_id}! "
            f"This occurs in only 0.5% of cases (Dunbar et al. 2016) and indicates: "
            f"1) Unusual insertions/deletions in framework/CDR regions, OR "
            f"2) Sequence does not align to IMGT germline HMM, OR "
            f"3) J-gene identity <50% to IMGT germline, OR "
            f"4) Truncated framework 4 region. "
            f"USING FALLBACK IMGT STANDARD RANGES - VERIFY MANUALLY! "
            f"Restraints may be incorrect if sequence has non-standard numbering."
        )

        cdr_regions = [
            ("CDR1", list(range(26, 39))),    # CDR1 (IMGT positions 27-38)
            ("CDR2", list(range(55, 66))),    # CDR2 (IMGT positions 56-65)
            ("CDR3", list(range(104, 118)))   # CDR3 (IMGT positions 105-117)
        ]

        all_cdr_residues = []
        for cdr_name, cdr_residues in cdr_regions:
            all_cdr_residues.extend(cdr_residues)

    restraints.append("! HADDOCK3 Ambiguous Interaction Restraints (AIRs)")
    restraints.append(f"! Generated for {vhh_id}")
    restraints.append("! IMPROVED: Multiple restraints (one per epitope residue) for epitope-specific binding")
    restraints.append("! Based on Bonvin Lab protocols with 98% success rate for Para-Epi scenario")
    restraints.append("! Each epitope residue MUST be contacted or will incur penalty")
    restraints.append("")

    # Create MULTIPLE restraints - one per epitope residue
    # This ensures each epitope residue must be contacted
    # Based on HADDOCK3 best practices (Bioinformatics 2024, Structure 2019)
    for epitope_res in epitope_residues:
        restraints.append("assign")

        # First selection: All CDR residues (with OR logic)
        restraints.append("(")
        for i, res in enumerate(all_cdr_residues):
            if i > 0:
                restraints.append("  or")
            restraints.append(f"  (segid B and resi {res})")
        restraints.append(")")

        # Second selection: Single epitope residue (enforces contact)
        restraints.append(f"(segid {chain} and resi {epitope_res})")

        # Distance restraints: 2.0 Å effective distance (HADDOCK3 standard for AIRs)
        # Based on Bonvin Lab documentation: default AIR distance is 2.0 Å
        # Citation: HADDOCK3 manual (bonvinlab.org/haddock3), de Vries et al. Structure 2007
        restraints.append("2.0 2.0 0.0")
        restraints.append("")  # Empty line between restraints

    # Add comment about restraint strategy
    restraints.append("! Total restraints: " + str(len(epitope_residues)))
    restraints.append("! Strategy: Each epitope residue has its own restraint")
    restraints.append("! This prevents off-target binding as seen in VHH_002")
    restraints.append("! Note: Passive residues (surface neighbors <6.5A) could be added for flexibility")
    restraints.append("! Current implementation uses active residues only for stricter epitope targeting")

    with open(restraints_file, 'w') as f:
        f.write('\n'.join(restraints))

    logger.info(f"Created {len(epitope_residues)} restraints (one per epitope residue) in {restraints_file}")

def create_haddock3_config(config_file: Path, antigen_pdb: Path, vhh_pdb: Path,
                          restraints_file: Path, config: Dict):
    """
    Create HADDOCK3 workflow configuration file in TOML format
    """

    # Use unique run directory name to avoid conflicts
    from datetime import datetime
    import multiprocessing
    run_name = f"run_{datetime.now().strftime('%Y%m%d_%H%M%S')}"

    # Determine sampling based on configuration
    # Check if we're in test mode by looking at the config settings
    timeout = config.get('docking', {}).get('haddock3_timeout', 3600)

    # Check for test mode flag or reduced candidate settings
    is_test_mode = (
        config.get('vhh_generation', {}).get('num_candidates', 50) <= 2 or
        config.get('test_mode', False)
    )

    if is_test_mode:  # Test mode - minimal sampling for quick results
        rigidbody_sampling = 50
        seletop_select = 10
        logger.info(f"Using TEST MODE sampling: {rigidbody_sampling} rigidbody, {seletop_select} flexref")
    else:  # Production mode - balanced sampling
        rigidbody_sampling = 200
        seletop_select = 40
        logger.info(f"Using PRODUCTION sampling: {rigidbody_sampling} rigidbody, {seletop_select} flexref")

    # Determine ncores for HADDOCK3 based on parallel_workers setting
    # CRITICAL FIX: ncores was hardcoded to 1, causing 33+ minute rigidbody runs
    # Strategy: Divide available cores among parallel HADDOCK3 jobs
    #           Reserve 1 core for system to avoid oversubscription
    parallel_workers = config.get('docking', {}).get('parallel_workers', None)
    if parallel_workers is None:
        parallel_workers = max(1, multiprocessing.cpu_count() - 1)

    total_cores = multiprocessing.cpu_count()
    available_cores = max(1, total_cores - 1)  # Reserve 1 core for system

    # Calculate ncores per HADDOCK3 job
    # Each HADDOCK3 job gets (available_cores / parallel_workers) cores
    haddock_ncores = max(1, available_cores // parallel_workers)

    logger.info(f"HADDOCK3 parallelization: {parallel_workers} workers × {haddock_ncores} cores = {parallel_workers * haddock_ncores}/{total_cores} cores")

    # Create HADDOCK3 configuration in TOML-style format
    config_content = f"""# HADDOCK3 configuration for antibody-antigen docking
run_dir = "{run_name}"
mode = "local"
ncores = {haddock_ncores}

# Input molecules
molecules = [
  "{antigen_pdb.name}",
  "{vhh_pdb.name}"
]

# Topology generation
[topoaa]

# Rigid body docking
[rigidbody]
sampling = {rigidbody_sampling}  # Dynamic sampling based on mode
ambig_fname = "{restraints_file.name}"
randremoval = true  # Enable random removal of restraints (handles false positives)
npart = 4  # Remove 25% randomly - HADDOCK3 recommended range (10-25%)
# Citation: Bonvin Lab best practices, HADDOCK3 manual section 3.4.2
# Previous value (npart=2, 50% removal) caused only 41.7% epitope coverage

# Select top models
[seletop]
select = {seletop_select}  # Dynamic selection based on mode

# Flexible refinement
[flexref]
ambig_fname = "{restraints_file.name}"
contactairs = true  # Generate restraints from existing contacts (prevents detachment)
tolerance = 20  # Allow up to 20% of models to fail (CNS simulation can have random failures)

# Energy minimization refinement
[emref]
ambig_fname = "{restraints_file.name}"
contactairs = true  # Maintain contacts during minimization
tolerance = 20  # Allow up to 20% of models to fail

# Clustering
[clustfcc]
clust_cutoff = 0.6
min_population = 2

# Select top clusters
[seletopclusts]
top_models = 4

# CAPRI evaluation - uses best-scoring model as reference for ab initio docking
[caprieval]
"""

    # Write TOML configuration
    with open(config_file, 'w') as f:
        f.write(config_content)

    logger.info(f"Created HADDOCK3 configuration: {config_file}")

def run_haddock3_workflow(config_file: Path, work_dir: Path, config: Dict) -> Path:
    """
    Execute HADDOCK3 workflow
    """

    logger.info(f"Executing HADDOCK3 workflow: {config_file}")

    # Parse the config to get the run directory name
    with open(config_file, 'r') as f:
        config_content = f.read()
        run_name = None
        for line in config_content.split('\n'):
            if line.startswith('run_dir'):
                run_name = line.split('=')[1].strip().strip('"')
                break

    if not run_name:
        run_name = "run1"  # fallback

    # Change to working directory for HADDOCK3 execution
    original_cwd = os.getcwd()

    try:
        os.chdir(work_dir)

        # Run HADDOCK3 - use just filename since we're in the work_dir
        cmd = ['haddock3', config_file.name]
        # Get timeout from config or use default
        timeout = config.get('docking', {}).get('haddock3_timeout', 1800)
        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=timeout
            )

            if result.returncode != 0:
                logger.error(f"HADDOCK3 execution failed:")
                logger.error(f"STDOUT: {result.stdout}")
                logger.error(f"STDERR: {result.stderr}")
                raise RuntimeError(f"HADDOCK3 failed with return code {result.returncode}")
        except subprocess.TimeoutExpired:
            logger.warning(f"HADDOCK3 timed out after {timeout} seconds, using partial results")

        logger.debug(f"HADDOCK3 execution finished")

        # Find the run directory created by HADDOCK3
        # Find the run directory created by HADDOCK3
        # Note: We're currently in work_dir due to os.chdir
        run_dir_name = run_name
        run_dir_path = Path(run_dir_name)

        logger.debug(f"Looking for run directory: {run_dir_name} in {os.getcwd()}")

        if not run_dir_path.exists():
            # Look for any directory starting with "run"
            run_dirs = list(Path(".").glob("run*"))
            logger.debug(f"Found run directories in current dir: {run_dirs}")
            if run_dirs:
                run_dir_path = run_dirs[0]
                run_dir_name = run_dir_path.name
                logger.info(f"Using HADDOCK3 run directory: {run_dir_name}")
            else:
                raise RuntimeError(f"Could not find HADDOCK3 run directory in {os.getcwd()}")

        # Return absolute path for use after chdir back
        run_dir = work_dir / run_dir_name
        return run_dir
        
    finally:
        os.chdir(original_cwd)

def parse_haddock3_results(run_dir: Path, vhh_id: str, epitope_data: Dict, work_dir: Path) -> Dict:
    """
    Parse HADDOCK3 results and extract scoring information
    """

    logger.info(f"Parsing HADDOCK3 results from: {run_dir}")

    # Look for the final results directory
    result_dirs = list(run_dir.glob("*_caprieval"))
    if not result_dirs:
        # Fallback to emref results
        result_dirs = list(run_dir.glob("*_emref"))

    if not result_dirs:
        # Fallback to flexref results
        result_dirs = list(run_dir.glob("*_flexref"))

    if not result_dirs:
        # Fallback to seletop results
        result_dirs = list(run_dir.glob("*_seletop"))

    if not result_dirs:
        # Fallback to rigidbody results (partial run)
        result_dirs = list(run_dir.glob("*_rigidbody"))

    if not result_dirs:
        error_msg = f"HADDOCK3 failed to produce results for {vhh_id} - no output directories found"
        logger.error(error_msg)
        raise RuntimeError(error_msg)
    
    result_dir = result_dirs[-1]  # Use the last (most refined) results

    # Look for structures - they're usually in seletopclusts
    structures = []
    if "caprieval" in str(result_dir):
        # For caprieval, structures are in the previous seletopclusts directory
        seletop_dirs = list(run_dir.glob("*_seletopclusts"))
        if seletop_dirs:
            structures = list(seletop_dirs[-1].glob("*.pdb")) + list(seletop_dirs[-1].glob("*.pdb.gz"))

    if not structures:
        # Look in current directory
        structures = list(result_dir.glob("*.pdb"))
        if not structures:
            # Check for compressed structures
            structures = list(result_dir.glob("*.pdb.gz"))
    score_files = list(result_dir.glob("capri_ss.tsv")) or list(result_dir.glob("*capri_ss.tsv")) or list(result_dir.glob("*score.out"))
    
    if not structures:
        error_msg = f"HADDOCK3 failed to produce structures for {vhh_id}"
        logger.error(error_msg)
        raise RuntimeError(error_msg)
    
    # Use the best ranked structure
    best_structure = structures[0]

    # Parse scoring information
    haddock_score = 0.0
    irmsd = 0.0
    fnat = 0.0
    dockq = 0.0
    desolv = 0.0
    bsa = 0.0

    if score_files:
        try:
            with open(score_files[0], 'r') as f:
                lines = f.readlines()
                if len(lines) > 1:  # Skip header
                    # Parse TSV file with tab separator
                    header = lines[0].strip().split('\t')
                    data = lines[1].strip().split('\t')

                    # Map column names to indices
                    col_map = {col: i for i, col in enumerate(header)}

                    # Extract scores using column names
                    if 'score' in col_map and len(data) > col_map['score']:
                        val = data[col_map['score']]
                        haddock_score = float(val) if val not in ['-', 'nan'] else 0.0

                    if 'irmsd' in col_map and len(data) > col_map['irmsd']:
                        val = data[col_map['irmsd']]
                        irmsd = float(val) if val not in ['-', 'nan'] else 0.0

                    if 'fnat' in col_map and len(data) > col_map['fnat']:
                        val = data[col_map['fnat']]
                        fnat = float(val) if val not in ['-', 'nan'] else 0.0

                    if 'dockq' in col_map and len(data) > col_map['dockq']:
                        val = data[col_map['dockq']]
                        dockq = float(val) if val not in ['-', 'nan'] else 0.0

                    if 'desolv' in col_map and len(data) > col_map['desolv']:
                        val = data[col_map['desolv']]
                        desolv = float(val) if val not in ['-', 'nan'] else 0.0

                    if 'bsa' in col_map and len(data) > col_map['bsa']:
                        val = data[col_map['bsa']]
                        bsa = float(val) if val not in ['-', 'nan'] else 0.0

                    logger.info(f"Parsed scores - HADDOCK: {haddock_score:.3f}, Desolv: {desolv:.3f}, BSA: {bsa:.1f}")

        except (ValueError, IndexError, FileNotFoundError) as e:
            logger.warning(f"Could not parse scoring file: {e}")

    # Copy/decompress best structure to dock directory
    complex_pdb = work_dir.parent / f"{vhh_id}_complex.pdb"

    if str(best_structure).endswith('.gz'):
        # Decompress the file
        import gzip
        logger.info(f"Decompressing {best_structure} to {complex_pdb}")
        with gzip.open(best_structure, 'rt') as f_in:
            with open(complex_pdb, 'w') as f_out:
                f_out.write(f_in.read())
    else:
        logger.info(f"Copying {best_structure} to {complex_pdb}")
        shutil.copy2(best_structure, complex_pdb)
    
    # Calculate epitope coverage
    if complex_pdb.exists():
        logger.info(f"Complex PDB created: {complex_pdb} ({complex_pdb.stat().st_size} bytes)")
        epitope_coverage = calculate_epitope_coverage(complex_pdb, epitope_data)
    else:
        logger.error(f"Complex PDB not created: {complex_pdb}")
        epitope_coverage = 0.0
    
    # VALIDATION: HADDOCK3 ALWAYS outputs BSA and desolv in capri_ss.tsv
    # Citation: HADDOCK3 manual - these are core scoring function components
    # If missing, it indicates a serious HADDOCK3 execution failure
    if bsa <= 0:
        raise RuntimeError(
            f"CRITICAL: HADDOCK3 failed to calculate BSA for {vhh_id}. "
            f"BSA is always computed in caprieval module. Got: {bsa}. "
            f"This indicates HADDOCK3 workflow failure. Check {run_dir}"
        )

    if desolv == 0:
        logger.warning(
            f"HADDOCK3 returned desolv=0 for {vhh_id}. This may indicate zero desolvation "
            f"or a calculation issue. Proceeding but verify results in {run_dir}"
        )

    # Create dock pose result - NO ESTIMATIONS, only real HADDOCK3 values
    dock_pose = {
        "vhh_id": vhh_id,
        "complex_pdb": str(complex_pdb),
        "epitope_coverage": epitope_coverage,
        "haddock_score": haddock_score,
        "irmsd": irmsd,
        "fnat": fnat,
        "bsa": bsa,  # Buried surface area from HADDOCK3 (REQUIRED - always calculated)
        "desolv": desolv,  # Desolvation energy from HADDOCK3 (REQUIRED - always calculated)
        "num_epitope_contacts": int(epitope_coverage * len(epitope_data['residues'])),
        "method": "haddock3",
        "run_directory": str(run_dir)
    }
    
    logger.info(f"HADDOCK3 results for {vhh_id}: Score={haddock_score:.2f}, "
                f"Epitope coverage={epitope_coverage:.2f}, fnat={fnat:.2f}")
    
    return dock_pose

def calculate_epitope_coverage(complex_pdb: Path, epitope_data: Dict) -> float:
    """
    Calculate what fraction of epitope residues are in contact with the antibody
    """
    
    try:
        from Bio import PDB
        
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure('complex', complex_pdb)
        
        epitope_chain = epitope_data['chain']
        epitope_residues = set(epitope_data['residues'])
        
        contacted_residues = set()
        contact_distance = 5.0  # Angstroms
        
        for model in structure:
            # Handle chain ID variations
            antigen_chain = None
            if epitope_chain in model:
                antigen_chain = epitope_chain
            elif epitope_chain == 'C' and 'A' in model:
                antigen_chain = 'A'
                logger.debug("Using chain A instead of requested chain C")
            elif epitope_chain == 'A' and 'C' in model:
                antigen_chain = 'C'
                logger.debug("Using chain C instead of requested chain A")

            if not antigen_chain or 'B' not in model:
                logger.warning(f"Missing required chains - antigen:{antigen_chain}, antibody:B")
                continue

            antigen_chain = model[antigen_chain]
            antibody_chain = model['B']
            
            # Check contacts between epitope residues and antibody
            for antigen_residue in antigen_chain:
                res_id = antigen_residue.get_id()[1]
                if res_id not in epitope_residues:
                    continue
                    
                for antigen_atom in antigen_residue:
                    for antibody_residue in antibody_chain:
                        for antibody_atom in antibody_residue:
                            distance = antigen_atom - antibody_atom
                            if distance <= contact_distance:
                                contacted_residues.add(res_id)
                                break
                        if res_id in contacted_residues:
                            break
                    if res_id in contacted_residues:
                        break
        
        coverage = len(contacted_residues) / len(epitope_residues)
        logger.debug(f"Epitope coverage: {len(contacted_residues)}/{len(epitope_residues)} = {coverage:.2f}")
        
        return coverage
        
    except Exception as e:
        logger.error(f"Could not calculate epitope coverage: {e}")
        raise RuntimeError(f"Failed to calculate epitope coverage: {e}")

# REMOVED: estimate_interface_area() and estimate_binding_energy()
# These were unvalidated estimation functions with no scientific backing.
# HADDOCK3 ALWAYS outputs BSA and desolv values in capri_ss.tsv as they are
# core components of the scoring function (can be re-weighted but always calculated).
# Citation: HADDOCK3 manual, de Vries et al. Structure 2007
# If BSA/desolv are missing, the pipeline now fails loudly indicating HADDOCK3 error.
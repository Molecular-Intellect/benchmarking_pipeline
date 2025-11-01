"""
Dataset loading and management utilities for benchmarking.

Handles loading of benchmark datasets, PDB fetching, and metadata generation.
"""

import json
import logging
import yaml
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import requests
from Bio import PDB
from Bio.PDB import PDBIO
import hashlib

logger = logging.getLogger(__name__)


def load_dataset_config(config_path: Path) -> Dict:
    """
    Load dataset configuration from YAML file.
    
    Args:
        config_path: Path to dataset configuration file
        
    Returns:
        Dataset configuration dictionary
    """
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    
    logger.info(f"Loaded dataset config with {len(config['complexes'])} complexes")
    return config


def fetch_pdb_structure(pdb_id: str, output_dir: Path) -> Path:
    """
    Fetch PDB structure from RCSB PDB.
    
    Args:
        pdb_id: PDB identifier
        output_dir: Directory to save PDB file
        
    Returns:
        Path to downloaded PDB file
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # RCSB PDB download URL
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_path = output_dir / f"{pdb_id}.pdb"
    
    if pdb_path.exists():
        logger.debug(f"PDB {pdb_id} already exists")
        return pdb_path
    
    logger.info(f"Fetching PDB structure {pdb_id}")
    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        
        with open(pdb_path, 'w') as f:
            f.write(response.text)
        
        logger.info(f"Downloaded PDB {pdb_id} to {pdb_path}")
        return pdb_path
        
    except Exception as e:
        logger.error(f"Failed to fetch PDB {pdb_id}: {e}")
        raise


def extract_chain_info(pdb_path: Path, antigen_chain: str, antibody_chain: str) -> Dict:
    """
    Extract chain information from PDB structure.
    
    Args:
        pdb_path: Path to PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        
    Returns:
        Dictionary with chain information
    """
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure('structure', pdb_path)
    
    chain_info = {
        'antigen_chain': {
            'id': antigen_chain,
            'residues': [],
            'sequence': '',
            'residue_count': 0
        },
        'antibody_chain': {
            'id': antibody_chain,
            'residues': [],
            'sequence': '',
            'residue_count': 0
        }
    }
    
    for model in structure:
        # Extract antigen chain
        if antigen_chain in model:
            antigen_chain_obj = model[antigen_chain]
            chain_info['antigen_chain']['residues'] = [
                residue.id[1] for residue in antigen_chain_obj
                if residue.id[0] == ' '  # Only standard residues
            ]
            chain_info['antigen_chain']['residue_count'] = len(chain_info['antigen_chain']['residues'])
            
            # Extract sequence
            sequence = []
            for residue in antigen_chain_obj:
                if residue.id[0] == ' ':
                    try:
                        sequence.append(residue.resname)
                    except:
                        pass
            chain_info['antigen_chain']['sequence'] = ''.join(sequence)
        
        # Extract antibody chain
        if antibody_chain in model:
            antibody_chain_obj = model[antibody_chain]
            chain_info['antibody_chain']['residues'] = [
                residue.id[1] for residue in antibody_chain_obj
                if residue.id[0] == ' '  # Only standard residues
            ]
            chain_info['antibody_chain']['residue_count'] = len(chain_info['antibody_chain']['residues'])
            
            # Extract sequence
            sequence = []
            for residue in antibody_chain_obj:
                if residue.id[0] == ' ':
                    try:
                        sequence.append(residue.resname)
                    except:
                        pass
            chain_info['antibody_chain']['sequence'] = ''.join(sequence)
    
    return chain_info


def calculate_interface_residues(
    pdb_path: Path, 
    antigen_chain: str, 
    antibody_chain: str, 
    distance_cutoff: float = 5.0
) -> Tuple[List[int], List[int]]:
    """
    Calculate interface residues between antigen and antibody.
    
    Args:
        pdb_path: Path to PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        distance_cutoff: Distance cutoff for interface definition (Å)
        
    Returns:
        Tuple of (antigen_interface_residues, antibody_interface_residues)
    """
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure('structure', pdb_path)
    
    antigen_residues = set()
    antibody_residues = set()
    
    for model in structure:
        if antigen_chain in model and antibody_chain in model:
            antigen_chain_obj = model[antigen_chain]
            antibody_chain_obj = model[antibody_chain]
            
            # Check all atom pairs
            for antigen_residue in antigen_chain_obj:
                for antibody_residue in antibody_chain_obj:
                    # Check all atom pairs between residues
                    for antigen_atom in antigen_residue:
                        for antibody_atom in antibody_residue:
                            distance = antigen_atom - antibody_atom
                            if distance <= distance_cutoff:
                                antigen_residues.add(antigen_residue.id[1])
                                antibody_residues.add(antibody_residue.id[1])
                                break
                        if antigen_residue.id[1] in antigen_residues:
                            break
    
    return sorted(list(antigen_residues)), sorted(list(antibody_residues))


def generate_metadata(
    complex_info: Dict,
    pdb_path: Path,
    sifts_dir: Path
) -> Dict:
    """
    Generate metadata for a complex.
    
    Args:
        complex_info: Complex information from dataset config
        pdb_path: Path to PDB file
        sifts_dir: Directory containing SIFTS files
        
    Returns:
        Metadata dictionary
    """
    from .sifts import map_epitope_residues
    
    # Extract chain information
    chain_info = extract_chain_info(
        pdb_path, 
        complex_info['antigen_chain'], 
        complex_info['antibody_chain']
    )
    
    # Calculate interface residues
    antigen_interface, antibody_interface = calculate_interface_residues(
        pdb_path,
        complex_info['antigen_chain'],
        complex_info['antibody_chain']
    )
    
    # Map epitope residues to PDB numbering
    try:
        pdb_epitope_residues = map_epitope_residues(
            complex_info['epitope_residues'],
            complex_info['uniprot_id'],
            complex_info['pdb_id'],
            complex_info['antigen_chain'],
            sifts_dir
        )
    except Exception as e:
        logger.warning(f"Could not map epitope residues: {e}")
        pdb_epitope_residues = complex_info['epitope_residues']
    
    # Calculate file hash
    with open(pdb_path, 'rb') as f:
        file_hash = hashlib.sha256(f.read()).hexdigest()
    
    metadata = {
        'complex_id': f"{complex_info['pdb_id']}_{complex_info['antigen_chain']}_{complex_info['antibody_chain']}",
        'pdb_id': complex_info['pdb_id'],
        'uniprot_id': complex_info['uniprot_id'],
        'description': complex_info.get('description', ''),
        'split': complex_info['split'],
        'chains': chain_info,
        'epitope_residues': {
            'uniprot': complex_info['epitope_residues'],
            'pdb': pdb_epitope_residues
        },
        'interface_residues': {
            'antigen': antigen_interface,
            'antibody': antibody_interface
        },
        'file_info': {
            'path': str(pdb_path),
            'hash': file_hash,
            'size_bytes': pdb_path.stat().st_size
        },
        'quality_metrics': {
            'antigen_residue_count': chain_info['antigen_chain']['residue_count'],
            'antibody_residue_count': chain_info['antibody_chain']['residue_count'],
            'epitope_residue_count': len(pdb_epitope_residues),
            'interface_residue_count': len(antigen_interface)
        }
    }
    
    return metadata


def process_dataset(
    config_path: Path,
    data_dir: Path,
    sifts_dir: Path,
    force_download: bool = False
) -> Dict[str, Dict]:
    """
    Process entire dataset: fetch PDBs, generate metadata, save to files.
    
    Args:
        config_path: Path to dataset configuration
        data_dir: Directory to store data
        sifts_dir: Directory to store SIFTS files
        force_download: Force re-download of existing files
        
    Returns:
        Dictionary mapping complex_id to metadata
    """
    # Load dataset configuration
    config = load_dataset_config(config_path)
    
    # Create directories
    pdb_raw_dir = data_dir / "pdb_raw"
    meta_dir = data_dir / "meta"
    pdb_raw_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)
    
    all_metadata = {}
    
    for complex_info in config['complexes']:
        complex_id = f"{complex_info['pdb_id']}_{complex_info['antigen_chain']}_{complex_info['antibody_chain']}"
        
        try:
            # Fetch PDB structure
            pdb_path = fetch_pdb_structure(complex_info['pdb_id'], pdb_raw_dir)
            
            # Generate metadata
            metadata = generate_metadata(complex_info, pdb_path, sifts_dir)
            
            # Save metadata
            meta_path = meta_dir / f"{complex_id}.json"
            with open(meta_path, 'w') as f:
                json.dump(metadata, f, indent=2)
            
            all_metadata[complex_id] = metadata
            logger.info(f"Processed complex {complex_id}")
            
        except Exception as e:
            logger.error(f"Failed to process complex {complex_id}: {e}")
            continue
    
    # Save summary
    summary_path = meta_dir / "dataset_summary.json"
    summary = {
        'total_complexes': len(all_metadata),
        'complexes': list(all_metadata.keys()),
        'splits': {
            split: [cid for cid, meta in all_metadata.items() 
                   if meta['split'] == split]
            for split in set(meta['split'] for meta in all_metadata.values())
        }
    }
    
    with open(summary_path, 'w') as f:
        json.dump(summary, f, indent=2)
    
    logger.info(f"Processed {len(all_metadata)} complexes")
    return all_metadata


def load_metadata(meta_dir: Path, complex_id: Optional[str] = None) -> Dict:
    """
    Load metadata for complexes.
    
    Args:
        meta_dir: Directory containing metadata files
        complex_id: Specific complex ID to load (None for all)
        
    Returns:
        Metadata dictionary
    """
    if complex_id:
        meta_path = meta_dir / f"{complex_id}.json"
        if meta_path.exists():
            with open(meta_path, 'r') as f:
                return json.load(f)
        else:
            raise FileNotFoundError(f"Metadata not found for {complex_id}")
    else:
        # Load all metadata
        all_metadata = {}
        for meta_path in meta_dir.glob("*.json"):
            if meta_path.name == "dataset_summary.json":
                continue
            complex_id = meta_path.stem
            with open(meta_path, 'r') as f:
                all_metadata[complex_id] = json.load(f)
        return all_metadata

"""
Box 1: Antigen Structure Fetch
Downloads and prepares antigen structure from RCSB PDB
"""

import os
import logging
import requests
from pathlib import Path
from typing import Dict

logger = logging.getLogger(__name__)

def fetch_antigen_structure(resolved_spec: Dict, config: Dict) -> str:
    """
    Fetch antigen structure from RCSB PDB
    
    Args:
        resolved_spec: ResolvedSpec from Box C
        config: Configuration dictionary
        
    Returns:
        Path to saved antigen PDB file
    """
    
    pdb_id = resolved_spec['target']['pdb_id'].lower()
    chain = resolved_spec['target']['chain']
    
    # Create output path
    antigen_dir = Path(config['paths']['antigen_dir'])
    antigen_dir.mkdir(parents=True, exist_ok=True)
    
    output_path = antigen_dir / f"{pdb_id}_{chain}.pdb"
    
    # Check if already downloaded
    if output_path.exists():
        logger.info(f"Antigen structure already exists: {output_path}")
        return str(output_path)
    
    # Download PDB file
    url = f"{config['rcsb']['api_base_url']}{pdb_id}.pdb"
    logger.info(f"Downloading PDB structure from: {url}")
    
    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        
        # Save full PDB temporarily
        temp_pdb = antigen_dir / f"{pdb_id}_full.pdb"
        with open(temp_pdb, 'w') as f:
            f.write(response.text)
        
        # Extract specific chain using BioPython
        extract_chain(temp_pdb, output_path, chain)
        
        # Clean up temp file
        temp_pdb.unlink()
        
        logger.info(f"Antigen structure saved to: {output_path}")
        return str(output_path)
        
    except Exception as e:
        error_msg = f"Failed to fetch PDB structure {pdb_id} from RCSB: {str(e)}"
        logger.error(error_msg)
        raise RuntimeError(error_msg)

def extract_chain(input_pdb: Path, output_pdb: Path, chain_id: str):
    """
    Extract specific chain from PDB file
    """
    try:
        from Bio import PDB
        
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure('antigen', input_pdb)
        
        # Create new structure with only the specified chain
        io = PDB.PDBIO()
        
        class ChainSelect(PDB.Select):
            def accept_chain(self, chain):
                return chain.get_id() == chain_id
        
        io.set_structure(structure)
        io.save(str(output_pdb), ChainSelect())
        
        logger.info(f"Extracted chain {chain_id} from PDB structure")
        
    except ImportError:
        logger.warning("BioPython not installed, using simple chain extraction")
        # Simple text-based chain extraction
        with open(input_pdb, 'r') as f_in, open(output_pdb, 'w') as f_out:
            for line in f_in:
                if line.startswith(('ATOM', 'HETATM')):
                    if len(line) > 21 and line[21] == chain_id:
                        f_out.write(line)
                elif line.startswith(('HEADER', 'TITLE', 'REMARK')):
                    f_out.write(line)
                elif line.startswith('END'):
                    f_out.write(line)
                    break

# REMOVED: No mock structures allowed - must use real PDB data only
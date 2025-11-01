"""
SIFTS (Structure Integration with Function, Taxonomy and Sequence) mapping utilities.

Provides functions to map between UniProt and PDB residue numbering using SIFTS data.
"""

import logging
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import requests
import gzip
import shutil

logger = logging.getLogger(__name__)


def download_sifts_xml(pdb_id: str, sifts_dir: Path) -> Path:
    """
    Download SIFTS XML file for a given PDB ID.
    
    Args:
        pdb_id: PDB identifier (e.g., "1N8Z")
        sifts_dir: Directory to store SIFTS files
        
    Returns:
        Path to downloaded XML file
    """
    sifts_dir.mkdir(parents=True, exist_ok=True)
    
    # SIFTS URL format
    url = f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{pdb_id.lower()}.xml.gz"
    xml_path = sifts_dir / f"{pdb_id.lower()}.xml"
    gz_path = sifts_dir / f"{pdb_id.lower()}.xml.gz"
    
    # Download if not exists
    if not xml_path.exists():
        logger.info(f"Downloading SIFTS XML for {pdb_id}")
        try:
            response = requests.get(url, timeout=30)
            response.raise_for_status()
            
            # Save compressed file
            with open(gz_path, 'wb') as f:
                f.write(response.content)
            
            # Decompress
            with gzip.open(gz_path, 'rb') as f_in:
                with open(xml_path, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            
            # Clean up compressed file
            gz_path.unlink()
            
        except Exception as e:
            logger.error(f"Failed to download SIFTS XML for {pdb_id}: {e}")
            raise
    else:
        logger.debug(f"SIFTS XML for {pdb_id} already exists")
    
    return xml_path


def parse_sifts_xml(xml_path: Path) -> Dict[str, Dict]:
    """
    Parse SIFTS XML file to extract UniProt-PDB mappings.
    
    Args:
        xml_path: Path to SIFTS XML file
        
    Returns:
        Dictionary mapping UniProt ID to PDB chain mappings
    """
    tree = ET.parse(xml_path)
    root = tree.getroot()
    
    mappings = {}
    
    # Parse each entity (protein chain)
    for entity in root.findall('.//entity'):
        entity_id = entity.get('entityId')
        
        # Get UniProt accession
        uniprot_ref = entity.find('.//crossRefDb[@dbSource="UniProt"]')
        if uniprot_ref is None:
            continue
            
        uniprot_id = uniprot_ref.get('dbAccessionId')
        if not uniprot_id:
            mappings[uniprot_id] = {
                'entity_id': entity_id,
                'chains': {},
                'residues': {}
            }
    
    # Parse residue mappings
    for residue in root.findall('.//residue'):
        entity_id = residue.get('entityId')
        chain_id = residue.get('chainId')
        pdb_resnum = residue.get('dbResNum')
        pdb_resname = residue.get('dbResName')
        
        # Get UniProt mapping
        uniprot_ref = residue.find('.//crossRefDb[@dbSource="UniProt"]')
        if uniprot_ref is None:
            continue
            
        uniprot_id = uniprot_ref.get('dbAccessionId')
        uniprot_resnum = uniprot_ref.get('dbResNum')
        
        if uniprot_id and uniprot_resnum and pdb_resnum:
            if uniprot_id not in mappings:
                mappings[uniprot_id] = {
                    'entity_id': entity_id,
                    'chains': {},
                    'residues': {}
                }
            
            # Store chain mapping
            if chain_id not in mappings[uniprot_id]['chains']:
                mappings[uniprot_id]['chains'][chain_id] = {
                    'entity_id': entity_id,
                    'residues': []
                }
            
            # Store residue mapping
            mappings[uniprot_id]['residues'][int(uniprot_resnum)] = {
                'pdb_resnum': int(pdb_resnum),
                'pdb_resname': pdb_resname,
                'chain_id': chain_id
            }
            
            mappings[uniprot_id]['chains'][chain_id]['residues'].append({
                'uniprot_resnum': int(uniprot_resnum),
                'pdb_resnum': int(pdb_resnum),
                'pdb_resname': pdb_resname
            })
    
    return mappings


def get_uniprot_to_pdb_mapping(
    uniprot_id: str, 
    pdb_id: str, 
    chain_id: str, 
    sifts_dir: Path
) -> Dict[int, int]:
    """
    Get mapping from UniProt residue numbers to PDB residue numbers.
    
    Args:
        uniprot_id: UniProt accession ID
        pdb_id: PDB identifier
        chain_id: PDB chain identifier
        sifts_dir: Directory containing SIFTS files
        
    Returns:
        Dictionary mapping UniProt residue numbers to PDB residue numbers
    """
    xml_path = download_sifts_xml(pdb_id, sifts_dir)
    mappings = parse_sifts_xml(xml_path)
    
    if uniprot_id not in mappings:
        raise ValueError(f"No SIFTS mapping found for UniProt ID {uniprot_id}")
    
    if chain_id not in mappings[uniprot_id]['chains']:
        raise ValueError(f"No mapping found for chain {chain_id} in {uniprot_id}")
    
    # Build UniProt -> PDB mapping
    uniprot_to_pdb = {}
    for residue in mappings[uniprot_id]['chains'][chain_id]['residues']:
        uniprot_resnum = residue['uniprot_resnum']
        pdb_resnum = residue['pdb_resnum']
        uniprot_to_pdb[uniprot_resnum] = pdb_resnum
    
    return uniprot_to_pdb


def get_pdb_to_uniprot_mapping(
    uniprot_id: str, 
    pdb_id: str, 
    chain_id: str, 
    sifts_dir: Path
) -> Dict[int, int]:
    """
    Get mapping from PDB residue numbers to UniProt residue numbers.
    
    Args:
        uniprot_id: UniProt accession ID
        pdb_id: PDB identifier
        chain_id: PDB chain identifier
        sifts_dir: Directory containing SIFTS files
        
    Returns:
        Dictionary mapping PDB residue numbers to UniProt residue numbers
    """
    xml_path = download_sifts_xml(pdb_id, sifts_dir)
    mappings = parse_sifts_xml(xml_path)
    
    if uniprot_id not in mappings:
        raise ValueError(f"No SIFTS mapping found for UniProt ID {uniprot_id}")
    
    if chain_id not in mappings[uniprot_id]['chains']:
        raise ValueError(f"No mapping found for chain {chain_id} in {uniprot_id}")
    
    # Build PDB -> UniProt mapping
    pdb_to_uniprot = {}
    for residue in mappings[uniprot_id]['chains'][chain_id]['residues']:
        uniprot_resnum = residue['uniprot_resnum']
        pdb_resnum = residue['pdb_resnum']
        pdb_to_uniprot[pdb_resnum] = uniprot_resnum
    
    return pdb_to_uniprot


def renumber_pdb(
    in_pdb: Path, 
    uniprot_id: str, 
    sifts_dir: Path, 
    out_pdb: Path
) -> Path:
    """
    Renumber PDB file using UniProt numbering scheme.
    
    Args:
        in_pdb: Input PDB file path
        uniprot_id: UniProt accession ID
        sifts_dir: Directory containing SIFTS files
        out_pdb: Output PDB file path
        
    Returns:
        Path to renumbered PDB file
    """
    from Bio import PDB
    from Bio.PDB import PDBIO
    
    # Parse PDB ID and chain from filename or extract from PDB
    pdb_id = in_pdb.stem.upper()
    
    # Read PDB structure
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure('structure', in_pdb)
    
    # Get SIFTS mapping
    try:
        # Try to get mapping for the first chain
        model = structure[0]
        chain_id = list(model.get_chains())[0].id
        
        pdb_to_uniprot = get_pdb_to_uniprot_mapping(
            uniprot_id, pdb_id, chain_id, sifts_dir
        )
        
    except Exception as e:
        logger.warning(f"Could not get SIFTS mapping: {e}")
        # Fallback: copy original file
        shutil.copy2(in_pdb, out_pdb)
        return out_pdb
    
    # Renumber residues
    for model in structure:
        for chain in model:
            for residue in chain:
                pdb_resnum = residue.id[1]
                if pdb_resnum in pdb_to_uniprot:
                    uniprot_resnum = pdb_to_uniprot[pdb_resnum]
                    # Update residue ID with UniProt numbering
                    residue.id = (residue.id[0], uniprot_resnum, residue.id[2])
    
    # Write renumbered structure
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(out_pdb))
    
    logger.info(f"Renumbered PDB saved to {out_pdb}")
    return out_pdb


def map_epitope_residues(
    epitope_residues: List[int],
    uniprot_id: str,
    pdb_id: str,
    chain_id: str,
    sifts_dir: Path
) -> List[int]:
    """
    Map epitope residues from UniProt numbering to PDB numbering.
    
    Args:
        epitope_residues: List of UniProt residue numbers
        uniprot_id: UniProt accession ID
        pdb_id: PDB identifier
        chain_id: PDB chain identifier
        sifts_dir: Directory containing SIFTS files
        
    Returns:
        List of PDB residue numbers
    """
    try:
        uniprot_to_pdb = get_uniprot_to_pdb_mapping(
            uniprot_id, pdb_id, chain_id, sifts_dir
        )
        
        pdb_residues = []
        for uniprot_resnum in epitope_residues:
            if uniprot_resnum in uniprot_to_pdb:
                pdb_residues.append(uniprot_to_pdb[uniprot_resnum])
            else:
                logger.warning(f"UniProt residue {uniprot_resnum} not found in PDB mapping")
        
        return pdb_residues
        
    except Exception as e:
        logger.error(f"Failed to map epitope residues: {e}")
        return epitope_residues  # Fallback to original numbering

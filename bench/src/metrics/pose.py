"""
Pose evaluation metrics for antibody-antigen complexes.

Implements DockQ, iRMSD, Fnat, BSA, and epitope adherence metrics.
"""

import logging
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np
from Bio import PDB
from Bio.PDB import PDBIO
import json

logger = logging.getLogger(__name__)


def calculate_irmsd(
    reference_pdb: Path,
    model_pdb: Path,
    interface_residues: List[int],
    chain_id: str
) -> float:
    """
    Calculate interface RMSD between reference and model structures.
    
    Args:
        reference_pdb: Path to reference PDB file
        model_pdb: Path to model PDB file
        interface_residues: List of interface residue numbers
        chain_id: Chain identifier
        
    Returns:
        Interface RMSD in Angstroms
    """
    parser = PDB.PDBParser(QUIET=True)
    
    # Load structures
    ref_structure = parser.get_structure('ref', reference_pdb)
    model_structure = parser.get_structure('model', model_pdb)
    
    # Extract interface atoms
    ref_atoms = []
    model_atoms = []
    
    for model in ref_structure:
        if chain_id in model:
            chain = model[chain_id]
            for residue in chain:
                if residue.id[1] in interface_residues:
                    for atom in residue:
                        if atom.name == 'CA':  # Use C-alpha atoms
                            ref_atoms.append(atom.coord)
    
    for model in model_structure:
        if chain_id in model:
            chain = model[chain_id]
            for residue in chain:
                if residue.id[1] in interface_residues:
                    for atom in residue:
                        if atom.name == 'CA':  # Use C-alpha atoms
                            model_atoms.append(atom.coord)
    
    if len(ref_atoms) != len(model_atoms):
        logger.warning(f"Mismatch in interface atom counts: {len(ref_atoms)} vs {len(model_atoms)}")
        return float('inf')
    
    if len(ref_atoms) == 0:
        logger.warning("No interface atoms found")
        return float('inf')
    
    # Calculate RMSD
    ref_coords = np.array(ref_atoms)
    model_coords = np.array(model_atoms)
    
    # Center coordinates
    ref_center = np.mean(ref_coords, axis=0)
    model_center = np.mean(model_coords, axis=0)
    
    ref_coords -= ref_center
    model_coords -= model_center
    
    # Calculate RMSD
    rmsd = np.sqrt(np.mean(np.sum((ref_coords - model_coords) ** 2, axis=1)))
    
    return float(rmsd)


def calculate_fnat(
    reference_pdb: Path,
    model_pdb: Path,
    antigen_chain: str,
    antibody_chain: str,
    distance_cutoff: float = 5.0
) -> float:
    """
    Calculate fraction of native contacts (Fnat).
    
    Args:
        reference_pdb: Path to reference PDB file
        model_pdb: Path to model PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        distance_cutoff: Distance cutoff for contact definition
        
    Returns:
        Fraction of native contacts (0-1)
    """
    parser = PDB.PDBParser(QUIET=True)
    
    # Load reference structure
    ref_structure = parser.get_structure('ref', reference_pdb)
    ref_contacts = set()
    
    for model in ref_structure:
        if antigen_chain in model and antibody_chain in model:
            antigen_chain_obj = model[antigen_chain]
            antibody_chain_obj = model[antibody_chain]
            
            # Find native contacts
            for antigen_residue in antigen_chain_obj:
                for antibody_residue in antibody_chain_obj:
                    for antigen_atom in antigen_residue:
                        for antibody_atom in antibody_residue:
                            distance = antigen_atom - antibody_atom
                            if distance <= distance_cutoff:
                                ref_contacts.add((antigen_residue.id[1], antibody_residue.id[1]))
                                break
                        if (antigen_residue.id[1], antibody_residue.id[1]) in ref_contacts:
                            break
    
    if len(ref_contacts) == 0:
        logger.warning("No native contacts found in reference structure")
        return 0.0
    
    # Load model structure
    model_structure = parser.get_structure('model', model_pdb)
    model_contacts = set()
    
    for model in model_structure:
        if antigen_chain in model and antibody_chain in model:
            antigen_chain_obj = model[antigen_chain]
            antibody_chain_obj = model[antibody_chain]
            
            # Find model contacts
            for antigen_residue in antigen_chain_obj:
                for antibody_residue in antibody_chain_obj:
                    for antigen_atom in antigen_residue:
                        for antibody_atom in antibody_residue:
                            distance = antigen_atom - antibody_atom
                            if distance <= distance_cutoff:
                                model_contacts.add((antigen_residue.id[1], antibody_residue.id[1]))
                                break
                        if (antigen_residue.id[1], antibody_residue.id[1]) in model_contacts:
                            break
    
    # Calculate Fnat
    common_contacts = ref_contacts.intersection(model_contacts)
    fnat = len(common_contacts) / len(ref_contacts)
    
    return float(fnat)


def calculate_bsa(
    pdb_path: Path,
    antigen_chain: str,
    antibody_chain: str
) -> float:
    """
    Calculate buried surface area (BSA) between antigen and antibody.
    
    Args:
        pdb_path: Path to PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        
    Returns:
        Buried surface area in square Angstroms
    """
    # This is a simplified BSA calculation
    # For production use, consider using more sophisticated tools like NACCESS
    
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure('structure', pdb_path)
    
    # Extract atoms from both chains
    antigen_atoms = []
    antibody_atoms = []
    
    for model in structure:
        if antigen_chain in model:
            chain = model[antigen_chain]
            for residue in chain:
                for atom in residue:
                    antigen_atoms.append(atom.coord)
        
        if antibody_chain in model:
            chain = model[antibody_chain]
            for residue in chain:
                for atom in residue:
                    antibody_atoms.append(atom.coord)
    
    if len(antigen_atoms) == 0 or len(antibody_atoms) == 0:
        logger.warning("No atoms found in one or both chains")
        return 0.0
    
    # Calculate approximate BSA using distance-based method
    # This is a simplified approach - for accurate BSA, use specialized tools
    antigen_coords = np.array(antigen_atoms)
    antibody_coords = np.array(antibody_atoms)
    
    # Find atoms within 5Å of the interface
    interface_atoms = 0
    for antigen_coord in antigen_coords:
        for antibody_coord in antibody_coords:
            distance = np.linalg.norm(antigen_coord - antibody_coord)
            if distance <= 5.0:
                interface_atoms += 1
                break
    
    # Approximate BSA (this is a rough estimate)
    # In practice, use tools like NACCESS or PyMOL
    bsa = interface_atoms * 4.0  # Rough estimate: 4Å² per interface atom
    
    return float(bsa)


def calculate_epitope_adherence(
    pdb_path: Path,
    epitope_residues: List[int],
    antigen_chain: str,
    antibody_chain: str,
    distance_cutoff: float = 5.0
) -> Dict[str, float]:
    """
    Calculate epitope adherence metrics.
    
    Args:
        pdb_path: Path to PDB file
        epitope_residues: List of epitope residue numbers
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        distance_cutoff: Distance cutoff for contact definition
        
    Returns:
        Dictionary with epitope adherence metrics
    """
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure('structure', pdb_path)
    
    # Find all contacts
    all_contacts = set()
    epitope_contacts = set()
    
    for model in structure:
        if antigen_chain in model and antibody_chain in model:
            antigen_chain_obj = model[antigen_chain]
            antibody_chain_obj = model[antibody_chain]
            
            for antigen_residue in antigen_chain_obj:
                for antibody_residue in antibody_chain_obj:
                    for antigen_atom in antigen_residue:
                        for antibody_atom in antibody_residue:
                            distance = antigen_atom - antibody_atom
                            if distance <= distance_cutoff:
                                all_contacts.add(antigen_residue.id[1])
                                if antigen_residue.id[1] in epitope_residues:
                                    epitope_contacts.add(antigen_residue.id[1])
                                break
                        if antigen_residue.id[1] in all_contacts:
                            break
    
    # Calculate metrics
    total_contacts = len(all_contacts)
    epitope_contact_count = len(epitope_contacts)
    
    if total_contacts == 0:
        adherence_fraction = 0.0
    else:
        adherence_fraction = epitope_contact_count / total_contacts
    
    # Calculate coverage of epitope residues
    epitope_coverage = len(epitope_contacts) / len(epitope_residues) if epitope_residues else 0.0
    
    # Calculate minimum distance to epitope
    min_distance = float('inf')
    for model in structure:
        if antigen_chain in model and antibody_chain in model:
            antigen_chain_obj = model[antigen_chain]
            antibody_chain_obj = model[antibody_chain]
            
            for antigen_residue in antigen_chain_obj:
                if antigen_residue.id[1] in epitope_residues:
                    for antibody_residue in antibody_chain_obj:
                        for antigen_atom in antigen_residue:
                            for antibody_atom in antibody_residue:
                                distance = antigen_atom - antibody_atom
                                min_distance = min(min_distance, distance)
    
    if min_distance == float('inf'):
        min_distance = 0.0
    
    return {
        'adherence_fraction': adherence_fraction,
        'epitope_coverage': epitope_coverage,
        'min_distance_to_epitope': min_distance,
        'total_contacts': total_contacts,
        'epitope_contacts': epitope_contact_count
    }


def calculate_dockq(
    reference_pdb: Path,
    model_pdb: Path,
    antigen_chain: str,
    antibody_chain: str
) -> float:
    """
    Calculate DockQ score for pose quality assessment.
    
    Args:
        reference_pdb: Path to reference PDB file
        model_pdb: Path to model PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        
    Returns:
        DockQ score (0-1, higher is better)
    """
    # DockQ calculation requires specialized tools
    # This is a simplified implementation using basic metrics
    
    try:
        # Calculate component metrics
        irmsd = calculate_irmsd(reference_pdb, model_pdb, [], antigen_chain)
        fnat = calculate_fnat(reference_pdb, model_pdb, antigen_chain, antibody_chain)
        
        # Simplified DockQ calculation
        # Real DockQ uses more sophisticated scoring
        if irmsd == float('inf') or irmsd > 10.0:
            dockq = 0.0
        elif irmsd <= 1.0 and fnat >= 0.5:
            dockq = 1.0
        elif irmsd <= 2.0 and fnat >= 0.3:
            dockq = 0.8
        elif irmsd <= 4.0 and fnat >= 0.1:
            dockq = 0.5
        else:
            dockq = 0.2
        
        return float(dockq)
        
    except Exception as e:
        logger.error(f"Failed to calculate DockQ: {e}")
        return 0.0


def evaluate_pose(
    reference_pdb: Path,
    model_pdb: Path,
    antigen_chain: str,
    antibody_chain: str,
    epitope_residues: List[int],
    interface_residues: List[int]
) -> Dict[str, float]:
    """
    Comprehensive pose evaluation.
    
    Args:
        reference_pdb: Path to reference PDB file
        model_pdb: Path to model PDB file
        antigen_chain: Antigen chain identifier
        antibody_chain: Antibody chain identifier
        epitope_residues: List of epitope residue numbers
        interface_residues: List of interface residue numbers
        
    Returns:
        Dictionary with all evaluation metrics
    """
    logger.info(f"Evaluating pose: {model_pdb}")
    
    try:
        # Calculate all metrics
        irmsd = calculate_irmsd(reference_pdb, model_pdb, interface_residues, antigen_chain)
        fnat = calculate_fnat(reference_pdb, model_pdb, antigen_chain, antibody_chain)
        bsa = calculate_bsa(model_pdb, antigen_chain, antibody_chain)
        dockq = calculate_dockq(reference_pdb, model_pdb, antigen_chain, antibody_chain)
        epitope_metrics = calculate_epitope_adherence(
            model_pdb, epitope_residues, antigen_chain, antibody_chain
        )
        
        metrics = {
            'dockq': dockq,
            'irmsd': irmsd,
            'fnat': fnat,
            'bsa': bsa,
            'epitope_adherence': epitope_metrics['adherence_fraction'],
            'epitope_coverage': epitope_metrics['epitope_coverage'],
            'min_distance_to_epitope': epitope_metrics['min_distance_to_epitope'],
            'total_contacts': epitope_metrics['total_contacts'],
            'epitope_contacts': epitope_metrics['epitope_contacts']
        }
        
        logger.info(f"Pose evaluation complete: DockQ={dockq:.3f}, iRMSD={irmsd:.2f}, Fnat={fnat:.3f}")
        return metrics
        
    except Exception as e:
        logger.error(f"Pose evaluation failed: {e}")
        return {
            'dockq': 0.0,
            'irmsd': float('inf'),
            'fnat': 0.0,
            'bsa': 0.0,
            'epitope_adherence': 0.0,
            'epitope_coverage': 0.0,
            'min_distance_to_epitope': float('inf'),
            'total_contacts': 0,
            'epitope_contacts': 0
        }

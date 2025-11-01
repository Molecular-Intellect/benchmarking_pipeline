"""
Box 2: Epitope Retrieval & Mapping
Maps epitope residues to the antigen structure
"""

import json
import logging
from pathlib import Path
from typing import Dict, List

logger = logging.getLogger(__name__)

def map_epitopes(resolved_spec: Dict, antigen_path: str, config: Dict) -> Dict:
    """
    Map epitope residues to the antigen structure
    
    Args:
        resolved_spec: ResolvedSpec from Box C
        antigen_path: Path to antigen PDB file
        config: Configuration dictionary
        
    Returns:
        Epitope data dictionary
    """
    
    # Get epitope residues from resolved spec
    epitope_residues = resolved_spec['epitope']['residues']
    epitope_chain = resolved_spec['epitope']['chain']
    
    # Validate epitope residues exist in structure
    validated_residues = validate_residues_in_structure(
        antigen_path, epitope_chain, epitope_residues
    )
    
    # Identify epitope regions (continuous segments and discontinuous groups)
    epitope_regions = identify_epitope_regions(validated_residues)

    # Create epitope data structure
    epitope_data = {
        "target": resolved_spec['target'],
        "epitope_type": resolved_spec['epitope']['type'],
        "description": resolved_spec['epitope']['description'],
        "chain": epitope_chain,
        "residues": validated_residues,
        "num_residues": len(validated_residues),
        "regions": epitope_regions,
        "is_continuous": is_continuous_epitope(validated_residues),
        "centroid": calculate_epitope_centroid(antigen_path, epitope_chain, validated_residues)
    }
    
    # Save epitope data
    output_path = Path(config['paths']['antigen_dir']) / "epitope_map.json"
    with open(output_path, 'w') as f:
        json.dump(epitope_data, f, indent=2)
    
    logger.info(f"Epitope mapped: {len(validated_residues)} residues")
    logger.info(f"Epitope regions: {len(epitope_regions)} region(s), "
                f"Type: {'Continuous' if epitope_data['is_continuous'] else 'Discontinuous'}")
    
    return epitope_data

def validate_residues_in_structure(pdb_path: str, chain: str, residues: List[int]) -> List[int]:
    """
    Validate that residues exist in the PDB structure

    Validates:
    - Chain exists in PDB
    - Residues exist in the specified chain
    - Uses BioPython standard residue ID format: (hetflag, resseq, icode)
      where hetflag=' ' for amino acids, resseq=residue number, icode=' ' for no insertion

    Returns:
        List of validated residue numbers that exist in the structure

    Raises:
        ValueError: If chain doesn't exist or no residues validated
    """
    validated = []

    try:
        # Try using BioPython
        from Bio import PDB

        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure('antigen', pdb_path)

        # Get first model
        model = structure[0]

        # Validate chain exists
        if chain not in model:
            available_chains = [c.id for c in model.get_chains()]
            raise ValueError(
                f"Chain '{chain}' not found in PDB structure. "
                f"Available chains: {', '.join(available_chains)}"
            )

        chain_obj = model[chain]

        # Validate each residue using BioPython standard format
        # Residue ID = (hetero_flag, sequence_id, insertion_code)
        # For standard amino acids: (' ', residue_num, ' ')
        for residue_num in residues:
            try:
                # Standard amino acid residue ID format
                if (' ', residue_num, ' ') in chain_obj:
                    validated.append(residue_num)
                else:
                    logger.warning(f"Residue {residue_num} not found in chain {chain}")
            except KeyError:
                logger.warning(f"Residue {residue_num} not found in chain {chain}")

        # Require at least some validated residues
        if not validated:
            raise ValueError(
                f"No epitope residues validated in structure! "
                f"Requested {len(residues)} residues but found 0. "
                f"This indicates residue numbering mismatch between IEDB/database and PDB structure. "
                f"Check: 1) Correct PDB file, 2) Correct chain, 3) Residue numbering scheme"
            )
            
    except ImportError:
        # BioPython not available, use simple PDB parsing
        # PDB format: columns 22-26 contain residue sequence number
        # Column 21 contains chain identifier
        logger.warning("BioPython not available - using basic PDB parsing. Install BioPython for better validation.")

        residues_in_pdb = set()
        chain_found = False

        with open(pdb_path, 'r') as f:
            for line in f:
                if line.startswith('ATOM'):  # Only ATOM records, not HETATM
                    if len(line) > 26:
                        line_chain = line[21]
                        if line_chain == chain:
                            chain_found = True
                            try:
                                res_num = int(line[22:26].strip())
                                residues_in_pdb.add(res_num)
                            except ValueError:
                                pass  # Skip malformed residue numbers

        # Validate chain was found
        if not chain_found:
            raise ValueError(
                f"Chain '{chain}' not found in PDB structure using basic parsing. "
                f"Check PDB file format and chain identifier."
            )

        # Validate residues
        validated = [r for r in residues if r in residues_in_pdb]

        if not validated:
            raise ValueError(
                f"No epitope residues validated in structure! "
                f"Requested {len(residues)} residues but found 0. "
                f"Residues in chain {chain}: {sorted(list(residues_in_pdb))[:20]}... "
                f"(showing first 20)"
            )
    
    logger.info(f"Validated {len(validated)}/{len(residues)} epitope residues in structure")
    return validated

def calculate_epitope_centroid(pdb_path: str, chain: str, residues: List[int]) -> List[float]:
    """
    Calculate the geometric centroid of epitope residues
    """
    coordinates = []
    
    try:
        from Bio import PDB
        
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure('antigen', pdb_path)
        
        for model in structure:
            if chain in model:
                chain_obj = model[chain]
                for residue_num in residues:
                    try:
                        residue = chain_obj[(' ', residue_num, ' ')]
                        # Get CA atom coordinates
                        if 'CA' in residue:
                            coord = residue['CA'].get_coord()
                            coordinates.append(coord)
                    except:
                        pass
        
        if coordinates:
            import numpy as np
            centroid = np.mean(coordinates, axis=0).tolist()
        else:
            raise ValueError("Could not calculate epitope centroid - no coordinates found")
            
    except ImportError:
        raise ImportError("BioPython is required for epitope centroid calculation. Install with: pip install biopython")
    
    logger.info(f"Epitope centroid: [{centroid[0]:.1f}, {centroid[1]:.1f}, {centroid[2]:.1f}]")
    return centroid

def identify_epitope_regions(residues: List[int]) -> List[Dict]:
    """
    Identify continuous and discontinuous regions in the epitope.

    Uses scientifically validated gap threshold of ≤3 residues for defining
    continuous regions (Sivalingam & Shepherd 2012, PMC3657695).

    A region is considered continuous if residues are within 3 positions of each other
    in the sequence. Regions separated by >3 residues are classified as separate.

    Returns a list of regions, where each region is a dict with:
    - 'type': 'continuous' or 'discontinuous' (based on size)
    - 'residues': list of residue numbers in this region
    - 'start': first residue number
    - 'end': last residue number
    - 'size': number of residues

    Scientific basis:
    - Gap threshold ≤3: Standard in epitope analysis (85-88% of discontinuous
      epitopes fit this definition)
    - Continuous classification: ≥3 consecutive residues
    - Reference: Sivalingam GN, Shepherd AJ (2012) "An analysis of B-cell
      epitope discontinuity" Mol Immunol 51:304-309
    """
    if not residues:
        return []

    sorted_residues = sorted(residues)
    regions = []
    current_region = [sorted_residues[0]]

    # Group residues into regions based on gap threshold
    for i in range(1, len(sorted_residues)):
        gap = sorted_residues[i] - sorted_residues[i-1]

        # Gap ≤3: Same region (scientifically validated threshold)
        if gap <= 3:
            current_region.append(sorted_residues[i])
        else:
            # Gap >3: Start new region
            regions.append({
                'type': 'continuous' if len(current_region) >= 3 else 'discontinuous',
                'residues': current_region,
                'start': current_region[0],
                'end': current_region[-1],
                'size': len(current_region)
            })
            current_region = [sorted_residues[i]]

    # Add final region
    regions.append({
        'type': 'continuous' if len(current_region) >= 3 else 'discontinuous',
        'residues': current_region,
        'start': current_region[0],
        'end': current_region[-1],
        'size': len(current_region)
    })

    return regions

def is_continuous_epitope(residues: List[int], gap_threshold: int = 3) -> bool:
    """
    Determine if epitope is continuous (linear) or discontinuous (conformational).

    An epitope is continuous if all residues are within gap_threshold of each
    other in the primary sequence. This is the standard definition used in
    immunology and structural biology.

    Args:
        residues: List of residue numbers
        gap_threshold: Maximum gap between residues (default: 3)
                      Based on Sivalingam & Shepherd 2012

    Returns:
        True if continuous (linear), False if discontinuous (conformational)

    Scientific basis:
    - Continuous epitopes: Sequential amino acids in primary structure
    - Discontinuous epitopes: Residues brought together by 3D folding
    - Gap threshold of 3: Allows minor loops while maintaining linearity
    - ~90% of B-cell epitopes are discontinuous (conformational)

    Note: The distinction between linear and conformational is somewhat
    artificial, as linear peptides also adopt specific 3D conformations.
    However, this classification is useful for experimental design.
    """
    if not residues or len(residues) == 1:
        return True

    sorted_residues = sorted(residues)

    # Check all consecutive pairs
    for i in range(1, len(sorted_residues)):
        gap = sorted_residues[i] - sorted_residues[i-1]
        if gap > gap_threshold:
            return False  # Discontinuous epitope

    return True  # Continuous epitope
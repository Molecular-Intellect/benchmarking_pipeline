"""
Structure Analyzer - Calculate Epitope Features from 3D Structure

Calculates critical epitope prediction features based on scientific consensus:
- Surface accessibility (SASA) - MOST IMPORTANT per research
- Hydrophilicity
- Flexibility (B-factors)
- Secondary structure

Based on research:
- EPCES consensus scoring (BMC Bioinformatics 2009)
- PMC5227168 (Introduction to B-Cell Epitope Mapping)
"""

import logging
from typing import Dict, List, Optional, Tuple
from pathlib import Path
import numpy as np

logger = logging.getLogger(__name__)


class StructureAnalyzer:
    """
    Analyzes PDB structures to extract epitope-relevant features

    Uses BioPython for structural analysis
    """

    # Kyte-Doolittle hydrophobicity scale
    # More positive = hydrophobic, More negative = hydrophilic
    # Hydrophilic residues preferred for epitopes
    HYDROPHOBICITY_SCALE = {
        'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5,
        'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4, 'THR': -0.7, 'SER': -0.8,
        'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5,
        'GLN': -3.5, 'ASP': -3.5, 'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5
    }

    def __init__(self):
        """Initialize structure analyzer"""
        self._check_dependencies()

    def _check_dependencies(self):
        """Check if required libraries are available"""
        try:
            from Bio import PDB
            self.biopython_available = True
        except ImportError:
            logger.warning("BioPython not available - structure analysis will be limited")
            self.biopython_available = False

    def calculate_residue_features(
        self,
        pdb_path: str,
        chain_id: str,
        residue_numbers: List[int]
    ) -> Dict[int, Dict[str, float]]:
        """
        Calculate epitope-relevant features for residues

        Args:
            pdb_path: Path to PDB file
            chain_id: Chain identifier
            residue_numbers: List of residue numbers to analyze

        Returns:
            Dictionary mapping residue_number → {
                'sasa': Surface accessibility (0-1, normalized)
                'hydrophilicity': Hydrophilicity score (-4.5 to 4.5)
                'flexibility': B-factor (flexibility indicator)
                'secondary_structure': 'H' (helix), 'E' (sheet), 'C' (coil)
            }
        """
        if not self.biopython_available:
            logger.warning("BioPython not available - returning default features")
            return {res: self._default_features() for res in residue_numbers}

        try:
            from Bio import PDB

            parser = PDB.PDBParser(QUIET=True)
            structure = parser.get_structure('protein', pdb_path)
            model = structure[0]

            if chain_id not in model:
                logger.error(f"Chain {chain_id} not found in structure")
                return {res: self._default_features() for res in residue_numbers}

            chain = model[chain_id]

            # Calculate SASA (surface accessibility)
            sasa_dict = self._calculate_sasa(structure, chain_id, residue_numbers)

            # Calculate other features
            features = {}
            for res_num in residue_numbers:
                res_id = (' ', res_num, ' ')

                if res_id not in chain:
                    features[res_num] = self._default_features()
                    continue

                residue = chain[res_id]
                res_name = residue.get_resname()

                # Get SASA
                sasa = sasa_dict.get(res_num, 0.5)  # Default to moderate if not calculated

                # Get hydrophilicity (negative of hydrophobicity)
                hydrophobicity = self.HYDROPHOBICITY_SCALE.get(res_name, 0.0)
                hydrophilicity = -hydrophobicity / 4.5  # Normalize to ~[-1, 1]

                # Get flexibility (B-factor)
                b_factors = [atom.get_bfactor() for atom in residue.get_atoms()]
                avg_b_factor = np.mean(b_factors) if b_factors else 50.0

                # Normalize B-factor to [0, 1] (typical range 10-100)
                flexibility = min(1.0, max(0.0, (avg_b_factor - 10) / 90))

                # Secondary structure (simplified - would need DSSP for accuracy)
                secondary_structure = 'C'  # Default to coil

                features[res_num] = {
                    'sasa': sasa,
                    'hydrophilicity': hydrophilicity,
                    'flexibility': flexibility,
                    'secondary_structure': secondary_structure
                }

            logger.info(f"Calculated features for {len(features)} residues")
            return features

        except Exception as e:
            logger.error(f"Structure analysis failed: {e}")
            return {res: self._default_features() for res in residue_numbers}

    def _calculate_sasa(
        self,
        structure,
        chain_id: str,
        residue_numbers: List[int]
    ) -> Dict[int, float]:
        """
        Calculate surface accessibility using BioPython SASA

        Returns normalized SASA (0 = buried, 1 = fully exposed)
        """
        try:
            from Bio.PDB.SASA import ShrakeRupley

            # Calculate SASA using Shrake-Rupley algorithm
            sr = ShrakeRupley()
            sr.compute(structure, level="R")  # Residue level

            # Extract SASA for our residues
            sasa_dict = {}
            model = structure[0]
            chain = model[chain_id]

            # Maximum theoretical SASA values for normalization (Tien et al. 2013)
            MAX_SASA = {
                'ALA': 129, 'ARG': 274, 'ASN': 195, 'ASP': 193, 'CYS': 167,
                'GLN': 225, 'GLU': 223, 'GLY': 104, 'HIS': 224, 'ILE': 197,
                'LEU': 201, 'LYS': 236, 'MET': 224, 'PHE': 240, 'PRO': 159,
                'SER': 155, 'THR': 172, 'TRP': 285, 'TYR': 263, 'VAL': 174
            }

            for res_num in residue_numbers:
                res_id = (' ', res_num, ' ')

                if res_id in chain:
                    residue = chain[res_id]
                    res_name = residue.get_resname()

                    # Get SASA from BioPython calculation
                    sasa_value = residue.sasa if hasattr(residue, 'sasa') else None

                    if sasa_value is not None:
                        # Normalize by maximum theoretical SASA
                        max_sasa = MAX_SASA.get(res_name, 200)  # Default if unknown
                        normalized_sasa = min(1.0, sasa_value / max_sasa)
                        sasa_dict[res_num] = normalized_sasa
                    else:
                        sasa_dict[res_num] = 0.5  # Default to moderate

            logger.info(f"SASA calculated for {len(sasa_dict)} residues")
            return sasa_dict

        except ImportError:
            logger.warning("BioPython SASA module not available - using defaults")
            return {res: 0.5 for res in residue_numbers}
        except Exception as e:
            logger.warning(f"SASA calculation failed: {e} - using defaults")
            return {res: 0.5 for res in residue_numbers}

    def _default_features(self) -> Dict[str, float]:
        """Return default features when calculation fails"""
        return {
            'sasa': 0.5,              # Moderate accessibility
            'hydrophilicity': 0.0,     # Neutral
            'flexibility': 0.5,        # Moderate
            'secondary_structure': 'C' # Coil
        }

    def calculate_epitope_score(
        self,
        residue_features: Dict[int, Dict[str, float]]
    ) -> float:
        """
        Calculate aggregate epitope quality score from residue features

        Based on research consensus:
        - High surface accessibility → High score
        - High hydrophilicity → High score
        - High flexibility → High score
        - Loop/coil regions → High score

        Returns:
            Score 0-1 where 1 is ideal epitope characteristics
        """
        if not residue_features:
            return 0.0

        # Weight based on research (surface accessibility is most important)
        WEIGHT_SASA = 0.40          # Surface accessibility - CRITICAL
        WEIGHT_HYDROPHILICITY = 0.30  # Hydrophilic regions preferred
        WEIGHT_FLEXIBILITY = 0.20     # Flexible regions (loops) preferred
        WEIGHT_SECONDARY = 0.10       # Coil > Sheet > Helix

        scores = []
        for features in residue_features.values():
            # Surface accessibility score
            sasa_score = features['sasa']

            # Hydrophilicity score (convert -1 to 1 range → 0 to 1)
            hydro_score = (features['hydrophilicity'] + 1) / 2

            # Flexibility score
            flex_score = features['flexibility']

            # Secondary structure score
            ss = features['secondary_structure']
            ss_score = 1.0 if ss == 'C' else (0.5 if ss == 'E' else 0.3)  # Coil > Sheet > Helix

            # Weighted average
            residue_score = (
                sasa_score * WEIGHT_SASA +
                hydro_score * WEIGHT_HYDROPHILICITY +
                flex_score * WEIGHT_FLEXIBILITY +
                ss_score * WEIGHT_SECONDARY
            )

            scores.append(residue_score)

        # Return average score across all residues
        return float(np.mean(scores))

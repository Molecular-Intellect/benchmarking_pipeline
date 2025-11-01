"""
SIFTS Mapping Module - PDB/UniProt Residue Number Conversion

Handles the critical problem of residue numbering mismatches between:
- IEDB epitopes (use UniProt numbering)
- PDB structures (use author numbering)

Uses PDBe SIFTS API for accurate residue mapping.
"""

import requests
import logging
from typing import Dict, List, Optional, Tuple
from pathlib import Path
import json

logger = logging.getLogger(__name__)


class SIFTSMapper:
    """
    Maps residue numbers between UniProt and PDB using SIFTS

    SIFTS (Structure Integration with Function, Taxonomy and Sequences) provides
    up-to-date residue-level mapping between UniProt and PDB entries.

    API: https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id}
    """

    BASE_URL = "https://www.ebi.ac.uk/pdbe/api/mappings"
    CACHE_DIR = Path("data/sifts_cache")

    def __init__(self, use_cache: bool = True):
        """
        Initialize SIFTS mapper

        Args:
            use_cache: Cache SIFTS mappings locally (recommended)
        """
        self.use_cache = use_cache
        if use_cache:
            self.CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def get_uniprot_to_pdb_mapping(
        self,
        pdb_id: str,
        chain_id: str,
        uniprot_id: Optional[str] = None
    ) -> Optional[Dict[int, int]]:
        """
        Get mapping from UniProt residue numbers to PDB residue numbers

        Args:
            pdb_id: PDB identifier (e.g., "1N8Z")
            chain_id: Chain identifier (e.g., "A")
            uniprot_id: Optional UniProt ID to filter mapping

        Returns:
            Dictionary mapping UniProt positions → PDB positions
            Example: {557: 170, 558: 171, ...} means UniProt 557 → PDB 170

        Raises:
            ValueError: If mapping not found or API fails
        """
        pdb_id = pdb_id.lower()

        # Check cache first
        if self.use_cache:
            cached = self._load_from_cache(pdb_id, chain_id)
            if cached:
                return cached

        # Fetch from SIFTS API
        try:
            url = f"{self.BASE_URL}/uniprot/{pdb_id}"
            logger.info(f"Fetching SIFTS mapping from {url}")

            response = requests.get(url, timeout=10)
            response.raise_for_status()

            data = response.json()

            # Parse mapping for the specific chain
            mapping = self._parse_sifts_response(data, pdb_id, chain_id, uniprot_id)

            if not mapping:
                logger.warning(f"No SIFTS mapping found for {pdb_id} chain {chain_id}")
                return None

            # Cache the result
            if self.use_cache:
                self._save_to_cache(pdb_id, chain_id, mapping)

            logger.info(f"SIFTS mapping: {len(mapping)} residues mapped for {pdb_id}:{chain_id}")
            return mapping

        except requests.exceptions.RequestException as e:
            logger.error(f"SIFTS API request failed: {e}")
            raise ValueError(f"Could not fetch SIFTS mapping for {pdb_id}: {e}")

    def convert_uniprot_to_pdb_residues(
        self,
        uniprot_residues: List[int],
        pdb_id: str,
        chain_id: str,
        uniprot_id: Optional[str] = None
    ) -> Tuple[List[int], List[int]]:
        """
        Convert UniProt residue numbers to PDB residue numbers

        Args:
            uniprot_residues: List of UniProt residue numbers (e.g., [557, 558, 559])
            pdb_id: PDB identifier
            chain_id: Chain identifier
            uniprot_id: Optional UniProt ID

        Returns:
            Tuple of (mapped_pdb_residues, unmapped_uniprot_residues)
            - mapped_pdb_residues: PDB residue numbers that were successfully mapped
            - unmapped_uniprot_residues: UniProt residues with no PDB mapping

        Example:
            Input: [557, 558, 999] (UniProt)
            Output: ([170, 171], [999])  # 999 not in structure
        """
        mapping = self.get_uniprot_to_pdb_mapping(pdb_id, chain_id, uniprot_id)

        if not mapping:
            logger.warning(f"No SIFTS mapping available - cannot convert residues")
            return [], uniprot_residues

        mapped = []
        unmapped = []

        for uniprot_res in uniprot_residues:
            if uniprot_res in mapping:
                mapped.append(mapping[uniprot_res])
            else:
                unmapped.append(uniprot_res)

        if unmapped:
            logger.warning(f"{len(unmapped)} UniProt residues not found in PDB structure: {unmapped[:10]}...")

        logger.info(f"SIFTS conversion: {len(mapped)}/{len(uniprot_residues)} residues mapped")
        return mapped, unmapped

    def _parse_sifts_response(
        self,
        data: Dict,
        pdb_id: str,
        chain_id: str,
        uniprot_id: Optional[str] = None
    ) -> Dict[int, int]:
        """
        Parse SIFTS API response to extract UniProt → PDB mapping

        SIFTS API structure:
        {
          "PDB_ID": {
            "UniProt": {
              "UNIPROT_ACC": {
                "mappings": [{
                  "chain_id": "A",
                  "unp_start": 1,
                  "unp_end": 100,
                  "start": {"residue_number": 1},
                  "end": {"residue_number": 100},
                  "struct_asym_id": "A"
                }]
              }
            }
          }
        }
        """
        mapping = {}

        pdb_id = pdb_id.lower()

        if pdb_id not in data:
            return mapping

        uniprot_section = data[pdb_id].get('UniProt', {})

        # If specific UniProt ID provided, use only that
        if uniprot_id:
            uniprot_entries = {uniprot_id: uniprot_section.get(uniprot_id, {})}
        else:
            uniprot_entries = uniprot_section

        for uniprot_acc, uniprot_data in uniprot_entries.items():
            mappings_list = uniprot_data.get('mappings', [])

            for mapping_entry in mappings_list:
                # Check if this mapping is for our chain
                if mapping_entry.get('chain_id') != chain_id:
                    continue

                # Extract ranges
                unp_start = mapping_entry.get('unp_start')
                unp_end = mapping_entry.get('unp_end')

                # Use author_residue_number (what's in PDB file), fallback to residue_number
                start_info = mapping_entry.get('start', {})
                end_info = mapping_entry.get('end', {})
                start_residue = start_info.get('author_residue_number') or start_info.get('residue_number')
                end_residue = end_info.get('author_residue_number') or end_info.get('residue_number')

                if not all([unp_start, unp_end, start_residue, end_residue]):
                    continue

                # Create residue-by-residue mapping
                # Assumes 1:1 mapping (no insertions/deletions in this segment)
                uniprot_range = list(range(unp_start, unp_end + 1))
                pdb_range = list(range(start_residue, end_residue + 1))

                if len(uniprot_range) == len(pdb_range):
                    for unp_res, pdb_res in zip(uniprot_range, pdb_range):
                        mapping[unp_res] = pdb_res
                else:
                    logger.warning(
                        f"SIFTS segment length mismatch: "
                        f"UniProt {unp_start}-{unp_end} ({len(uniprot_range)}) vs "
                        f"PDB {start_residue}-{end_residue} ({len(pdb_range)})"
                    )

        return mapping

    def _load_from_cache(self, pdb_id: str, chain_id: str) -> Optional[Dict[int, int]]:
        """Load cached SIFTS mapping"""
        cache_file = self.CACHE_DIR / f"{pdb_id}_{chain_id}.json"

        if not cache_file.exists():
            return None

        try:
            with open(cache_file, 'r') as f:
                data = json.load(f)
                # Convert string keys back to integers
                return {int(k): int(v) for k, v in data.items()}
        except Exception as e:
            logger.warning(f"Failed to load SIFTS cache: {e}")
            return None

    def _save_to_cache(self, pdb_id: str, chain_id: str, mapping: Dict[int, int]):
        """Save SIFTS mapping to cache"""
        cache_file = self.CACHE_DIR / f"{pdb_id}_{chain_id}.json"

        try:
            with open(cache_file, 'w') as f:
                # Convert integer keys to strings for JSON
                json.dump({str(k): v for k, v in mapping.items()}, f)
            logger.debug(f"SIFTS mapping cached to {cache_file}")
        except Exception as e:
            logger.warning(f"Failed to save SIFTS cache: {e}")

"""
Local Epitope Database Loader
Efficiently loads and queries IEDB epitope CSV files

Database files:
- IEDB: data/epitopes/iedb/iedb_epitope_full_v3.csv (779MB, 2.2M epitopes)

Note: CEDAR database was removed as validation showed 99.9% redundancy with IEDB
"""

import csv
import logging
from typing import List, Dict, Optional
from pathlib import Path
from dataclasses import dataclass

logger = logging.getLogger(__name__)


@dataclass
class Epitope:
    """Standardized epitope data structure"""
    epitope_id: str
    object_type: str  # 'Linear peptide', 'Discontinuous', etc.
    name: str  # Sequence for linear peptides
    starting_position: Optional[int]
    ending_position: Optional[int]
    parent_protein: str
    parent_protein_iri: str
    source_organism: str
    modifications: str
    source_database: str  # 'IEDB'
    raw_row: Dict  # Full row data for advanced use


class EpitopeDatabase:
    """
    Efficient loader and query interface for local epitope databases

    Uses lazy loading and streaming to handle large files (>1GB total)
    without loading everything into memory.
    """

    def __init__(self, data_dir: str = "data/epitopes"):
        self.data_dir = Path(data_dir)
        self.iedb_path = self.data_dir / "iedb" / "iedb_epitope_full_v3.csv"
        # CEDAR removed - 99.9% redundant with IEDB

        # Validate IEDB exists
        if not self.iedb_path.exists():
            raise FileNotFoundError(f"IEDB database not found at {self.iedb_path}")

    def query_epitopes(
        self,
        target_protein: str,
        databases: List[str] = ['IEDB'],
        object_types: Optional[List[str]] = None,
        max_results: int = 10000
    ) -> List[Epitope]:
        """
        Query epitopes for a target protein from IEDB

        Args:
            target_protein: Protein name or identifier (e.g., "HER2", "erbB-2", "P04626")
            databases: Which databases to query (default: ['IEDB'])
            object_types: Filter by type (e.g., ['Linear peptide'])
            max_results: Maximum results to return (default 10000)

        Returns:
            List of Epitope objects matching the query
        """
        results = []

        # Normalize search term
        search_upper = target_protein.upper()

        # Query IEDB
        if 'IEDB' in databases:
            logger.info(f"Querying IEDB for '{target_protein}'...")
            iedb_results = self._query_database(
                self.iedb_path,
                search_upper,
                'IEDB',
                object_types,
                max_results
            )
            results.extend(iedb_results)
            logger.info(f"  Found {len(iedb_results)} epitopes in IEDB")

        logger.info(f"Total epitopes found: {len(results)}")
        return results

    def _query_database(
        self,
        db_path: Path,
        search_term: str,
        source_db: str,
        object_types: Optional[List[str]],
        max_results: int
    ) -> List[Epitope]:
        """
        Stream through database file and extract matching epitopes

        Uses CSV streaming to avoid loading 500MB+ files into memory
        """
        results = []

        with open(db_path, 'r', encoding='utf-8') as f:
            reader = csv.reader(f)

            # Parse multi-row header (row 1: categories, row 2: field names)
            categories = next(reader)
            field_names = next(reader)

            # Find column indices
            indices = self._get_column_indices(field_names)

            # Stream through data rows
            for row_num, row in enumerate(reader):
                # Stop if we've hit max results
                if len(results) >= max_results:
                    break

                try:
                    # Check if this row matches our search
                    if not self._matches_search(row, indices, search_term):
                        continue

                    # Check if type matches (if filter specified)
                    if object_types:
                        obj_type = row[indices['type']]
                        if obj_type not in object_types:
                            continue

                    # Parse epitope from row
                    epitope = self._parse_epitope(row, indices, source_db, field_names)
                    results.append(epitope)

                except (IndexError, ValueError) as e:
                    # Skip malformed rows
                    logger.debug(f"Skipping row {row_num + 3}: {e}")
                    continue

        return results

    def _get_column_indices(self, field_names: List[str]) -> Dict[str, int]:
        """Extract column indices for key fields"""
        try:
            return {
                'id': field_names.index('IEDB IRI') if 'IEDB IRI' in field_names else field_names.index('CEDAR IRI'),
                'type': field_names.index('Object Type'),
                'name': field_names.index('Name'),
                'start': field_names.index('Starting Position'),
                'end': field_names.index('Ending Position'),
                'parent': field_names.index('Molecule Parent'),
                'parent_iri': field_names.index('Molecule Parent IRI'),
                'organism': field_names.index('Source Organism'),
                'modifications': field_names.index('Modifications')
            }
        except ValueError as e:
            logger.error(f"Missing required column: {e}")
            raise

    def _matches_search(self, row: List[str], indices: Dict[str, int], search_term: str) -> bool:
        """Check if row matches search term"""
        # Search in parent protein name
        parent = row[indices['parent']].upper()
        if search_term in parent:
            return True

        # Search in parent protein IRI (for UniProt IDs like P04626)
        parent_iri = row[indices['parent_iri']].upper()
        if search_term in parent_iri:
            return True

        # Search in epitope name (for sequence matches)
        name = row[indices['name']].upper()
        if search_term in name:
            return True

        return False

    def _parse_epitope(
        self,
        row: List[str],
        indices: Dict[str, int],
        source_db: str,
        field_names: List[str]
    ) -> Epitope:
        """Parse row into Epitope object"""

        # Parse positions (may be empty)
        start_pos = None
        end_pos = None

        try:
            if row[indices['start']]:
                start_pos = int(row[indices['start']])
            if row[indices['end']]:
                end_pos = int(row[indices['end']])
        except (ValueError, IndexError):
            pass

        # Create raw row dict for advanced use
        raw_row = dict(zip(field_names, row))

        return Epitope(
            epitope_id=row[indices['id']],
            object_type=row[indices['type']],
            name=row[indices['name']],
            starting_position=start_pos,
            ending_position=end_pos,
            parent_protein=row[indices['parent']],
            parent_protein_iri=row[indices['parent_iri']],
            source_organism=row[indices['organism']],
            modifications=row[indices['modifications']],
            source_database=source_db,
            raw_row=raw_row
        )

    def get_stats(self) -> Dict:
        """Get database statistics"""
        import os

        stats = {
            'iedb_exists': self.iedb_path.exists(),
            'cedar_exists': self.cedar_path.exists()
        }

        if self.iedb_path.exists():
            stats['iedb_size_mb'] = os.path.getsize(self.iedb_path) / (1024 * 1024)

        if self.cedar_path.exists():
            stats['cedar_size_mb'] = os.path.getsize(self.cedar_path) / (1024 * 1024)

        return stats

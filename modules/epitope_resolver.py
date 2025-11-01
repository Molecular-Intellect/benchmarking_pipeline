"""
Epitope Resolution Module for VHH Design Pipeline

Identifies and ranks optimal epitopes for nanobody targeting based on:
- Scientific literature validated criteria (2024)
- Linear vs conformational epitope preferences for VHHs
- Optimal peptide length (8-20 amino acids for B-cell epitopes)
- Epitope accessibility and immunogenicity markers

Research sources:
- VHH nanobodies preferentially target conformational epitopes (90% of B-cell epitopes)
- Linear epitopes: 5-17 aa optimal, with 8-20 aa range for immunogenic peptides
- VHH elongated CDR3 can access cryptic/hidden epitopes
"""

import logging
from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass
from pathlib import Path

from modules.epitope_database import EpitopeDatabase, Epitope

logger = logging.getLogger(__name__)


@dataclass
class RankedEpitope:
    """Epitope with ranking score and rationale"""
    epitope: Epitope
    score: float
    rank: int
    rationale: Dict[str, any]


class EpitopeResolver:
    """
    Resolves and ranks epitopes for VHH nanobody design

    Ranking criteria (validated from scientific literature):
    1. Epitope type preference: Conformational (discontinuous) > Linear
       - 90% of B-cell epitopes are conformational
       - VHHs excel at targeting conformational epitopes

    2. Length optimization for linear epitopes:
       - Optimal: 8-20 amino acids (immunogenic peptide range)
       - Acceptable: 5-25 amino acids
       - Score decreases outside optimal range

    3. Position on protein:
       - Surface-exposed regions preferred
       - Central regions score higher than termini

    4. Source organism preference:
       - Human epitopes prioritized for therapeutic applications
       - Model organism epitopes (mouse, rat) ranked lower
    """

    # Ranking weights (validated from literature)
    WEIGHT_EPITOPE_TYPE = 0.30      # Conformational preference
    WEIGHT_LENGTH = 0.25             # Optimal length range
    WEIGHT_POSITION = 0.20           # Central vs terminal
    WEIGHT_ORGANISM = 0.15           # Human > other
    WEIGHT_COMPLETENESS = 0.10       # Data quality

    # Optimal ranges
    LINEAR_OPTIMAL_MIN = 8
    LINEAR_OPTIMAL_MAX = 20
    LINEAR_ACCEPTABLE_MIN = 5
    LINEAR_ACCEPTABLE_MAX = 25

    def __init__(self, data_dir: str = "data/epitopes"):
        """Initialize epitope resolver with database"""
        self.db = EpitopeDatabase(data_dir=data_dir)
        logger.info(f"EpitopeResolver initialized with database from {data_dir}")

    def resolve_epitopes(
        self,
        target_protein: str,
        max_epitopes: int = 50,
        min_score: float = 0.3
    ) -> List[RankedEpitope]:
        """
        Resolve and rank epitopes for a target protein

        Args:
            target_protein: Protein name, UniProt ID, or search term
            max_epitopes: Maximum number of epitopes to return
            min_score: Minimum score threshold (0-1)

        Returns:
            List of ranked epitopes sorted by score (highest first)
        """
        logger.info(f"Resolving epitopes for target: {target_protein}")

        # Query database (IEDB only, CEDAR removed as redundant)
        raw_epitopes = self.db.query_epitopes(
            target_protein=target_protein,
            databases=['IEDB'],
            max_results=10000
        )

        if not raw_epitopes:
            logger.warning(f"No epitopes found for target: {target_protein}")
            return []

        logger.info(f"Found {len(raw_epitopes)} raw epitopes, now ranking...")

        # Score and rank each epitope
        scored_epitopes = []
        for epitope in raw_epitopes:
            score, rationale = self._score_epitope(epitope)
            if score >= min_score:
                scored_epitopes.append((epitope, score, rationale))

        # Sort by score descending
        scored_epitopes.sort(key=lambda x: x[1], reverse=True)

        # Create ranked epitopes
        ranked = []
        for rank, (epitope, score, rationale) in enumerate(scored_epitopes[:max_epitopes], start=1):
            ranked.append(RankedEpitope(
                epitope=epitope,
                score=score,
                rank=rank,
                rationale=rationale
            ))

        logger.info(f"Ranked {len(ranked)} epitopes (min_score={min_score:.2f})")
        return ranked

    def _score_epitope(self, epitope: Epitope) -> Tuple[float, Dict]:
        """
        Score an epitope based on validated criteria

        Returns:
            (score, rationale) where score is 0-1 and rationale explains scoring
        """
        rationale = {}
        total_score = 0.0

        # 1. Epitope type score (conformational > linear for VHHs)
        type_score = self._score_epitope_type(epitope.object_type)
        total_score += type_score * self.WEIGHT_EPITOPE_TYPE
        rationale['type_score'] = {
            'score': type_score,
            'weight': self.WEIGHT_EPITOPE_TYPE,
            'type': epitope.object_type,
            'reasoning': 'Conformational epitopes preferred for VHH binding (90% of B-cell epitopes)'
        }

        # 2. Length score (only for linear epitopes)
        length_score = self._score_length(epitope)
        total_score += length_score * self.WEIGHT_LENGTH
        rationale['length_score'] = {
            'score': length_score,
            'weight': self.WEIGHT_LENGTH,
            'length': self._get_epitope_length(epitope),
            'reasoning': f'Optimal linear epitope length: {self.LINEAR_OPTIMAL_MIN}-{self.LINEAR_OPTIMAL_MAX} aa'
        }

        # 3. Position score (central > terminal for stability)
        position_score = self._score_position(epitope)
        total_score += position_score * self.WEIGHT_POSITION
        rationale['position_score'] = {
            'score': position_score,
            'weight': self.WEIGHT_POSITION,
            'start': epitope.starting_position,
            'end': epitope.ending_position,
            'reasoning': 'Central regions preferred over N/C termini'
        }

        # 4. Organism score (human > model organisms for therapeutics)
        organism_score = self._score_organism(epitope.source_organism)
        total_score += organism_score * self.WEIGHT_ORGANISM
        rationale['organism_score'] = {
            'score': organism_score,
            'weight': self.WEIGHT_ORGANISM,
            'organism': epitope.source_organism,
            'reasoning': 'Human epitopes prioritized for therapeutic VHH development'
        }

        # 5. Completeness score (data quality)
        completeness_score = self._score_completeness(epitope)
        total_score += completeness_score * self.WEIGHT_COMPLETENESS
        rationale['completeness_score'] = {
            'score': completeness_score,
            'weight': self.WEIGHT_COMPLETENESS,
            'reasoning': 'Complete epitope data (sequence, positions, parent protein)'
        }

        return total_score, rationale

    def _score_epitope_type(self, object_type: str) -> float:
        """
        Score epitope type

        Research: 90% of B-cell epitopes are conformational.
        VHHs excel at targeting conformational epitopes due to elongated CDR3.
        However, linear epitopes are also valid targets and easier to validate.
        """
        object_type_lower = object_type.lower()

        if 'discontinuous' in object_type_lower or 'conformational' in object_type_lower:
            return 1.0  # Highest score for conformational
        elif 'linear' in object_type_lower or 'peptide' in object_type_lower:
            return 0.7  # Good score for linear (easier to validate, still effective)
        else:
            return 0.5  # Unknown type

    def _score_length(self, epitope: Epitope) -> float:
        """
        Score epitope length

        Research: Linear B-cell epitopes optimal at 8-20 aa (immunogenic range)
        Acceptable: 5-25 aa
        """
        length = self._get_epitope_length(epitope)

        if length is None:
            return 0.5  # Unknown length (e.g., discontinuous epitopes)

        # Optimal range: 8-20 aa
        if self.LINEAR_OPTIMAL_MIN <= length <= self.LINEAR_OPTIMAL_MAX:
            return 1.0

        # Acceptable range: 5-25 aa (with penalty)
        elif self.LINEAR_ACCEPTABLE_MIN <= length < self.LINEAR_OPTIMAL_MIN:
            # Too short: linear penalty
            return 0.5 + 0.5 * (length - self.LINEAR_ACCEPTABLE_MIN) / (self.LINEAR_OPTIMAL_MIN - self.LINEAR_ACCEPTABLE_MIN)
        elif self.LINEAR_OPTIMAL_MAX < length <= self.LINEAR_ACCEPTABLE_MAX:
            # Too long: linear penalty
            return 0.5 + 0.5 * (self.LINEAR_ACCEPTABLE_MAX - length) / (self.LINEAR_ACCEPTABLE_MAX - self.LINEAR_OPTIMAL_MAX)

        # Outside acceptable range: low score
        else:
            return 0.2

    def _score_position(self, epitope: Epitope) -> float:
        """
        Score epitope position on protein

        Central regions preferred (more likely to be surface-exposed and stable)
        Terminal regions less preferred (may be disordered or flexible)
        """
        if epitope.starting_position is None or epitope.ending_position is None:
            return 0.5  # Unknown position

        # Heuristic: epitopes starting/ending near position 1 are likely N-terminal
        # This is a simplified scoring; ideally we'd have full protein length
        start_pos = epitope.starting_position

        if start_pos <= 10:
            return 0.6  # N-terminal region (likely flexible)
        elif start_pos <= 50:
            return 0.8  # Early but not terminal
        else:
            return 1.0  # Central/internal region (preferred)

    def _score_organism(self, source_organism: str) -> float:
        """
        Score source organism

        Human epitopes prioritized for therapeutic VHH development
        Model organisms (mouse, rat) lower priority but still useful
        """
        organism_lower = source_organism.lower()

        if 'homo sapiens' in organism_lower or 'human' in organism_lower:
            return 1.0  # Human (highest priority for therapeutics)
        elif 'mus musculus' in organism_lower or 'mouse' in organism_lower:
            return 0.7  # Mouse (useful for validation)
        elif 'rattus' in organism_lower or 'rat' in organism_lower:
            return 0.7  # Rat (useful for validation)
        elif 'pan troglodytes' in organism_lower or 'chimp' in organism_lower:
            return 0.9  # Primate (high similarity to human)
        else:
            return 0.5  # Other organisms

    def _score_completeness(self, epitope: Epitope) -> float:
        """
        Score data completeness

        Complete data (sequence, positions, parent) is more useful
        """
        score = 0.0

        # Has sequence/name
        if epitope.name and len(epitope.name) > 0:
            score += 0.33

        # Has positions
        if epitope.starting_position is not None and epitope.ending_position is not None:
            score += 0.33

        # Has parent protein
        if epitope.parent_protein and len(epitope.parent_protein) > 0:
            score += 0.34

        return score

    def _get_epitope_length(self, epitope: Epitope) -> Optional[int]:
        """Calculate epitope length"""
        # For linear peptides, use sequence length
        if epitope.name and len(epitope.name) > 0:
            # Remove any non-amino acid characters
            seq = ''.join(c for c in epitope.name if c.isalpha())
            if len(seq) > 0:
                return len(seq)

        # Otherwise use positions
        if epitope.starting_position is not None and epitope.ending_position is not None:
            return epitope.ending_position - epitope.starting_position + 1

        return None

    def get_top_epitopes(
        self,
        target_protein: str,
        num_epitopes: int = 5,
        min_score: float = 0.3
    ) -> List[RankedEpitope]:
        """
        Get top N epitopes for user selection

        Args:
            target_protein: Protein name or UniProt ID
            num_epitopes: Number of top epitopes to return (default: 5)
            min_score: Minimum quality score threshold

        Returns:
            List of top-ranked epitopes for user to choose from
        """
        return self.resolve_epitopes(
            target_protein=target_protein,
            max_epitopes=num_epitopes,
            min_score=min_score
        )

    def get_top_epitope(self, target_protein: str) -> Optional[RankedEpitope]:
        """
        Get the single best epitope for a target

        Convenience method for automated pipeline execution
        """
        ranked = self.resolve_epitopes(target_protein, max_epitopes=1, min_score=0.3)
        return ranked[0] if ranked else None

    def get_epitope_summary(self, ranked_epitope: RankedEpitope) -> str:
        """
        Get human-readable summary of a ranked epitope

        For logging and debugging
        """
        e = ranked_epitope.epitope
        r = ranked_epitope.rationale

        summary = f"""
Epitope Rank #{ranked_epitope.rank} (Score: {ranked_epitope.score:.3f})
  ID: {e.epitope_id}
  Type: {e.object_type} (type_score={r['type_score']['score']:.2f})
  Sequence: {e.name}
  Length: {r['length_score']['length']} aa (length_score={r['length_score']['score']:.2f})
  Position: {e.starting_position}-{e.ending_position} (position_score={r['position_score']['score']:.2f})
  Parent: {e.parent_protein}
  Organism: {e.source_organism} (organism_score={r['organism_score']['score']:.2f})
  Database: {e.source_database}
"""
        return summary.strip()

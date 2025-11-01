"""
Box C: Spec Validator & Resolver
Validates and resolves the DesignSpec to concrete parameters
Enriches with database IDs and epitope information
Uses IEDB epitope database for dynamic epitope resolution
"""

import json
import logging
from typing import Dict, Optional
from pathlib import Path

from modules.epitope_resolver import EpitopeResolver
from modules.sifts_mapper import SIFTSMapper

logger = logging.getLogger(__name__)

# ============================================================================
# VALIDATION HELPER FUNCTIONS
# ============================================================================

def validate_user_epitope(
    user_residues: list,
    uniprot_id: str,
    pdb_id: str,
    chain_id: str,
    interactive: bool = True
) -> tuple:
    """
    Validate user-provided epitope residues with interactive prompts

    Args:
        user_residues: List of residue numbers from user
        uniprot_id: UniProt accession
        pdb_id: PDB identifier
        chain_id: Chain identifier
        interactive: Enable interactive prompts (default: True)

    Returns:
        Tuple of (validated_residues, validation_warnings)
        - validated_residues: Cleaned list of residue numbers
        - validation_warnings: List of warning messages

    Validation checks:
    1. Size: Typical epitopes are 5-25 residues, optimal linear 8-20 aa
    2. Continuity: Check for large gaps (>10 residues suggests discontinuous)
    3. SIFTS mapping: Verify residues exist in PDB structure
    """
    warnings = []
    validated = sorted(set(user_residues))  # Remove duplicates, sort

    # Check 1: Epitope size
    if len(validated) > 50:
        warnings.append(f"Large epitope: {len(validated)} residues (typical: 5-25)")
        if interactive:
            print(f"\n⚠️  WARNING: Large epitope specified ({len(validated)} residues)")
            print(f"   Typical epitopes: 5-25 residues, optimal linear 8-20 aa")
            print(f"   Your residues: {validated[:10]}{'...' if len(validated) > 10 else ''}")
            response = input("\n   Continue with these residues? (y/n/edit): ").strip().lower()

            if response == 'n':
                logger.info("User cancelled epitope validation")
                return [], warnings
            elif response == 'edit':
                print("\n   Enter corrected residue range (e.g., '100-120' or '100,105,110'):")
                new_input = input("   > ").strip()
                validated = _parse_residue_input(new_input)
                if not validated:
                    warnings.append("Invalid residue input - using original")

    elif len(validated) < 5:
        warnings.append(f"Small epitope: {len(validated)} residues (typical minimum: 5)")

    # Check 2: Continuity analysis
    patches = segment_residues_into_patches(validated, max_gap=10)
    if len(patches) > 1:
        warnings.append(f"Discontinuous epitope: {len(patches)} patches detected")
        logger.info(f"   Patches: {[f'{p[0]}-{p[-1]}' for p in patches]}")

    # Check 3: SIFTS mapping validation
    sifts = SIFTSMapper(use_cache=True)
    try:
        pdb_residues, unmapped = sifts.convert_uniprot_to_pdb_residues(
            uniprot_residues=validated,
            pdb_id=pdb_id,
            chain_id=chain_id,
            uniprot_id=uniprot_id
        )

        if unmapped:
            missing_pct = len(unmapped) / len(validated) * 100
            warnings.append(f"{len(unmapped)}/{len(validated)} residues not in PDB structure ({missing_pct:.1f}%)")

            if missing_pct > 50 and interactive:
                print(f"\n⚠️  WARNING: {missing_pct:.1f}% of residues not found in PDB structure")
                print(f"   Unmapped residues: {unmapped[:10]}{'...' if len(unmapped) > 10 else ''}")
                print(f"   This may indicate:")
                print(f"   - Residues in flexible/missing regions")
                print(f"   - Wrong numbering scheme (using UniProt, not PDB)")
                response = input("\n   Continue anyway? (y/n): ").strip().lower()

                if response == 'n':
                    logger.info("User cancelled due to missing residues")
                    return [], warnings

    except Exception as e:
        warnings.append(f"SIFTS validation failed: {str(e)}")
        logger.warning(f"Could not validate residues via SIFTS: {e}")

    return validated, warnings


def segment_residues_into_patches(residues: list, max_gap: int = 10) -> list:
    """
    Segment residue list into continuous patches

    Args:
        residues: Sorted list of residue numbers
        max_gap: Maximum gap to consider continuous (default: 10)

    Returns:
        List of patches, each patch is a list of consecutive residues

    Example:
        Input: [100, 101, 102, 150, 151, 152]
        Output: [[100, 101, 102], [150, 151, 152]]  # gap of 48 > max_gap
    """
    if not residues:
        return []

    sorted_res = sorted(residues)
    patches = []
    current_patch = [sorted_res[0]]

    for i in range(1, len(sorted_res)):
        gap = sorted_res[i] - sorted_res[i-1]

        if gap <= max_gap:
            current_patch.append(sorted_res[i])
        else:
            # Start new patch
            patches.append(current_patch)
            current_patch = [sorted_res[i]]

    # Add final patch
    patches.append(current_patch)

    return patches


def score_epitope_quality_simple(residues: list) -> float:
    """
    Simple quality score for user-provided epitopes

    Scoring criteria:
    - Size: Optimal 8-20 residues (1.0), penalty outside range
    - Continuity: Penalty for large gaps

    Args:
        residues: List of residue numbers

    Returns:
        Quality score between 0.0 and 1.0
    """
    if not residues:
        return 0.0

    score = 0.0

    # Size score (40% weight)
    size = len(residues)
    if 8 <= size <= 20:
        size_score = 1.0
    elif 5 <= size < 8:
        size_score = 0.7 + 0.3 * (size - 5) / 3  # 0.7 to 1.0
    elif 20 < size <= 30:
        size_score = 1.0 - 0.3 * (size - 20) / 10  # 1.0 to 0.7
    else:
        size_score = 0.3  # Too small (<5) or too large (>30)

    score += size_score * 0.4

    # Continuity score (60% weight)
    patches = segment_residues_into_patches(residues, max_gap=5)
    continuity_score = 1.0 / len(patches)  # Penalty for multiple patches
    score += continuity_score * 0.6

    return min(score, 1.0)


def _parse_residue_input(input_str: str) -> list:
    """
    Parse user input string into residue list

    Formats supported:
    - Range: "100-120" → [100, 101, ..., 120]
    - List: "100,105,110" → [100, 105, 110]
    - Mixed: "100-105,110,115-120" → [100,101,102,103,104,105,110,115,116,117,118,119,120]

    Args:
        input_str: User input string

    Returns:
        List of residue numbers, or empty list if invalid
    """
    residues = []

    try:
        parts = input_str.split(',')
        for part in parts:
            part = part.strip()
            if '-' in part:
                # Range
                start, end = part.split('-')
                residues.extend(range(int(start), int(end) + 1))
            else:
                # Single residue
                residues.append(int(part))

        return sorted(set(residues))

    except Exception as e:
        logger.error(f"Failed to parse residue input '{input_str}': {e}")
        return []

def load_target_database() -> Dict:
    """Load the target database with UniProt/PDB IDs and epitopes"""
    # Try test database first for development
    test_db_path = 'data/target_database_test.json'
    prod_db_path = 'data/target_database.json'

    if Path(test_db_path).exists():
        logger.info(f"Using test database: {test_db_path}")
        with open(test_db_path, 'r') as f:
            return json.load(f)

    try:
        with open(prod_db_path, 'r') as f:
            return json.load(f)
    except FileNotFoundError:
        error_msg = f"Target database not found at {prod_db_path} - cannot proceed"
        logger.error(error_msg)
        raise FileNotFoundError(error_msg)

def validate_and_resolve_spec(design_spec: Dict, config: Dict) -> Dict:
    """
    Validate and resolve the DesignSpec

    Args:
        design_spec: DesignSpec from Box B
        config: Configuration dictionary

    Returns:
        ResolvedSpec dictionary
    """

    # Validate required fields
    required_fields = ['request_id', 'target', 'epitope', 'design_goals', 'num_candidates']
    for field in required_fields:
        if field not in design_spec:
            raise ValueError(f"Missing required field: {field}")

    # Load target database
    target_db = load_target_database()
    target_name = design_spec['target']['name'].upper()

    # Look up target in database
    target_info = target_db.get('targets', {}).get(target_name, None)

    # Determine epitope data source with PRIORITY ORDER
    # Priority 1: User-provided residues (if any)
    # Priority 2: Curated database epitopes
    # Priority 3: IEDB top-ranked epitopes
    epitope_residues = []
    epitope_chain = 'A'
    epitope_source = None  # Track where epitope came from

    # Get interactive mode setting
    interactive_mode = config.get('interactive_mode', True)

    if target_info:
        logger.info(f"Found {target_name} in target database")

        # Use database IDs if not provided by user
        uniprot_id = design_spec['target'].get('uniprot_id') or target_info.get('uniprot_id')
        pdb_id = design_spec['target'].get('pdb_id') or target_info.get('default_pdb')
        chain = design_spec['target'].get('chain') or target_info.get('chain', 'A')

        # ====================================================================
        # PRIORITY 1: Check for user-provided residues
        # ====================================================================
        user_residues = design_spec['epitope'].get('user_residues')

        if user_residues:
            logger.info("="*60)
            logger.info("USER-PROVIDED EPITOPE DETECTED")
            logger.info("="*60)
            logger.info(f"User specified {len(user_residues)} residues: {user_residues[:10]}{'...' if len(user_residues) > 10 else ''}")

            # Validate user epitope with interactive prompts
            validated_residues, warnings = validate_user_epitope(
                user_residues=user_residues,
                uniprot_id=uniprot_id,
                pdb_id=pdb_id,
                chain_id=chain,
                interactive=interactive_mode
            )

            if validated_residues:
                epitope_residues = validated_residues
                epitope_source = "user_provided"
                epitope_chain = chain

                # Calculate quality score
                quality_score = score_epitope_quality_simple(validated_residues)

                logger.info(f"✓ User epitope validated: {len(validated_residues)} residues")
                logger.info(f"  Quality score: {quality_score:.3f}")
                if warnings:
                    logger.info(f"  Warnings: {len(warnings)}")
                    for warning in warnings:
                        logger.warning(f"    - {warning}")

                # Convert to PDB numbering using SIFTS
                logger.info("Converting user residues (UniProt) to PDB numbering...")
                try:
                    sifts = SIFTSMapper(use_cache=True)
                    pdb_residues, unmapped = sifts.convert_uniprot_to_pdb_residues(
                        uniprot_residues=validated_residues,
                        pdb_id=pdb_id,
                        chain_id=chain,
                        uniprot_id=uniprot_id
                    )

                    if pdb_residues:
                        epitope_residues = pdb_residues
                        logger.info(f"✓ SIFTS mapping: {len(pdb_residues)} residues mapped to PDB numbering")
                        logger.info(f"  UniProt range: {min(validated_residues)}-{max(validated_residues)}")
                        logger.info(f"  PDB range: {min(pdb_residues)}-{max(pdb_residues)}")
                    else:
                        logger.warning("SIFTS mapping returned no residues - using UniProt numbering")
                        epitope_residues = validated_residues

                except Exception as e:
                    logger.warning(f"SIFTS conversion failed: {e}")
                    logger.info("Using user residues as-is (assuming correct numbering)")
                    epitope_residues = validated_residues

            else:
                logger.warning("User epitope validation failed - falling back to database/IEDB")
                epitope_source = None  # Will try database/IEDB below

        # ====================================================================
        # PRIORITY 2: Try curated database epitopes (if no user input)
        # ====================================================================
        if not epitope_residues and target_info.get('epitopes'):
            logger.info("Checking curated database for epitopes...")

            # Look for matching epitope or use first available
            epitope_match = None
            epitope_desc = design_spec['epitope']['description'].lower()

            for epitope_name, epitope_data in target_info['epitopes'].items():
                # Skip metadata entries
                if epitope_name.startswith('_') or epitope_name == 'placeholder':
                    continue

                if isinstance(epitope_data, dict) and 'residues' in epitope_data:
                    if epitope_name in epitope_desc or epitope_data.get('description', '').lower() in epitope_desc:
                        epitope_match = epitope_data
                        logger.info(f"Matched database epitope: {epitope_name}")
                        break

            # If no match found, check if there are any real epitopes
            if not epitope_match:
                real_epitopes = [v for k, v in target_info['epitopes'].items()
                                 if not k.startswith('_') and k != 'placeholder'
                                 and isinstance(v, dict) and v.get('residues')]
                if real_epitopes:
                    epitope_match = real_epitopes[0]
                    logger.info(f"Using first available database epitope for {target_name}")

            if epitope_match:
                epitope_residues = epitope_match.get('residues', [])
                epitope_chain = epitope_match.get('chain', 'A')
                epitope_source = "database"
                logger.info(f"✓ Database epitope selected: {len(epitope_residues)} residues")
    else:
        error_msg = f"Target '{target_name}' not found in database. Available targets: {', '.join(target_db.get('targets', {}).keys())}"
        logger.error(error_msg)
        raise ValueError(error_msg)

    # ====================================================================
    # PRIORITY 3: Try IEDB resolution (if no user input and no database epitope)
    # ====================================================================
    if not epitope_residues:
        logger.info(f"No epitope data in database for {target_name}, querying IEDB...")
        try:
            epitope_resolver = EpitopeResolver(data_dir='data/epitopes')

            # Search using UniProt ID for better matching (IEDB uses UniProt IDs)
            # Also try target name as fallback
            search_term = uniprot_id if uniprot_id else target_name
            logger.info(f"Searching IEDB with: {search_term}")

            # Get top 5 epitopes for visibility (user can see alternatives)
            top_epitopes = epitope_resolver.get_top_epitopes(search_term, num_epitopes=5)

            if top_epitopes:
                logger.info(f"Found {len(top_epitopes)} high-quality epitopes from IEDB")
                logger.info("="*60)
                logger.info("TOP EPITOPE CANDIDATES (ranked by score):")
                logger.info("="*60)
                for i, ep in enumerate(top_epitopes, 1):
                    logger.info(f"\nOption {i}:")
                    logger.info(epitope_resolver.get_epitope_summary(ep))
                logger.info("="*60)
                logger.info(f"Using top-ranked epitope (#{top_epitopes[0].rank})")

                top_epitope = top_epitopes[0]  # Use best epitope

            else:
                top_epitope = None

            if top_epitope:
                logger.info(f"Found epitope from IEDB:")
                logger.info(epitope_resolver.get_epitope_summary(top_epitope))

                # Extract residue positions if available
                ep = top_epitope.epitope
                if ep.starting_position and ep.ending_position:
                    # CRITICAL: IEDB uses UniProt numbering, must convert to PDB numbering
                    uniprot_residues = list(range(ep.starting_position, ep.ending_position + 1))
                    logger.info(f"IEDB epitope (UniProt numbering): {ep.starting_position}-{ep.ending_position}")

                    # Convert UniProt → PDB numbering using SIFTS
                    try:
                        sifts = SIFTSMapper(use_cache=True)
                        pdb_residues, unmapped = sifts.convert_uniprot_to_pdb_residues(
                            uniprot_residues=uniprot_residues,
                            pdb_id=pdb_id,
                            chain_id=chain,
                            uniprot_id=uniprot_id
                        )

                        if pdb_residues:
                            epitope_residues = pdb_residues
                            epitope_source = "iedb"
                            epitope_chain = chain  # FIX: Set epitope chain to match target chain
                            logger.info(f"✓ SIFTS mapping: {len(pdb_residues)} residues mapped to PDB numbering")
                            logger.info(f"  PDB residues: {min(pdb_residues)}-{max(pdb_residues)}")
                            if unmapped:
                                logger.warning(f"  {len(unmapped)} UniProt residues not in PDB structure")
                        else:
                            logger.error(f"SIFTS mapping failed: No residues could be mapped to PDB")
                            epitope_residues = []

                    except Exception as sifts_error:
                        logger.error(f"SIFTS mapping error: {sifts_error}")
                        logger.warning(f"Attempting to use UniProt numbering directly (may fail in validation)")
                        epitope_residues = uniprot_residues
                        epitope_source = "iedb"
                        epitope_chain = chain  # FIX: Set epitope chain to match target chain

                else:
                    # For epitopes without position data, we cannot proceed
                    logger.warning(f"IEDB epitope found but missing position data")
                    epitope_residues = []
            else:
                logger.warning(f"No epitopes found in IEDB for {target_name}")

        except Exception as e:
            logger.warning(f"IEDB epitope resolution failed: {e}")

    # ====================================================================
    # PRIORITY 4: Fallback to config-provided epitope (for testing/dev)
    # ====================================================================
    if not epitope_residues:
        cfg_ep = config.get('epitope', {})
        cfg_residues = cfg_ep.get('residues') if isinstance(cfg_ep, dict) else None
        if cfg_residues:
            logger.warning("Using epitope from configuration fallback (testing mode)")
            epitope_residues = cfg_residues
            # Use the resolved target chain to avoid chain mismatches
            epitope_chain = chain
            epitope_source = "config"

    # Final check: epitope residues MUST be available
    if not epitope_residues:
        error_msg = f"No epitope data available for {target_name}. Neither database nor IEDB have usable epitope information."
        logger.error(error_msg)
        raise ValueError(error_msg)

    # Create resolved spec with epitope source tracking
    resolved_spec = {
        "request_id": design_spec['request_id'],
        "target": {
            "name": target_name,
            "uniprot_id": uniprot_id,
            "pdb_id": pdb_id,
            "chain": chain
        },
        "epitope": {
            "type": design_spec['epitope']['type'],
            "description": design_spec['epitope']['description'],
            "chain": epitope_chain,
            "residues": epitope_residues,
            "source": epitope_source  # NEW: Track epitope source (user_provided/database/iedb)
        },
        "design_goals": design_spec['design_goals'],
        "num_candidates": min(design_spec['num_candidates'], 100),  # Cap at 100
        "parameters": {
            "cdr3_min_length": config['vhh_generation']['cdr3_min_length'],
            "cdr3_max_length": config['vhh_generation']['cdr3_max_length'],
            "numbering_scheme": config['vhh_generation']['numbering_scheme'],
            "epitope_coverage_threshold": config['docking']['min_epitope_coverage'],
            "clustering_threshold": config['scoring']['clustering_similarity_threshold']
        }
    }

    # Log resolution summary
    logger.info("="*60)
    logger.info("EPITOPE RESOLUTION COMPLETE")
    logger.info("="*60)
    logger.info(f"Target: {resolved_spec['target']['name']} ({resolved_spec['target']['pdb_id']}:{resolved_spec['target']['chain']})")
    logger.info(f"Epitope source: {epitope_source.upper() if epitope_source else 'UNKNOWN'}")
    logger.info(f"Epitope size: {len(resolved_spec['epitope']['residues'])} residues")
    logger.info(f"Requesting: {resolved_spec['num_candidates']} candidates")
    logger.info("="*60)

    return resolved_spec
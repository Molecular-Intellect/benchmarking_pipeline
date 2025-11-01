"""
Antibody Designer: Machine Learning-based Antibody Sequence Generation
Currently implements VHH (nanobody) generation using IgLM
Future: Will extend to IgG, Fab, scFv, and other therapeutic antibody formats
"""

import logging
import math
import random
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List
import numpy as np

logger = logging.getLogger(__name__)

def generate_vhh_sequences(resolved_spec: Dict, epitope_data: Dict, config: Dict) -> List[Dict]:
    """
    Generate VHH sequences using IgLM language model
    """

    # Load VHH templates
    templates = load_vhh_templates(config)

    # Check if IgLM is available
    iglm_available = check_iglm_availability()

    if not iglm_available:
        error_msg = (
            "IgLM not installed. ML-based VHH generation requires IgLM.\n"
            "Install with: pip install git+https://github.com/Graylab/IgLM.git"
        )
        logger.error(error_msg)
        raise ImportError(error_msg)

    # Use IgLM for generation
    vhh_sequences = generate_with_iglm(templates, resolved_spec, epitope_data, config)

    # Run ANARCI numbering
    vhh_sequences = run_anarci_numbering(vhh_sequences, config)

    logger.info(f"Generated {len(vhh_sequences)} VHH sequences using IgLM")

    return vhh_sequences

def check_iglm_availability() -> bool:
    """Check if IgLM is installed"""
    try:
        import iglm
        return True
    except ImportError:
        return False

def generate_with_iglm(templates: List[Dict], resolved_spec: Dict,
                       epitope_data: Dict, config: Dict) -> List[Dict]:
    """
    Generate VHH sequences using IgLM model
    """

    try:
        from iglm import IgLM

        # Initialize IgLM model
        iglm = IgLM()

        # Use the number of candidates from the resolved_spec (user's request)
        # Cap at 100 for computational efficiency
        num_to_generate = min(resolved_spec['num_candidates'], 100)
        vhh_sequences = []

        # For VHH (nanobodies), use CAMEL species token
        chain_token = "[HEAVY]"
        species_token = "[CAMEL]"  # VHH are from camelids

        for i in range(num_to_generate):
            template = templates[i % len(templates)]

            # Get the framework template
            framework = template['framework']

            # Determine CDR3 length to generate
            cdr3_length = random.randint(
                config['vhh_generation']['cdr3_min_length'],
                config['vhh_generation']['cdr3_max_length']
            )

            # For IgLM infill: provide the parent sequence WITHOUT masks
            # IgLM will internally mask the specified region
            # Split framework at CDR3 position
            framework_parts = framework.split('___CDR3___')
            if len(framework_parts) != 2:
                raise ValueError(f"Invalid template format - expected one ___CDR3___ placeholder")

            framework_start = framework_parts[0]
            framework_end = framework_parts[1]
            parent_seq = framework_start + framework_end

            # Use IgLM to infill CDR3
            logger.info(f"[{i+1}/{num_to_generate}] Generating CDR3 with IgLM (length {cdr3_length})...")

            # The infill range is where CDR3 should be inserted
            infill_start = len(framework_start)
            infill_end = infill_start + cdr3_length

            # Generate multiple candidates and select best
            # Research: Larger pool reduces probability all candidates fail perplexity filter
            # P(all fail) = (failure_rate)^pool_size
            # With 5% failure rate: pool=5 → 0.0003%, pool=20 → 10^-26 (essentially zero)
            num_candidates = config.get('vhh_generation', {}).get('iglm_pool_size', 20)
            perplexity_threshold = config.get('vhh_generation', {}).get('perplexity_threshold', 3.0)

            generated = iglm.infill(
                parent_seq,
                chain_token,
                species_token,
                infill_range=(infill_start, infill_end),
                num_to_generate=num_candidates
            )

            # Score candidates based on epitope compatibility AND IgLM quality
            best_seq = None
            best_score = -1
            best_cdr3 = ""
            best_perplexity = float('inf')

            # Track all candidates with their quality metrics
            all_candidates = []

            for gen_seq in generated:
                # Extract CDR3 from the generated sequence
                cdr3 = gen_seq[infill_start:infill_end]

                # Calculate IgLM log-likelihood and perplexity
                # Research: IgLM achieves 1.53 perplexity on test set (Cell Systems 2023)
                # Threshold 3.0 = 2x baseline, filters poor quality sequences
                log_ll = iglm.log_likelihood(
                    gen_seq,
                    chain_token,
                    species_token,
                    infill_range=(infill_start, infill_end)
                )
                perplexity = math.exp(-log_ll)

                # Score based on epitope
                epitope_score = score_cdr3_for_epitope(cdr3, epitope_data)

                # Store candidate with metrics
                all_candidates.append({
                    'sequence': gen_seq,
                    'cdr3': cdr3,
                    'perplexity': perplexity,
                    'epitope_score': epitope_score,
                    'passes_filter': perplexity < perplexity_threshold
                })

                # Filter by perplexity threshold (validated: bioRxiv 2024, PMC11261985)
                if perplexity >= perplexity_threshold:
                    logger.debug(f"  Filtered sequence with high perplexity: {perplexity:.2f} (threshold: {perplexity_threshold})")
                    continue

                if epitope_score > best_score:
                    best_score = epitope_score
                    best_seq = gen_seq
                    best_cdr3 = cdr3
                    best_perplexity = perplexity

            # Edge case: If ALL candidates filtered out, use best of the failed ones
            if best_seq is None and all_candidates:
                logger.warning(f"  All {len(all_candidates)} candidates failed perplexity filter - using best failed candidate")
                # Sort by epitope score (highest first)
                all_candidates.sort(key=lambda x: x['epitope_score'], reverse=True)
                fallback = all_candidates[0]
                best_seq = fallback['sequence']
                best_cdr3 = fallback['cdr3']
                best_perplexity = fallback['perplexity']
                best_score = fallback['epitope_score']

            # Final fallback: Use poly-G sequence only if generation completely failed
            full_seq = best_seq if best_seq else (framework_start + 'G' * cdr3_length + framework_end)

            # Calculate hydrophobicity for the best CDR3
            cdr3_hydrophobicity = calculate_hydrophobicity(best_cdr3) if best_cdr3 else 0.0

            vhh_id = f"VHH_{i+1:03d}"
            vhh = {
                "id": vhh_id,
                "sequence": full_seq,
                "template": template['name'],
                "cdr3": best_cdr3,
                "cdr3_length": len(best_cdr3),
                "design_method": "IgLM_infilling",
                "ml_score": best_score,
                "perplexity": best_perplexity if best_perplexity != float('inf') else None,
                "hydrophobicity": cdr3_hydrophobicity,
                "numbering": None,
                "qc": {
                    "has_cysteines": 'C' not in best_cdr3,
                    "length_ok": 110 <= len(full_seq) <= 130,
                    "hydrophobicity_ok": cdr3_hydrophobicity < 0.5,  # Research-validated threshold (TAP/PNAS 2019)
                    "perplexity_ok": best_perplexity < 3.0 if best_perplexity != float('inf') else False,
                    "ml_generated": True
                }
            }

            vhh_sequences.append(vhh)
            logger.info(f"  ✓ Generated VHH with CDR3: {best_cdr3} (score: {best_score:.3f}, perplexity: {best_perplexity:.2f}, hydrophobicity: {cdr3_hydrophobicity:.2f})")

        return vhh_sequences

    except Exception as e:
        error_msg = f"IgLM generation failed: {str(e)}"
        logger.error(error_msg)
        raise RuntimeError(error_msg)

def score_cdr3_for_epitope(cdr3: str, epitope_data: Dict) -> float:
    """
    Score CDR3 based on general antibody-epitope compatibility principles.
    Uses universal antibody engineering principles, not target-specific.
    """

    score = 0.5  # Base score

    # 1. CDR3 length score - VHH typically 12-18 residues
    cdr3_len = len(cdr3)
    if 12 <= cdr3_len <= 16:
        score += 0.15  # Optimal range
    elif 10 <= cdr3_len <= 18:
        score += 0.10  # Acceptable range
    elif cdr3_len < 8 or cdr3_len > 22:
        score -= 0.10  # Unusual length

    # 2. Diversity of amino acid types (good for epitope recognition)
    aa_types = {
        'aromatic': sum(1 for aa in cdr3 if aa in 'FWY'),
        'positive': sum(1 for aa in cdr3 if aa in 'RKH'),
        'negative': sum(1 for aa in cdr3 if aa in 'DE'),
        'polar': sum(1 for aa in cdr3 if aa in 'STNQ'),
        'hydrophobic': sum(1 for aa in cdr3 if aa in 'AVLIMF')
    }

    # Balanced composition is generally favorable
    diversity_score = len([v for v in aa_types.values() if v > 0]) / 5.0
    score += diversity_score * 0.15

    # 3. Flexibility for conformational adaptation
    flexibility_residues = sum(1 for aa in cdr3 if aa in 'GST')
    score += min(flexibility_residues * 0.02, 0.10)

    # 4. Avoid problematic residues
    if 'C' not in cdr3:  # No unpaired cysteines
        score += 0.05
    if cdr3.count('P') <= 1:  # Limited prolines (rigidity)
        score += 0.05

    # 5. Epitope type consideration (if available)
    if epitope_data.get('is_continuous', False):
        # Continuous epitopes may benefit from extended CDR3
        if 14 <= cdr3_len <= 18:
            score += 0.05
    else:
        # Discontinuous epitopes may need more flexibility
        if flexibility_residues >= 2:
            score += 0.05

    return min(score, 1.0)

def calculate_hydrophobicity(seq: str) -> float:
    """Calculate average hydrophobicity"""

    kd_scale = {
        'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
        'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
        'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
        'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
    }

    total = sum(kd_scale.get(aa, 0) for aa in seq)
    return total / len(seq) if seq else 0

def load_vhh_templates(config: Dict) -> List[Dict]:
    """Load VHH framework templates"""
    templates = []
    template_file = Path(config.get('data_files', {}).get('templates_file', 'data/vhh_templates.fasta'))

    current_template = None
    with open(template_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_template:
                    templates.append(current_template)
                parts = line[1:].split('|')
                current_template = {
                    'name': parts[0] if parts else 'template',
                    'description': parts[1] if len(parts) > 1 else '',
                    'framework': ''
                }
            elif current_template and line:
                current_template['framework'] += line

        if current_template:
            templates.append(current_template)

    return templates

def parse_anarci_output(content: str, vhh_id: str) -> Dict:
    """
    Parse ANARCI output to extract numbering and CDR regions

    Args:
        content: Full ANARCI output file content
        vhh_id: VHH ID to find in output

    Returns:
        Dictionary with numbering data or None if not found
    """
    # Find the section for this VHH
    if f"# {vhh_id}" not in content:
        return None

    # Extract the section for this VHH (from header to //)
    lines = content.split('\n')
    vhh_section = []
    in_section = False

    for line in lines:
        if line.startswith(f"# {vhh_id}"):
            in_section = True
        elif line.strip() == '//' and in_section:
            break
        elif in_section:
            vhh_section.append(line)

    if not vhh_section:
        return None

    # Parse numbering data
    positions = {}
    chain_type = None
    species = None

    for line in vhh_section:
        # Extract metadata
        if '|species|chain_type|' in line:
            continue  # Header line
        elif line.startswith('#|'):
            parts = line[2:].strip('|').split('|')
            if len(parts) >= 2:
                species = parts[0]
                chain_type = parts[1]
        # Extract numbered positions
        elif line.strip() and not line.startswith('#'):
            parts = line.split()
            if len(parts) >= 3:
                try:
                    chain = parts[0]
                    position = int(parts[1])
                    residue = parts[2]

                    # Only store non-gap residues
                    if residue != '-':
                        positions[position] = residue
                        if chain_type is None:
                            chain_type = chain
                except (ValueError, IndexError):
                    # Skip lines that don't match expected format
                    pass

    if not positions:
        return None

    # Extract CDR regions based on IMGT numbering
    # CDR1: 27-38, CDR2: 56-65, CDR3: 105-117
    cdr1_positions = []
    cdr1_sequence = ""
    cdr2_positions = []
    cdr2_sequence = ""
    cdr3_positions = []
    cdr3_sequence = ""

    for pos in range(27, 39):
        if pos in positions:
            cdr1_positions.append(pos)
            cdr1_sequence += positions[pos]

    for pos in range(56, 66):
        if pos in positions:
            cdr2_positions.append(pos)
            cdr2_sequence += positions[pos]

    for pos in range(105, 118):
        if pos in positions:
            cdr3_positions.append(pos)
            cdr3_sequence += positions[pos]

    # Build numbering data structure
    numbering_data = {
        'scheme': 'imgt',
        'chain_type': chain_type or 'H',
        'species': species or 'unknown',
        'positions': positions,
        'cdr_regions': {
            'cdr1': {
                'positions': cdr1_positions,
                'sequence': cdr1_sequence,
                'imgt_range': (27, 38)
            },
            'cdr2': {
                'positions': cdr2_positions,
                'sequence': cdr2_sequence,
                'imgt_range': (56, 65)
            },
            'cdr3': {
                'positions': cdr3_positions,
                'sequence': cdr3_sequence,
                'imgt_range': (105, 117)
            }
        }
    }

    logger.debug(f"Parsed ANARCI numbering for {vhh_id}: {len(positions)} positions, "
                f"CDR1={len(cdr1_positions)}aa, CDR2={len(cdr2_positions)}aa, CDR3={len(cdr3_positions)}aa")

    return numbering_data

def run_anarci_numbering(vhh_sequences: List[Dict], config: Dict) -> List[Dict]:
    """Run ANARCI antibody numbering"""

    logger.info(f"Starting ANARCI numbering for {len(vhh_sequences)} sequences")

    # Check for conda ANARCI
    anarci_path = Path.home() / "miniconda3" / "bin" / "ANARCI"
    python_path = Path.home() / "miniconda3" / "bin" / "python"

    if not anarci_path.exists():
        logger.warning(f"ANARCI not found at {anarci_path}")
        for vhh in vhh_sequences:
            vhh['qc']['anarci_success'] = False
        return vhh_sequences

    logger.info(f"ANARCI found at {anarci_path}")

    # Create temporary FASTA file
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fasta', delete=False) as f:
        for vhh in vhh_sequences:
            f.write(f">{vhh['id']}\n{vhh['sequence']}\n")
        temp_fasta = f.name

    try:
        cmd = [
            str(python_path),
            str(anarci_path),
            "-i", temp_fasta,
            "-o", temp_fasta + "_out",
            "-s", "i",  # IMGT scheme
            "-r", "ig"  # Immunoglobulin
        ]

        logger.debug(f"Running ANARCI command: {' '.join(cmd)}")
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=30)

        if result.returncode == 0:
            logger.info("ANARCI execution successful")
            # Parse ANARCI output (ANARCI creates file without .txt extension)
            output_file = Path(temp_fasta + "_out")
            if output_file.exists():
                logger.debug(f"ANARCI output file found: {output_file}")
                with open(output_file, 'r') as f:
                    content = f.read()

                # Parse the full ANARCI output to extract numbering
                successful_count = 0
                for vhh in vhh_sequences:
                    numbering_data = parse_anarci_output(content, vhh['id'])
                    if numbering_data:
                        vhh['numbering'] = numbering_data
                        vhh['qc']['anarci_success'] = True
                        successful_count += 1
                        logger.debug(f"ANARCI numbering successful for {vhh['id']}: "
                                   f"CDR1={numbering_data['cdr_regions']['cdr1']['sequence']}, "
                                   f"CDR2={numbering_data['cdr_regions']['cdr2']['sequence']}, "
                                   f"CDR3={numbering_data['cdr_regions']['cdr3']['sequence']}")
                    else:
                        vhh['qc']['anarci_success'] = False
                        logger.debug(f"ANARCI numbering not found for {vhh['id']}")

                logger.info(f"ANARCI numbering completed for {successful_count}/{len(vhh_sequences)} sequences")

                # Clean up
                output_file.unlink()
                # ANARCI doesn't create a CSV with our command
        else:
            logger.warning(f"ANARCI failed: {result.stderr}")
            for vhh in vhh_sequences:
                vhh['qc']['anarci_success'] = False

    except Exception as e:
        logger.warning(f"ANARCI error: {str(e)}")
        for vhh in vhh_sequences:
            vhh['qc']['anarci_success'] = False

    finally:
        Path(temp_fasta).unlink(missing_ok=True)

    return vhh_sequences
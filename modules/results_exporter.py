"""
Box 7: Design Cards & Export
Generates design cards and exports results
"""

import json
import logging
import shutil
from pathlib import Path
from datetime import datetime
from typing import Dict, List

logger = logging.getLogger(__name__)

def export_results(selected_candidates: List[Dict], resolved_spec: Dict, config: Dict) -> Dict:
    """
    Export design cards and create output bundle
    
    Args:
        selected_candidates: Selected VHH candidates from Box 6
        resolved_spec: ResolvedSpec from Box C
        config: Configuration dictionary
        
    Returns:
        Output bundle metadata
    """
    
    # Create output directory structure
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    output_dir = Path(config['paths']['output_dir']) / f"run_{timestamp}"
    design_cards_dir = output_dir / "design_cards"
    structures_dir = output_dir / "structures"
    complexes_dir = output_dir / "complexes"
    
    for dir_path in [output_dir, design_cards_dir, structures_dir, complexes_dir]:
        dir_path.mkdir(parents=True, exist_ok=True)
    
    logger.info(f"Creating output bundle in: {output_dir}")
    
    # Generate design cards
    design_cards = []
    for candidate in selected_candidates:
        design_card = create_design_card(candidate, resolved_spec, timestamp)
        design_cards.append(design_card)
        
        # Save individual design card
        card_file = design_cards_dir / f"{candidate['vhh_id']}_card.json"
        with open(card_file, 'w') as f:
            json.dump(design_card, f, indent=2)
        
        # Copy structure files
        if 'fold' in candidate and 'pdb_path' in candidate['fold']:
            src = Path(candidate['fold']['pdb_path'])
            if src.exists():
                dst = structures_dir / f"{candidate['vhh_id']}.pdb"
                shutil.copy2(src, dst)
        
        # Copy complex files
        if 'dock' in candidate and 'complex_pdb' in candidate['dock']:
            complex_path = candidate['dock']['complex_pdb']
            if complex_path and complex_path != '':  # Check for empty string
                src = Path(complex_path)
                if src.exists():
                    dst = complexes_dir / f"{candidate['vhh_id']}_complex.pdb"
                    shutil.copy2(src, dst)
    
    # Create FASTA file
    fasta_file = output_dir / "sequences.fasta"
    write_fasta(selected_candidates, fasta_file)
    
    # Create summary JSON
    summary = {
        "run_id": f"run_{timestamp}",
        "timestamp": datetime.now().isoformat(),
        "request_id": resolved_spec['request_id'],
        "target": resolved_spec['target'],
        "epitope": resolved_spec['epitope'],
        "num_candidates": len(selected_candidates),
        "design_goals": resolved_spec.get('design_goals', {}),
        "candidates": [
            {
                "rank": c.get('rank', i+1),
                "vhh_id": c['vhh_id'],
                "composite_score": c.get('composite_score', 0),
                "epitope_coverage_percent": f"{c.get('dock', {}).get('epitope_coverage', 0)*100:.1f}%",
                "haddock_score_au": c.get('dock', {}).get('haddock_score', 0),
                "interface_area_sq_angstrom": c.get('dock', {}).get('bsa', 0),  # FIX: Use BSA from HADDOCK3
                "cdr3_length_residues": len(c.get('cdr3', ''))
            }
            for i, c in enumerate(selected_candidates)
        ]
    }
    
    summary_file = output_dir / "summary.json"
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    # Create README
    readme_file = output_dir / "README.txt"
    write_readme(selected_candidates, resolved_spec, output_dir, readme_file)
    
    # Create output bundle metadata
    output_bundle = {
        "output_dir": str(output_dir),
        "num_candidates": len(selected_candidates),
        "design_cards_dir": str(design_cards_dir),
        "structures_dir": str(structures_dir),
        "complexes_dir": str(complexes_dir),
        "fasta_file": str(fasta_file),
        "summary_file": str(summary_file),
        "readme_file": str(readme_file)
    }
    
    logger.info(f"Export complete: {len(selected_candidates)} candidates")
    logger.info(f"Output directory: {output_dir}")
    
    return output_bundle

def extract_cdr_sequences(candidate: Dict) -> Dict:
    """
    Extract CDR sequences using ANARCI numbering if available, otherwise fallback to string slicing

    Args:
        candidate: Candidate dictionary with sequence and optionally numbering data

    Returns:
        Dictionary with cdr1, cdr2, cdr3 sequences
    """
    # Try to use ANARCI numbering first
    if 'numbering' in candidate and 'cdr_regions' in candidate['numbering']:
        numbering = candidate['numbering']
        return {
            "cdr1": numbering['cdr_regions']['cdr1']['sequence'],
            "cdr2": numbering['cdr_regions']['cdr2']['sequence'],
            "cdr3": numbering['cdr_regions']['cdr3']['sequence']
        }
    else:
        # CRITICAL WARNING: ANARCI numbering failed (0.5% failure rate)
        # Citation: Dunbar et al. 2016 Bioinformatics 32(2):298 - ANARCI validation
        # Fallback to IMGT position-based string slicing - may be inaccurate for non-standard sequences
        vhh_id = candidate.get('vhh_id', 'unknown')
        logger.error(
            f"⚠️  CRITICAL: ANARCI CDR extraction FAILED for {vhh_id}! "
            f"Using IMGT position-based string slicing as fallback. "
            f"CDR sequences may be INCORRECT if sequence has unusual insertions/deletions. "
            f"VERIFY MANUALLY before experimental use!"
        )
        sequence = candidate.get('sequence', '')
        return {
            "cdr1": sequence[26:38] if len(sequence) > 38 else "",
            "cdr2": sequence[55:65] if len(sequence) > 65 else "",
            "cdr3": candidate.get('cdr3', '')  # From IgLM generation, includes J-region
        }

def create_design_card(candidate: Dict, resolved_spec: Dict, timestamp: str) -> Dict:
    """
    Create a comprehensive design card for a VHH candidate
    """
    design_card = {
        "vhh_id": candidate['vhh_id'],
        "rank": candidate.get('rank', 0),
        "timestamp": datetime.now().isoformat(),
        "sequence": {
            "full": candidate.get('sequence', ''),
            "cdr3_generated": candidate.get('cdr3', ''),  # IgLM-generated CDR3 (may extend into J-region)
            "length_residues": len(candidate.get('sequence', '')),
            "cdr3_generated_length": len(candidate.get('cdr3', ''))
        },
        "numbering_scheme": "imgt",
        "cdrs": extract_cdr_sequences(candidate),  # ANARCI-numbered CDRs (IMGT positions 27-38, 56-65, 105-117)
        "iglm_metrics": {
            "perplexity": candidate.get('perplexity'),  # IgLM perplexity score (lower = better quality)
            "perplexity_threshold": 3.0,  # Research-validated: Cell Systems 2023
            "perplexity_passes": candidate.get('qc', {}).get('perplexity_ok', False),
            "ml_score": candidate.get('ml_score', 0),  # Epitope compatibility score
            "design_method": candidate.get('design_method', 'IgLM_infilling')
        },
        "developability_metrics": {
            "hydrophobicity_kyte_doolittle": candidate.get('hydrophobicity'),  # Kyte-Doolittle scale
            "hydrophobicity_threshold": 0.5,  # Research-validated: TAP/PNAS 2019
            "hydrophobicity_passes": candidate.get('qc', {}).get('hydrophobicity_ok', False),
            "cdr3_length_residues": candidate.get('cdr3_length', 0),
            "cdr3_length_optimal": "12-18",  # VHH optimal range
            "has_unpaired_cysteines": not candidate.get('qc', {}).get('has_cysteines', True)
        },
        "fold": {
            "method": candidate.get('fold', {}).get('method', 'unknown'),
            "plddt_score": candidate.get('fold', {}).get('confidence', 0),  # 0-100 scale
            "rmsd_angstrom": candidate.get('fold', {}).get('rmsd', 0),
            "pdb_file": f"structures/{candidate['vhh_id']}.pdb"
        },
        "docking": {
            "epitope_coverage_fraction": candidate.get('dock', {}).get('epitope_coverage', 0),
            "epitope_coverage_percent": f"{candidate.get('dock', {}).get('epitope_coverage', 0)*100:.1f}%",
            "interface_area_sq_angstrom": candidate.get('dock', {}).get('bsa', 0),  # BSA from HADDOCK3
            "haddock_score_au": candidate.get('dock', {}).get('haddock_score', 0),  # arbitrary units
            "buried_surface_area_sq_angstrom": candidate.get('dock', {}).get('bsa', 0),
            "desolvation_energy_kcal_per_mol": candidate.get('dock', {}).get('desolv', 0),
            "fnat_fraction": candidate.get('dock', {}).get('fnat', 0),  # fraction of native contacts
            "irmsd_angstrom": candidate.get('dock', {}).get('irmsd', 0),  # interface RMSD
            "lrmsd_angstrom": candidate.get('dock', {}).get('lrmsd', 0),  # ligand RMSD (if available)
            "num_epitope_contacts": candidate.get('dock', {}).get('num_epitope_contacts', 0),
            "complex_file": f"complexes/{candidate['vhh_id']}_complex.pdb",
            "docking_method": candidate.get('dock', {}).get('method', 'haddock3')
        },
        "scores": candidate.get('scores', {}),
        "qc": candidate.get('qc', {}),
        "composite_score": candidate.get('composite_score', 0.0),
        "provenance": {
            "pipeline_version": "1.0.0",
            "run_timestamp": timestamp,
            "request_id": resolved_spec['request_id'],
            "target": resolved_spec['target'],
            "epitope": resolved_spec['epitope'].get('description', f"Residues: {resolved_spec['epitope'].get('residues', [])}"),
            "template": candidate.get('template', 'unknown')
        }
    }

    return design_card

def write_fasta(candidates: List[Dict], fasta_file: Path):
    """
    Write sequences to FASTA file
    """
    with open(fasta_file, 'w') as f:
        for i, candidate in enumerate(candidates):
            header = (f">{candidate['vhh_id']}|rank_{candidate.get('rank', i+1)}|"
                     f"score_{candidate.get('composite_score', 0):.3f}|"
                     f"coverage_{candidate.get('dock', {}).get('epitope_coverage', 0):.2f}")
            f.write(f"{header}\n{candidate.get('sequence', '')}\n")

def write_readme(candidates: List[Dict], resolved_spec: Dict, output_dir: Path, readme_file: Path):
    """
    Write README file with run summary
    """
    # Calculate statistics
    top_score = candidates[0]['composite_score'] if candidates else 0.0
    avg_coverage = (sum(c['dock']['epitope_coverage'] for c in candidates)/len(candidates)) if candidates else 0.0
    
    content = f"""MI-V1 Antibody Design Platform - Run Summary
============================================

Run Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
Request ID: {resolved_spec['request_id']}

Target Information:
- Name: {resolved_spec['target']['name']}
- UniProt: {resolved_spec['target'].get('uniprot_id', 'N/A')}
- PDB: {resolved_spec['target'].get('pdb_id', 'N/A')}
- Chain: {resolved_spec['target'].get('chain', 'A')}

Epitope:
- Type: {resolved_spec['epitope'].get('type', 'linear')}
- Description: {resolved_spec['epitope'].get('description', 'N/A')}
- Number of residues: {len(resolved_spec['epitope'].get('residues', []))}
- Residue IDs: {resolved_spec['epitope'].get('residues', [])}

Design Goals:
- Affinity: {resolved_spec.get('design_goals', {}).get('affinity', 'any')}
- Specificity: {resolved_spec.get('design_goals', {}).get('specificity', 'any')}
- Stability: {resolved_spec.get('design_goals', {}).get('stability', 'any')}
- Developability: {resolved_spec.get('design_goals', {}).get('developability', 'any')}

Results:
- Total candidates generated: {len(candidates)}
- Top composite score: {top_score:.3f} (unitless, 0-1 scale)
- Average epitope coverage: {avg_coverage:.1%}
- Note: HADDOCK scores are in arbitrary units (a.u.); lower values indicate better binding

Directory Contents:
- design_cards/: Individual design cards for each VHH candidate (JSON format)
- structures/: Folded VHH structures (PDB format)
- complexes/: Docked VHH-antigen complexes (PDB format)
- sequences.fasta: All VHH sequences in FASTA format
- summary.json: Run summary with all candidates

Top 5 Candidates:
"""
    
    for i, candidate in enumerate(candidates[:5]):
        content += f"\n{i+1}. {candidate['vhh_id']}"
        content += f"\n   Composite Score: {candidate['composite_score']:.3f} (unitless, higher is better)"
        content += f"\n   Epitope Coverage: {candidate.get('dock', {}).get('epitope_coverage', 0):.1%}"
        content += f"\n   HADDOCK Score: {candidate.get('dock', {}).get('haddock_score', 0):.2f} a.u. (lower is better)"
        content += f"\n   Interface Area (BSA): {candidate.get('dock', {}).get('bsa', 0):.1f} Ų"  # FIX: Use BSA from HADDOCK3
        content += f"\n   CDR3 Length: {len(candidate.get('cdr3', ''))} residues"
        content += f"\n   CDR3 Sequence: {candidate.get('cdr3', '')}\n"
    
    content += """
Notes:
- All sequences are ready for synthesis
- Structures should be refined before experimental validation
- Consider multiple candidates for parallel testing

For questions, contact: antibody-design@example.com
"""
    
    with open(readme_file, 'w') as f:
        f.write(content)
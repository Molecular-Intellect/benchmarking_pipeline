#!/usr/bin/env python3
"""
Debug version of MI-V1 pipeline with extensive print statements
"""

import sys
import os
import json
import yaml
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv

# Load environment variables
load_dotenv()

# Add boxes directory to path
sys.path.append(os.path.join(os.path.dirname(__file__), 'boxes'))

def load_config(config_path='config.yaml'):
    """Load configuration from YAML file"""
    print(f"\n{'='*60}")
    print("LOADING CONFIGURATION")
    print(f"{'='*60}")

    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)

    # Substitute environment variables
    if 'openai' in config and 'api_key' in config['openai']:
        if config['openai']['api_key'] == '${OPENAI_API_KEY}':
            api_key = os.getenv('OPENAI_API_KEY', '')
            config['openai']['api_key'] = api_key
            print(f"✓ OpenAI API key loaded: {'Yes' if api_key else 'No'}")
            print(f"  Key length: {len(api_key) if api_key else 0}")

    print(f"✓ Config loaded from: {config_path}")
    print(f"✓ Target: {config.get('target', {}).get('name')}")
    print(f"✓ VHH generation: {config.get('vhh_generation', {}).get('num_candidates')} candidates")

    return config

def debug_box_a():
    """Test Box A: Parse user input"""
    print(f"\n{'='*60}")
    print("BOX A: PARSE USER INPUT")
    print(f"{'='*60}")

    from box_a import parse_user_input

    user_input = "Design VHH binders to HER2 domain IV, high affinity, give me 2 candidates"
    print(f"Input: {user_input}")

    parse_request = parse_user_input(user_input)
    print(f"✓ Parse request created")
    print(f"  Request ID: {parse_request['request_id']}")
    print(f"  Natural language: {parse_request['natural_language'][:50]}...")

    return parse_request

def debug_box_b(parse_request, config):
    """Test Box B: LLM Parser"""
    print(f"\n{'='*60}")
    print("BOX B: LLM SPEC PARSER")
    print(f"{'='*60}")

    from box_b import parse_with_llm

    print("Calling OpenAI GPT-5-mini...")
    try:
        design_spec = parse_with_llm(parse_request, config)
        print(f"✓ Design spec generated")
        print(f"  Target: {design_spec.get('target', {}).get('name')}")
        print(f"  UniProt: {design_spec.get('target', {}).get('uniprot_id')}")
        print(f"  PDB: {design_spec.get('target', {}).get('pdb_id')}")
        print(f"  Epitope type: {design_spec.get('epitope', {}).get('type')}")
        print(f"  Affinity goal: {design_spec.get('design_goals', {}).get('affinity')}")
        print(f"  Num candidates: {design_spec.get('num_candidates')}")
    except Exception as e:
        print(f"✗ LLM parsing failed: {str(e)}")
        raise

    return design_spec

def debug_box_c(design_spec, config):
    """Test Box C: Validate and Resolve"""
    print(f"\n{'='*60}")
    print("BOX C: VALIDATE AND RESOLVE SPEC")
    print(f"{'='*60}")

    from box_c import validate_and_resolve_spec

    resolved_spec = validate_and_resolve_spec(design_spec, config)
    print(f"✓ Spec resolved")
    print(f"  Epitope residues: {len(resolved_spec['epitope']['residues'])} residues")
    print(f"  First 5 residues: {resolved_spec['epitope']['residues'][:5]}")
    print(f"  CDR3 length range: {resolved_spec['parameters']['cdr3_min_length']}-{resolved_spec['parameters']['cdr3_max_length']}")

    return resolved_spec

def debug_box_1(resolved_spec, config):
    """Test Box 1: Fetch Antigen Structure"""
    print(f"\n{'='*60}")
    print("BOX 1: FETCH ANTIGEN STRUCTURE")
    print(f"{'='*60}")

    from box_1 import fetch_antigen_structure

    antigen_path = fetch_antigen_structure(resolved_spec, config)

    if Path(antigen_path).exists():
        size = Path(antigen_path).stat().st_size
        print(f"✓ Antigen structure: {antigen_path}")
        print(f"  File size: {size:,} bytes")

        # Count atoms
        with open(antigen_path) as f:
            atom_count = sum(1 for line in f if line.startswith('ATOM'))
        print(f"  Atoms: {atom_count}")
    else:
        print(f"✗ Antigen file not found: {antigen_path}")

    return antigen_path

def debug_box_2(resolved_spec, antigen_path, config):
    """Test Box 2: Map Epitopes"""
    print(f"\n{'='*60}")
    print("BOX 2: MAP EPITOPES")
    print(f"{'='*60}")

    from box_2 import map_epitopes

    epitope_data = map_epitopes(resolved_spec, antigen_path, config)
    print(f"✓ Epitope mapped")
    print(f"  Residues: {len(epitope_data['residues'])}")
    print(f"  Centroid: {epitope_data['centroid']}")
    print(f"  Loops: {epitope_data['loops']}")

    return epitope_data

def debug_box_3(resolved_spec, epitope_data, config):
    """Test Box 3: Generate VHH Sequences"""
    print(f"\n{'='*60}")
    print("BOX 3: GENERATE VHH SEQUENCES")
    print(f"{'='*60}")

    from box_3 import generate_vhh_sequences

    # Temporarily set to generate only 1 sequence for debugging and reduce docking sampling
    config['vhh_generation']['num_candidates'] = 1
    config['docking']['haddock3_timeout'] = 3600  # 60 minutes for safety even in debug mode

    vhh_sequences = generate_vhh_sequences(resolved_spec, epitope_data, config)
    print(f"✓ Generated {len(vhh_sequences)} VHH sequences")

    # Show details for first sequence
    if vhh_sequences:
        vhh = vhh_sequences[0]
        print(f"\nFirst sequence details:")
        print(f"  ID: {vhh['id']}")
        print(f"  Length: {len(vhh['sequence'])}")
        print(f"  CDR3 length: {vhh['cdr3_length']}")
        print(f"  CDR3: {vhh['cdr3']}")
        print(f"  QC results:")
        for key, value in vhh['qc'].items():
            print(f"    {key}: {value}")
        if 'numbering' in vhh:
            print(f"  Numbering:")
            print(f"    Scheme: {vhh['numbering'].get('scheme')}")
            print(f"    Note: {vhh['numbering'].get('note', 'No note')}")

    # Count QC passed
    passed_qc = [v for v in vhh_sequences if all(
        value for key, value in v['qc'].items() if key != 'anarci_success'
    )]
    print(f"\nQC Summary:")
    print(f"  Passed basic QC: {len(passed_qc)}/{len(vhh_sequences)}")

    return vhh_sequences

def debug_box_4(vhh_sequences, config):
    """Test Box 4: Fold Sequences"""
    print(f"\n{'='*60}")
    print("BOX 4: FOLD SEQUENCES WITH ESMFOLD")
    print(f"{'='*60}")

    from box_4 import fold_sequences

    print(f"Folding {len(vhh_sequences)} sequences...")
    fold_models = fold_sequences(vhh_sequences, config)

    print(f"✓ Folded {len(fold_models)} structures")

    if fold_models:
        model = fold_models[0]
        print(f"\nFirst model details:")
        print(f"  VHH ID: {model['vhh_id']}")
        print(f"  PDB path: {model['pdb_path']}")
        print(f"  Confidence: {model['confidence']:.2f}")
        print(f"  Method: {model.get('method', 'unknown')}")

        if Path(model['pdb_path']).exists():
            size = Path(model['pdb_path']).stat().st_size
            print(f"  File exists: Yes ({size:,} bytes)")
        else:
            print(f"  File exists: No")

    return fold_models

def debug_box_5(fold_models, antigen_path, epitope_data, config):
    """Test Box 5: Perform Docking"""
    print(f"\n{'='*60}")
    print("BOX 5: PERFORM DOCKING WITH HADDOCK3")
    print(f"{'='*60}")

    from box_5 import perform_docking

    print(f"Docking {len(fold_models)} models...")
    print(f"Note: HADDOCK3 may fail if CNS has issues with PDB files")

    try:
        dock_poses = perform_docking(fold_models, antigen_path, epitope_data, config)
        print(f"✓ Generated {len(dock_poses)} docking poses")

        if dock_poses:
            pose = dock_poses[0]
            print(f"\nFirst pose details:")
            print(f"  VHH ID: {pose['vhh_id']}")
            print(f"  Complex PDB: {pose['complex_pdb']}")
            print(f"  Epitope coverage: {pose['epitope_coverage']:.2%}")
    except Exception as e:
        print(f"✗ Docking failed: {str(e)}")
        dock_poses = []

    return dock_poses

def debug_box_6(vhh_sequences, fold_models, dock_poses, resolved_spec, config):
    """Test Box 6: Score and Triage"""
    print(f"\n{'='*60}")
    print("BOX 6: SCORE AND TRIAGE")
    print(f"{'='*60}")

    from box_6 import score_and_triage

    selected = score_and_triage(vhh_sequences, fold_models, dock_poses, resolved_spec, config)
    print(f"✓ Selected {len(selected)} final candidates")

    if selected:
        candidate = selected[0]
        print(f"\nFirst candidate:")
        print(f"  ID: {candidate.get('vhh_id', 'N/A')}")
        print(f"  Final score: {candidate.get('composite_score', 'N/A')}")

    return selected

def debug_box_7(selected_candidates, resolved_spec, config):
    """Test Box 7: Export Results"""
    print(f"\n{'='*60}")
    print("BOX 7: EXPORT RESULTS")
    print(f"{'='*60}")

    from box_7 import export_results

    output_bundle = export_results(selected_candidates, resolved_spec, config)

    print(f"✓ Results exported")
    print(f"  Output directory: {output_bundle['output_dir']}")
    print(f"  Num candidates: {output_bundle['num_candidates']}")
    print(f"  Design cards: {output_bundle['design_cards_dir']}")
    print(f"  FASTA file: {output_bundle['fasta_file']}")

    return output_bundle

def main():
    """Run debug pipeline"""
    print(f"\n{'='*60}")
    print("MI-V1 DEBUG PIPELINE")
    print(f"Started at: {datetime.now()}")
    print(f"{'='*60}")

    try:
        # Load config
        config = load_config()

        # Ensure directories
        for key, path in config['paths'].items():
            Path(path).mkdir(parents=True, exist_ok=True)

        # Run each box with debugging
        parse_request = debug_box_a()
        design_spec = debug_box_b(parse_request, config)
        resolved_spec = debug_box_c(design_spec, config)
        antigen_path = debug_box_1(resolved_spec, config)
        epitope_data = debug_box_2(resolved_spec, antigen_path, config)
        vhh_sequences = debug_box_3(resolved_spec, epitope_data, config)
        fold_models = debug_box_4(vhh_sequences, config)
        dock_poses = debug_box_5(fold_models, antigen_path, epitope_data, config)
        selected_candidates = debug_box_6(vhh_sequences, fold_models, dock_poses, resolved_spec, config)
        output_bundle = debug_box_7(selected_candidates, resolved_spec, config)

        print(f"\n{'='*60}")
        print("PIPELINE COMPLETED SUCCESSFULLY")
        print(f"Final output: {output_bundle['output_dir']}")
        print(f"Candidates generated: {output_bundle['num_candidates']}")
        print(f"{'='*60}")

    except Exception as e:
        print(f"\n{'='*60}")
        print(f"PIPELINE FAILED")
        print(f"Error: {str(e)}")
        print(f"{'='*60}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == '__main__':
    main()
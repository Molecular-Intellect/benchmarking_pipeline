#!/usr/bin/env python3
"""
MI-V1 Antibody Design Platform - HER2 Prototype
Main entry point for the end-to-end pipeline
"""

import sys
import os
import json
import yaml
import argparse
import logging
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv

# Load environment variables from .env file
load_dotenv()

# Add modules directory to path
sys.path.append(os.path.join(os.path.dirname(__file__), 'modules'))

# Import all pipeline modules
from input_parser import parse_user_input
from llm_spec_generator import parse_with_llm
from target_resolver import validate_and_resolve_spec
from structure_fetcher import fetch_antigen_structure
from epitope_mapper import map_epitopes
from antibody_designer import generate_vhh_sequences  # Will extend to other formats
from structure_predictor import fold_sequences
from molecular_docker import perform_docking
from candidate_scorer import score_and_triage
from results_exporter import export_results

# Setup logging will be configured in main() based on verbosity

def load_config(config_path='config.yaml'):
    """Load configuration from YAML file"""
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    
    # Substitute environment variables
    if 'openai' in config and 'api_key' in config['openai']:
        if config['openai']['api_key'] == '${OPENAI_API_KEY}':
            config['openai']['api_key'] = os.getenv('OPENAI_API_KEY', '')
    
    return config

def ensure_directories(config):
    """Ensure all working directories exist"""
    for key, path in config['paths'].items():
        Path(path).mkdir(parents=True, exist_ok=True)
        logger.info(f"Ensured directory exists: {path}")

def run_pipeline(user_input, config, verbose=False):
    """
    Execute the complete MI-V1 pipeline
    """
    logger.info("="*60)
    logger.info("Starting MI-V1 Antibody Design Pipeline")
    logger.info(f"User Input: {user_input}")
    logger.info("="*60)
    
    try:
        # Input Parser: Parse user input
        logger.info("\n" + "="*50)
        logger.info("[Input Parser] PARSING USER REQUEST")
        logger.info("="*50)
        if verbose:
            logger.info(f"Raw input: '{user_input}'")
        parse_request = parse_user_input(user_input)
        logger.info(f"✓ Parse request created: {parse_request['request_id']}")
        if verbose:
            logger.debug(f"Full parse request: {json.dumps(parse_request, indent=2)}")
        
        # LLM Spec Generator: Generate structured specification
        logger.info("\n" + "="*50)
        logger.info("[LLM Spec Generator] GENERATING DESIGN SPECIFICATION")
        logger.info("="*50)
        if verbose:
            logger.info(f"Using LLM: {config['openai']['model']}")
        design_spec = parse_with_llm(parse_request, config)
        logger.info(f"✓ Target identified: {design_spec['target']['name']}")
        logger.info(f"✓ Epitope type: {design_spec['epitope']['type']}")
        logger.info(f"✓ Requested candidates: {design_spec['num_candidates']}")
        if verbose:
            logger.debug(f"Full design spec: {json.dumps(design_spec, indent=2)}")
        
        # Target Resolver: Validate and resolve target information
        logger.info("\n" + "="*50)
        logger.info("[Target Resolver] VALIDATING & RESOLVING TARGET")
        logger.info("="*50)
        resolved_spec = validate_and_resolve_spec(design_spec, config)
        logger.info(f"✓ UniProt ID: {resolved_spec['target']['uniprot_id']}")
        logger.info(f"✓ PDB ID: {resolved_spec['target']['pdb_id']}")
        logger.info(f"✓ Chain: {resolved_spec['target']['chain']}")
        logger.info(f"✓ Epitope residues: {len(resolved_spec['epitope']['residues'])} residues")
        if verbose:
            logger.info(f"  Residues: {resolved_spec['epitope']['residues']}")
            logger.debug(f"Full resolved spec: {json.dumps(resolved_spec, indent=2)}")
        
        # Structure Fetcher: Download antigen structure
        logger.info("\n" + "="*50)
        logger.info("[Structure Fetcher] RETRIEVING ANTIGEN STRUCTURE")
        logger.info("="*50)
        if verbose:
            logger.info(f"Fetching from RCSB PDB: {resolved_spec['target']['pdb_id']}")
        antigen_path = fetch_antigen_structure(resolved_spec, config)
        logger.info(f"✓ Structure downloaded: {antigen_path}")
        if verbose and Path(antigen_path).exists():
            size = Path(antigen_path).stat().st_size
            logger.info(f"  File size: {size:,} bytes")
        
        # Epitope Mapper: Map epitope residues
        logger.info("\n" + "="*50)
        logger.info("[Epitope Mapper] MAPPING EPITOPE RESIDUES")
        logger.info("="*50)
        epitope_data = map_epitopes(resolved_spec, antigen_path, config)
        logger.info(f"✓ Epitope mapped: {len(epitope_data['residues'])} residues")
        logger.info(f"✓ Epitope type: {'Continuous' if epitope_data['is_continuous'] else 'Discontinuous'}")
        logger.info(f"✓ Number of regions: {len(epitope_data['regions'])}")
        if verbose:
            logger.info(f"  Centroid: {[f'{x:.1f}' for x in epitope_data['centroid']]}")
            for i, region in enumerate(epitope_data['regions'], 1):
                logger.info(f"  Region {i}: {region['size']} residues ({region['start']}-{region['end']})")
        
        # Antibody Designer: Generate antibody sequences
        logger.info("\n" + "="*50)
        logger.info("[Antibody Designer] GENERATING ANTIBODY SEQUENCES")
        logger.info("="*50)
        if verbose:
            logger.info(f"Generating {config['vhh_generation']['initial_pool_size']} initial candidates")
            logger.info(f"CDR3 length range: {config['vhh_generation']['cdr3_min_length']}-{config['vhh_generation']['cdr3_max_length']}")
        vhh_sequences = generate_vhh_sequences(resolved_spec, epitope_data, config)
        logger.info(f"✓ Generated {len(vhh_sequences)} VHH candidates")
        if verbose and vhh_sequences:
            logger.info("Sample CDR3 sequences:")
            for i, vhh in enumerate(vhh_sequences[:3], 1):
                logger.info(f"  {vhh['id']}: {vhh['cdr3']} (length: {vhh['cdr3_length']})")
        
        # Structure Predictor: Predict 3D structures
        logger.info("\n" + "="*50)
        logger.info("[Structure Predictor] PREDICTING 3D STRUCTURES")
        logger.info("="*50)
        if verbose:
            logger.info(f"Folding {len(vhh_sequences)} sequences")
            logger.info("Using ESMFold API (https://api.esmatlas.com)")
        fold_models = fold_sequences(vhh_sequences, config)
        logger.info(f"✓ Folded {len(fold_models)} structures")
        if verbose:
            successful = len([f for f in fold_models if 'fold_path' in f and Path(f['fold_path']).exists()])
            cached = len([f for f in fold_models if f.get('cached', False)])
            logger.info(f"  Successful: {successful}, Cached: {cached}")
        
        # Molecular Docker: Perform docking simulations
        logger.info("\n" + "="*50)
        logger.info("[Molecular Docker] PERFORMING DOCKING SIMULATIONS")
        logger.info("="*50)
        if verbose:
            logger.info(f"Docking {len(fold_models)} structures")
            logger.info(f"Epitope restraints: {len(epitope_data['residues'])} residues")
            logger.info(f"Timeout: {config['docking']['haddock3_timeout']}s")
        dock_poses = perform_docking(fold_models, antigen_path, epitope_data, config, vhh_sequences)
        logger.info(f"✓ Generated {len(dock_poses)} docking poses")
        if verbose:
            successful = len([d for d in dock_poses if d.get('haddock_score') is not None])
            logger.info(f"  Successful dockings: {successful}/{len(fold_models)}")
        
        # Candidate Scorer: Score and rank candidates
        logger.info("\n" + "="*50)
        logger.info("[Candidate Scorer] SCORING & RANKING CANDIDATES")
        logger.info("="*50)
        if verbose:
            logger.info("Scoring metrics: HADDOCK score, BSA, binding energy, epitope coverage")
        selected_candidates = score_and_triage(
            vhh_sequences, fold_models, dock_poses, resolved_spec, config
        )
        logger.info(f"✓ Selected {len(selected_candidates)} final candidates")
        if verbose and selected_candidates:
            logger.info("Top candidates:")
            for i, cand in enumerate(selected_candidates[:3], 1):
                logger.info(f"  {i}. {cand['vhh_id']}: Score={cand.get('final_score', 0):.3f}")
        
        # Results Exporter: Export final results
        logger.info("\n" + "="*50)
        logger.info("[Results Exporter] EXPORTING RESULTS")
        logger.info("="*50)
        output_bundle = export_results(selected_candidates, resolved_spec, config)
        logger.info(f"✓ Results exported to: {output_bundle['output_dir']}")
        if verbose:
            logger.info(f"  Design cards: {output_bundle['design_cards_dir']}")
            logger.info(f"  FASTA file: {output_bundle['fasta_file']}")
            logger.info(f"  Structure files: {output_bundle['structures_dir']}")
            logger.info(f"  Summary report: {output_bundle['summary_file']}")
        
        if verbose:
            logger.info("\n" + "="*70)
            logger.info(" PIPELINE SUMMARY ")
            logger.info("="*70)
            logger.info(f"Target: {resolved_spec['target']['name']}")
            logger.info(f"PDB: {resolved_spec['target']['pdb_id']}")
            logger.info(f"Epitope: {len(resolved_spec['epitope']['residues'])} residues")
            logger.info(f"Generated: {len(selected_candidates)} VHH candidates")
            logger.info(f"Output: {output_bundle['output_dir']}")
            logger.info("="*70)
        
        return output_bundle
        
    except Exception as e:
        logger.error("\n" + "="*50)
        logger.error("PIPELINE FAILED")
        logger.error("="*50)
        logger.error(f"Error: {str(e)}", exc_info=verbose)
        raise

def setup_logging(verbose=False):
    """Setup logging configuration"""
    level = logging.DEBUG if verbose else logging.INFO

    # Create formatters
    file_formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    )
    console_formatter = logging.Formatter(
        '%(levelname)s - %(message)s' if not verbose else
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    )

    # Setup root logger
    root_logger = logging.getLogger()
    root_logger.setLevel(level)
    root_logger.handlers.clear()

    # Add file handler
    file_handler = logging.FileHandler('mi_v1_pipeline.log')
    file_handler.setFormatter(file_formatter)
    root_logger.addHandler(file_handler)

    # Add console handler
    console_handler = logging.StreamHandler()
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)

    return logging.getLogger(__name__)

def main():
    """Main entry point"""
    parser = argparse.ArgumentParser(
        description='MI-V1 Antibody Design Platform - Universal Target Support',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s "Design 5 VHH antibodies targeting HER2"
  %(prog)s "Generate antibodies for PD-1" --verbose
  %(prog)s "Create nanobodies against CD19" --test --verbose
        """
    )
    parser.add_argument(
        'input',
        type=str,
        help='Natural language design request'
    )
    parser.add_argument(
        '--config',
        type=str,
        default='config.yaml',
        help='Path to configuration file'
    )
    parser.add_argument(
        '--verbose', '-v',
        action='store_true',
        help='Enable verbose output with detailed progress'
    )
    parser.add_argument(
        '--test',
        action='store_true',
        help='Test mode - reduce number of candidates for faster testing'
    )
    parser.add_argument(
        '--no-interactive',
        action='store_true',
        help='Disable interactive prompts for epitope validation (auto-correct invalid inputs)'
    )

    args = parser.parse_args()

    # Setup logging based on verbosity
    global logger
    logger = setup_logging(args.verbose)

    # Print banner in verbose mode
    if args.verbose:
        print("\n" + "="*70)
        print(" MI-V1 ANTIBODY DESIGN PLATFORM ")
        print(" Universal VHH Generation Pipeline ")
        print("="*70)
        print(f"Timestamp: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"Input: {args.input}")
        print(f"Config: {args.config}")
        print(f"Mode: {'TEST' if args.test else 'PRODUCTION'}")
        print("="*70 + "\n")

    # Load configuration
    config = load_config(args.config)

    # Add interactive mode to config (default ON, opt-out with --no-interactive)
    config['interactive_mode'] = not args.no_interactive

    # Apply test mode settings
    if args.test:
        logger.info("🧪 TEST MODE: Reducing candidate pool for faster testing")
        if 'vhh_generation' in config:
            if 'initial_pool_size' in config['vhh_generation']:
                config['vhh_generation']['initial_pool_size'] = min(2, config['vhh_generation']['initial_pool_size'])
            if 'num_candidates' in config['vhh_generation']:
                config['vhh_generation']['num_candidates'] = min(2, config['vhh_generation']['num_candidates'])
        if 'docking' in config:
            config['docking']['haddock3_timeout'] = 3600  # 60 minutes for safety even in test mode

    # Ensure directories exist
    ensure_directories(config)
    
    # Run pipeline
    try:
        result = run_pipeline(args.input, config, verbose=args.verbose)

        if args.verbose:
            print("\n" + "="*70)
            print(" PIPELINE COMPLETED SUCCESSFULLY ")
            print("="*70)

        print(f"\n✅ Success! Results saved to: {result['output_dir']}")
        print(f"   - {result['num_candidates']} VHH candidates generated")
        print(f"   - Design cards: {result['design_cards_dir']}")
        print(f"   - FASTA file: {result['fasta_file']}")
        print(f"   - Structure files: {result['structures_dir']}")
        sys.exit(0)
    except Exception as e:
        print(f"\n❌ Pipeline failed: {str(e)}")
        print("Check mi_v1_pipeline.log for details")
        sys.exit(1)

if __name__ == '__main__':
    main()
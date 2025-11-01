#!/usr/bin/env python3
"""
MI-V1 Antibody Design Platform - Enhanced Pipeline Runner
With rich formatting and detailed progress tracking
"""

import sys
import os
import json
import yaml
import argparse
import logging
import time
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv

# Rich formatting imports
from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn, BarColumn, TimeRemainingColumn
from rich.panel import Panel
from rich.table import Table
from rich.logging import RichHandler
from rich.layout import Layout
from rich.live import Live
from rich import print as rprint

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

# Setup console
console = Console()

def setup_logging(verbose=False):
    """Setup logging with rich formatting"""
    level = logging.DEBUG if verbose else logging.INFO

    # Setup file handler
    file_handler = logging.FileHandler('mi_v1_pipeline.log')
    file_formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    )
    file_handler.setFormatter(file_formatter)

    # Setup rich console handler for terminal
    console_handler = RichHandler(
        console=console,
        show_path=verbose,
        markup=True,
        rich_tracebacks=True
    )

    # Configure root logger
    logging.basicConfig(
        level=level,
        handlers=[file_handler, console_handler],
        force=True
    )

    return logging.getLogger(__name__)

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

def run_pipeline_enhanced(user_input, config, verbose=False, test_mode=False):
    """Execute the pipeline with enhanced progress tracking"""

    logger = logging.getLogger(__name__)

    # Print banner
    console.print("─" * 100, style="cyan")
    console.print("MI-V1 ANTIBODY DESIGN PLATFORM", justify="center", style="bold cyan")
    console.print("─" * 100, style="cyan")

    # Show initialization panel
    init_panel = Panel(
        f"[bold]Request:[/bold] {user_input}\n"
        f"[bold]Started:[/bold] {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
        f"[bold]Mode:[/bold] {'Test' if test_mode else 'Production'}",
        title="Pipeline Initialization",
        border_style="green"
    )
    console.print(init_panel)

    # Check for IgLM
    try:
        from iglm import IgLM
        console.print("  ✓ IgLM model available for ML-based generation", style="green")
    except ImportError:
        console.print("  ⚠ IgLM not available, will use rule-based generation", style="yellow")

    # Setup progress bars
    progress = Progress(
        SpinnerColumn(),
        TextColumn("[bold blue]{task.description}", justify="right"),
        BarColumn(bar_width=40),
        "[progress.percentage]{task.percentage:>3.0f}%",
        TimeRemainingColumn(),
        console=console
    )

    with progress:
        # Add tasks
        task_input = progress.add_task("Input Processing", total=3)
        task_struct = progress.add_task("Structure & Epitopes", total=2)
        task_vhh = progress.add_task("VHH Generation", total=1)
        task_model = progress.add_task("Structure Modeling", total=1)
        task_dock = progress.add_task("Docking", total=1)
        task_export = progress.add_task("Scoring & Export", total=2)

        try:
            # Input Parser: Parse user input
            console.print("\n" + "─" * 100, style="cyan")
            console.print("INPUT PARSER: Parse User Request", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Converting natural language to structured request")

            parse_request = parse_user_input(user_input)
            logger.info(f"Created parse request: {parse_request['request_id']}")

            console.print(f"    Request ID: {parse_request['request_id']}")
            console.print(f"    Raw input length: {len(user_input)} chars")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_input, advance=1)

            # LLM Spec Generator: Generate structured spec
            console.print("\n" + "─" * 100, style="cyan")
            console.print("LLM SPEC GENERATOR: Design Specification", justify="center", style="bold")
            console.print("─" * 100, style="cyan")

            if verbose:
                console.print(f"    🔄 API: OpenAI → {config['openai']['model']}", style="yellow")

            design_spec = parse_with_llm(parse_request, config)

            console.print(f"    ✅ API: OpenAI → {config['openai']['model']}", style="green")
            console.print(f"    Target: {design_spec['target']['name']}")
            console.print(f"    Candidates requested: {design_spec['num_candidates']}")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_input, advance=1)

            # Target Resolver: Validate and resolve target
            console.print("\n" + "─" * 100, style="cyan")
            console.print("TARGET RESOLVER: Validate & Resolve IDs", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Validating specification and resolving identifiers")

            resolved_spec = validate_and_resolve_spec(design_spec, config)

            console.print(f"    UniProt ID: {resolved_spec['target']['uniprot_id']}")
            console.print(f"    PDB ID: {resolved_spec['target']['pdb_id']}")
            console.print(f"    Epitope residues: {len(resolved_spec['epitope']['residues'])}")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_input, advance=1)

            # Structure Fetcher: Download antigen structure
            console.print("\n" + "─" * 100, style="cyan")
            console.print("STRUCTURE FETCHER: Download PDB Structure", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Downloading PDB structure from RCSB")

            if verbose:
                console.print(f"    🔄 API: RCSB PDB → {resolved_spec['target']['pdb_id']}.pdb", style="yellow")

            antigen_path = fetch_antigen_structure(resolved_spec, config)

            if Path(antigen_path).exists():
                size = Path(antigen_path).stat().st_size
                console.print(f"    ✅ API: RCSB PDB → {resolved_spec['target']['pdb_id']}.pdb", style="green")
                console.print(f"    Structure size: {size:,} bytes")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_struct, advance=1)

            # Epitope Mapper: Map epitope residues
            console.print("\n" + "─" * 100, style="cyan")
            console.print("EPITOPE MAPPER: Map 3D Coordinates", justify="center", style="bold")
            console.print("─" * 100, style="cyan")

            epitope_data = map_epitopes(resolved_spec, antigen_path, config)

            console.print(f"    Epitope residues: {len(epitope_data['residues'])}")
            console.print(f"    Chain: {epitope_data['chain']}")

            if epitope_data.get('regions'):
                for i, region in enumerate(epitope_data['regions'][:3], 1):
                    console.print(f"  → region{i}: {region['size']} residues")

            console.print(f"  ✅ Complete", style="green")
            progress.update(task_struct, advance=1)

            # Antibody Designer: Generate antibody sequences
            console.print("\n" + "─" * 100, style="cyan")
            console.print("ANTIBODY DESIGNER: Generate Sequences", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Generating antibody sequences with IgLM")

            vhh_sequences = generate_vhh_sequences(resolved_spec, epitope_data, config)

            console.print(f"    Sequences generated: {len(vhh_sequences)}")
            if vhh_sequences:
                cdr3_lengths = [v['cdr3_length'] for v in vhh_sequences]
                console.print(f"    CDR3 length range: {min(cdr3_lengths)}-{max(cdr3_lengths)} aa")

                # Show first 3 CDR3s
                for i, vhh in enumerate(vhh_sequences[:3], 1):
                    console.print(f"  ✓ CDR3 {i}: {vhh['cdr3']}", style="green")

            console.print(f"  ✅ Complete", style="green")
            progress.update(task_vhh, advance=1)

            # Structure Predictor: Predict 3D structures
            console.print("\n" + "─" * 100, style="cyan")
            console.print("STRUCTURE PREDICTOR: 3D Folding", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Predicting 3D structures using ESMFold")

            if verbose:
                for i, vhh in enumerate(vhh_sequences, 1):
                    console.print(f"  [{i}/{len(vhh_sequences)}] Folding sequence {i}/{len(vhh_sequences)}")
                    console.print(f"    🔄 API: ESMFold → sequence_{i}", style="yellow")

            fold_models = fold_sequences(vhh_sequences, config)

            console.print(f"    Structures folded: {len(fold_models)}")
            console.print(f"    Methods used: ESMFold/cached")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_model, advance=1)

            # Molecular Docker: Perform docking simulations
            console.print("\n" + "─" * 100, style="cyan")
            console.print("MOLECULAR DOCKER: HADDOCK3 Docking", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Running HADDOCK3 molecular docking")

            dock_poses = perform_docking(fold_models, antigen_path, epitope_data, config, vhh_sequences)

            if dock_poses:
                scores = [d.get('haddock_score', 0) for d in dock_poses if d.get('haddock_score')]
                if scores:
                    console.print(f"    ✅ API: HADDOCK3 → protein-protein docking", style="green")
                    console.print(f"    Docked poses: {len(dock_poses)}")
                    console.print(f"    Best HADDOCK score: {min(scores):.1f}")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_dock, advance=1)

            # Candidate Scorer: Score and rank candidates
            console.print("\n" + "─" * 100, style="cyan")
            console.print("CANDIDATE SCORER: Rank & Select", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Ranking candidates by multiple criteria")
            console.print("  → Calculating epitope coverage scores")
            console.print("  → Evaluating binding energies")
            console.print("  → Assessing developability metrics")
            console.print("  → Clustering by CDR3 similarity")

            selected_candidates = score_and_triage(
                vhh_sequences, fold_models, dock_poses, resolved_spec, config
            )

            console.print(f"    Final candidates: {len(selected_candidates)}")

            # Show top 3
            for i, cand in enumerate(selected_candidates[:3], 1):
                score = cand.get('final_score', 0)
                console.print(f"  ✓ Top {i}: {cand['vhh_id']} (score: {score:.3f})", style="green")

            console.print(f"  ✅ Complete", style="green")
            progress.update(task_export, advance=1)

            # Results Exporter: Export final results
            console.print("\n" + "─" * 100, style="cyan")
            console.print("RESULTS EXPORTER: Save Output", justify="center", style="bold")
            console.print("─" * 100, style="cyan")
            console.print("Saving results and generating visualizations")
            console.print("  → Writing JSON summary")
            console.print("  → Exporting FASTA sequences")
            console.print("  → Saving PDB structures")
            console.print("  → Generating analysis plots")

            output_bundle = export_results(selected_candidates, resolved_spec, config)

            console.print(f"    Output directory: {output_bundle['output_dir']}")
            console.print(f"  ✅ Complete", style="green")
            progress.update(task_export, advance=1)

            # Complete all tasks
            progress.update(task_input, completed=3)
            progress.update(task_struct, completed=2)
            progress.update(task_vhh, completed=1)
            progress.update(task_model, completed=1)
            progress.update(task_dock, completed=1)
            progress.update(task_export, completed=2)

        except Exception as e:
            logger.error(f"Pipeline failed: {str(e)}")
            raise

    # Print final summary
    console.print("\n" + "─" * 100, style="cyan")
    console.print("PIPELINE COMPLETE", justify="center", style="bold green")
    console.print("─" * 100, style="cyan")

    # Create summary table
    table = Table(title="Pipeline Summary", show_header=True, header_style="bold magenta")
    table.add_column("Metric", style="cyan", width=30)
    table.add_column("Value", style="green")

    table.add_row("Total Time", f"{time.time() - start_time:.1f} seconds")
    table.add_row("Success", "✅ Yes")
    table.add_row("Target", resolved_spec['target']['name'])
    table.add_row("Candidates Generated", str(len(selected_candidates)))
    table.add_row("Generation Method", "ML (IgLM)" if vhh_sequences[0].get('design_method') == 'IgLM_infilling' else "Rule-based")
    table.add_row("Output Directory", str(output_bundle['output_dir']))

    console.print(table)

    return output_bundle

def main():
    """Main entry point"""
    parser = argparse.ArgumentParser(
        description='MI-V1 Antibody Design Platform - Enhanced Pipeline Runner',
        formatter_class=argparse.RawDescriptionHelpFormatter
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
        help='Enable verbose output'
    )
    parser.add_argument(
        '--test',
        action='store_true',
        help='Test mode - reduce candidates for faster testing'
    )

    args = parser.parse_args()

    # Track start time
    global start_time
    start_time = time.time()

    # Setup logging
    logger = setup_logging(args.verbose)

    # Load configuration
    config = load_config(args.config)

    # Apply test mode settings
    if args.test:
        console.print("[bold yellow]Running in TEST MODE with reduced parameters[/bold yellow]")
        if 'vhh_generation' in config:
            for key in ['initial_pool_size', 'num_candidates']:
                if key in config['vhh_generation']:
                    config['vhh_generation'][key] = min(2, config['vhh_generation'].get(key, 2))
        if 'docking' in config:
            config['docking']['haddock3_timeout'] = 3600  # 60 minutes for safety even in test mode

    # Ensure directories exist
    ensure_directories(config)

    # Run pipeline
    try:
        result = run_pipeline_enhanced(args.input, config, args.verbose, args.test)
        console.print(f"\n[bold green]✅ Success! Results saved to: {result['output_dir']}[/bold green]")
        sys.exit(0)
    except Exception as e:
        console.print(f"\n[bold red]❌ Pipeline failed: {str(e)}[/bold red]")
        if args.verbose:
            console.print_exception()
        sys.exit(1)

if __name__ == '__main__':
    main()
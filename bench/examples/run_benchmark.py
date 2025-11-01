#!/usr/bin/env python3
"""
Example script demonstrating how to use the MI benchmarking framework.

This script shows how to:
1. Set up the benchmarking environment
2. Fetch and process datasets
3. Run evaluations
4. Generate visualizations
"""

import sys
from pathlib import Path
import logging

# Add the src directory to the path
sys.path.append(str(Path(__file__).parent.parent / "src"))

from io.datasets import process_dataset, load_metadata
from io.sifts import download_sifts_xml, get_uniprot_to_pdb_mapping
from metrics.pose import evaluate_pose
from integration.mi_platform import benchmark_mi_platform
import json

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    """Run a complete benchmarking example."""
    logger.info("Starting MI Benchmarking Example")
    
    # Define paths
    bench_dir = Path(__file__).parent.parent
    config_dir = bench_dir / "configs"
    data_dir = bench_dir / "data"
    runs_dir = bench_dir / "runs"
    
    # Step 1: Process dataset
    logger.info("Step 1: Processing dataset")
    try:
        dataset_config = config_dir / "dataset.yaml"
        sifts_dir = data_dir / "sifts"
        
        metadata = process_dataset(dataset_config, data_dir, sifts_dir)
        logger.info(f"Processed {len(metadata)} complexes")
        
    except Exception as e:
        logger.error(f"Dataset processing failed: {e}")
        return
    
    # Step 2: Test SIFTS mapping
    logger.info("Step 2: Testing SIFTS mapping")
    try:
        # Test SIFTS mapping for HER2
        uniprot_to_pdb = get_uniprot_to_pdb_mapping(
            "P04626", "1N8Z", "A", sifts_dir
        )
        logger.info(f"SIFTS mapping for HER2: {len(uniprot_to_pdb)} residues mapped")
        
    except Exception as e:
        logger.warning(f"SIFTS mapping test failed: {e}")
    
    # Step 3: Test pose evaluation
    logger.info("Step 3: Testing pose evaluation")
    try:
        # Create test PDB files
        test_pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        test_pdb = data_dir / "test.pdb"
        with open(test_pdb, 'w') as f:
            f.write(test_pdb_content)
        
        # Evaluate pose
        metrics = evaluate_pose(
            test_pdb, test_pdb, "A", "B", [1], [1]
        )
        
        logger.info(f"Pose evaluation metrics: {metrics}")
        
        # Clean up
        test_pdb.unlink()
        
    except Exception as e:
        logger.warning(f"Pose evaluation test failed: {e}")
    
    # Step 4: Run MI platform benchmark (if available)
    logger.info("Step 4: Running MI platform benchmark")
    try:
        # Check if MI platform config exists
        mi_config = Path("../config.yaml")
        if mi_config.exists():
            results = benchmark_mi_platform(
                metadata, mi_config, runs_dir
            )
            logger.info(f"MI platform benchmark completed: {len(results)} results")
        else:
            logger.info("MI platform config not found, skipping MI platform benchmark")
            
    except Exception as e:
        logger.warning(f"MI platform benchmark failed: {e}")
    
    # Step 5: Generate summary
    logger.info("Step 5: Generating summary")
    try:
        summary = {
            "total_complexes": len(metadata),
            "splits": {
                split: len([m for m in metadata.values() if m['split'] == split])
                for split in set(m['split'] for m in metadata.values())
            },
            "complexes": list(metadata.keys())
        }
        
        summary_file = runs_dir / "benchmark_summary.json"
        runs_dir.mkdir(parents=True, exist_ok=True)
        
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2)
        
        logger.info(f"Summary saved to {summary_file}")
        
    except Exception as e:
        logger.error(f"Summary generation failed: {e}")
    
    logger.info("Benchmarking example completed!")


if __name__ == "__main__":
    main()

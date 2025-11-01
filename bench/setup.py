#!/usr/bin/env python3
"""
Setup script for MI Benchmarking Framework.

This script initializes the benchmarking environment and runs basic tests.
"""

import subprocess
import sys
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def run_command(cmd: str, description: str) -> bool:
    """Run a command and return success status."""
    logger.info(f"Running: {description}")
    try:
        result = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
        logger.info(f"✓ {description} completed successfully")
        return True
    except subprocess.CalledProcessError as e:
        logger.error(f"✗ {description} failed: {e}")
        logger.error(f"Error output: {e.stderr}")
        return False


def main():
    """Setup the benchmarking framework."""
    logger.info("Setting up MI Benchmarking Framework")
    
    # Check if we're in the right directory
    if not Path("pyproject.toml").exists():
        logger.error("Please run this script from the bench/ directory")
        sys.exit(1)
    
    # Step 1: Install dependencies
    logger.info("Step 1: Installing dependencies")
    if not run_command("poetry install", "Installing Python dependencies"):
        logger.error("Failed to install dependencies")
        sys.exit(1)
    
    # Step 2: Create directories
    logger.info("Step 2: Creating directories")
    directories = [
        "data/pdb_raw",
        "data/pdb_renum", 
        "data/meta",
        "data/sifts",
        "runs",
        "plots"
    ]
    
    for dir_path in directories:
        Path(dir_path).mkdir(parents=True, exist_ok=True)
        logger.info(f"Created directory: {dir_path}")
    
    # Step 3: Run tests
    logger.info("Step 3: Running tests")
    if not run_command("poetry run pytest tests/ -v", "Running unit tests"):
        logger.warning("Some tests failed, but continuing with setup")
    
    # Step 4: Test CLI
    logger.info("Step 4: Testing CLI")
    if not run_command("poetry run mi-bench --help", "Testing CLI help"):
        logger.warning("CLI test failed, but continuing with setup")
    
    # Step 5: Fetch sample data
    logger.info("Step 5: Fetching sample data")
    if not run_command(
        "poetry run mi-bench fetch-data --config configs/dataset.yaml --data-dir data --sifts-dir data/sifts",
        "Fetching benchmark datasets"
    ):
        logger.warning("Dataset fetching failed, but continuing with setup")
    
    # Step 6: Run example
    logger.info("Step 6: Running example")
    if not run_command(
        "python examples/run_benchmark.py",
        "Running benchmark example"
    ):
        logger.warning("Example run failed, but continuing with setup")
    
    logger.info("Setup completed!")
    logger.info("You can now run:")
    logger.info("  make help          - Show available commands")
    logger.info("  make fetch         - Fetch benchmark datasets")
    logger.info("  make eval          - Run full evaluation")
    logger.info("  make viz           - Generate visualizations")


if __name__ == "__main__":
    main()

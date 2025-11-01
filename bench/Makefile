# MI Benchmarking Framework Makefile

.PHONY: help install fetch renum fold dock score eval viz clean test

# Default target
help:
	@echo "MI Benchmarking Framework"
	@echo "========================"
	@echo ""
	@echo "Available targets:"
	@echo "  install     - Install dependencies"
	@echo "  fetch       - Fetch benchmark datasets"
	@echo "  renum       - Renumber PDB files"
	@echo "  fold        - Fold protein sequences"
	@echo "  dock        - Dock structures"
	@echo "  score       - Score poses"
	@echo "  eval        - Run full evaluation"
	@echo "  viz         - Generate visualizations"
	@echo "  test        - Run tests"
	@echo "  clean       - Clean up generated files"
	@echo ""

# Installation
install:
	@echo "Installing dependencies..."
	poetry install

# Dataset fetching
fetch:
	@echo "Fetching benchmark datasets..."
	poetry run mi-bench fetch-data --config configs/dataset.yaml --data-dir data --sifts-dir data/sifts

# PDB renumbering
renum:
	@echo "Renumbering PDB files..."
	@for pdb in 1N8Z 7URX 4ZQK 4Z18 1IVO; do \
		echo "Renumbering $$pdb..."; \
		poetry run mi-bench renumber $$pdb P04626 A --data-dir data --sifts-dir data/sifts; \
	done

# Structure folding
fold:
	@echo "Folding protein structures..."
	@mkdir -p runs/$(shell date +%Y%m%d_%H%M%S)
	poetry run mi-bench fold QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAGISRSGGSTVYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAAWGQGTQVTVSS --output-dir runs --engine esmfold

# Molecular docking
dock:
	@echo "Running molecular docking..."
	@mkdir -p runs/$(shell date +%Y%m%d_%H%M%S)
	poetry run mi-bench dock data/pdb_raw/1N8Z.pdb data/pdb_raw/1N8Z.pdb --output-dir runs --engine haddock3

# Pose scoring
score:
	@echo "Scoring poses..."
	@mkdir -p runs/$(shell date +%Y%m%d_%H%M%S)
	poetry run mi-bench score runs/latest/docked_pose.pdb data/pdb_raw/1N8Z.pdb --output-dir runs

# Full evaluation
eval:
	@echo "Running full evaluation pipeline..."
	@mkdir -p runs/$(shell date +%Y%m%d_%H%M%S)
	poetry run mi-bench eval --config configs/dataset.yaml --output-dir runs --split test

# Visualization
viz:
	@echo "Generating visualizations..."
	@if [ -d "runs" ]; then \
		latest_run=$$(ls -t runs/ | head -n1); \
		poetry run mi-bench viz runs/$$latest_run --output-dir plots; \
	else \
		echo "No runs directory found. Run 'make eval' first."; \
	fi

# Testing
test:
	@echo "Running tests..."
	poetry run pytest tests/ -v

# Clean up
clean:
	@echo "Cleaning up generated files..."
	rm -rf runs/ plots/ data/pdb_raw/ data/pdb_renum/ data/meta/ data/sifts/
	rm -f benchmark.log

# Development setup
dev-setup: install
	@echo "Setting up development environment..."
	poetry run pre-commit install

# Format code
format:
	@echo "Formatting code..."
	poetry run black .
	poetry run isort .

# Type checking
type-check:
	@echo "Running type checks..."
	poetry run mypy .

# Linting
lint:
	@echo "Running linters..."
	poetry run black --check .
	poetry run isort --check-only .

# Full CI pipeline
ci: format type-check lint test
	@echo "CI pipeline complete"

# Quick benchmark run
quick-bench: fetch eval viz
	@echo "Quick benchmark complete"

# Full benchmark run
full-bench: install fetch renum fold dock score eval viz
	@echo "Full benchmark complete"

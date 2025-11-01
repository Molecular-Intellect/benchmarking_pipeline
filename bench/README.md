# MI-V1 Benchmarking Framework

**Comprehensive evaluation framework for competitive antibody design benchmarking against industry leaders like Chai Discovery.**

---

## 🎯 Overview

The MI-V1 Benchmarking Framework provides rigorous, reproducible evaluation of antibody design methods against established benchmarks. Built specifically for competitive analysis against Chai Discovery's Chai-2 model and other state-of-the-art approaches.

### Key Features

- **SIFTS Integration**: UniProt ↔ PDB residue mapping for accurate epitope validation
- **Comprehensive Metrics**: DockQ, iRMSD, Fnat, BSA, epitope adherence
- **Chai-2 Comparable Evaluation**: Standardized benchmarking against industry leaders
- **Epitope Precision Focus**: Your unique competitive advantage
- **Open Source & Transparent**: Fully reproducible results
- **Multi-Engine Support**: HADDOCK3, ESMFold, LightDock comparison

---

## 🚀 Quick Start

### Installation

```bash
# Setup benchmarking environment
cd bench/
python setup.py

# Verify installation
mi-bench --help
```

### Basic Usage

```bash
# Run quick benchmark (5 complexes)
make quick-bench

# Run full evaluation pipeline
make eval

# Generate visualizations
make viz
```

### Command Line Interface

```bash
# Fetch benchmark datasets
mi-bench fetch-data --config configs/dataset.yaml

# Run comprehensive evaluation
mi-bench eval --config configs/dataset.yaml --split test

# Generate competitive analysis plots
mi-bench viz --rundir runs/latest

# Test specific components
mi-bench score pose.pdb reference.pdb
mi-bench dock receptor.pdb ligand.pdb --engine haddock3
```

---

## 📊 Competitive Positioning

### vs Chai Discovery Chai-2

| Aspect | Chai-2 | MI Platform | Winner |
|--------|--------|-------------|---------|
| **Experimental Hit Rate** | 16-20% | Unknown | Chai-2 |
| **De Novo Design** | Full CDRs | CDR3 only | Chai-2 |
| **Epitope Precision** | Unclear | High (HADDOCK3) | **MI Platform** |
| **Speed** | 2 weeks | Hours | **MI Platform** |
| **Cost** | Commercial | Free | **MI Platform** |
| **Transparency** | Black box | Open source | **MI Platform** |

### Key Differentiators

1. **Epitope Precision**: Your unique strength with HADDOCK3 epitope-constrained docking
2. **Open Source**: Fully transparent and reproducible
3. **Research-First**: Designed for academic collaboration
4. **Cost-Effective**: Free to run vs commercial licensing

---

## 🏗️ Architecture

### Project Structure

```
bench/
├── configs/              # Configuration files
│   ├── dataset.yaml      # Benchmark datasets and splits
│   ├── engines.yaml      # Fold/dock engine configurations
│   ├── constraints.yaml  # Epitope constraint testing levels
│   └── scoring.yaml      # Composite scoring model weights
├── data/                 # Benchmark datasets
│   ├── raw/              # Raw PDB/mmCIF files
│   ├── processed/        # Processed structures with metadata
│   └── sifts/            # SIFTS mapping files
├── runs/                 # Evaluation results
│   └── run_YYYYMMDD_HHMMSS/
│       ├── metrics/      # Evaluation results
│       ├── plots/        # Visualization outputs
│       └── logs/         # Detailed execution logs
├── src/                  # Source code
│   ├── io/               # I/O operations
│   ├── metrics/          # Evaluation metrics
│   ├── cli/              # Command-line interface
│   └── integration/      # MI platform integration
├── tests/                # Unit tests
├── examples/             # Usage examples
├── pyproject.toml        # Poetry configuration
├── Makefile              # Build automation
└── README.md             # This file
```

### Core Components

1. **I/O Module** (`src/io/`):
   - `datasets.py`: Dataset loading and metadata generation
   - `sifts.py`: UniProt ↔ PDB residue mapping

2. **Metrics Module** (`src/metrics/`):
   - `pose.py`: DockQ, iRMSD, Fnat, BSA, epitope adherence

3. **CLI Module** (`src/cli/`):
   - `main.py`: Typer-based command-line interface

4. **Integration Module** (`src/integration/`):
   - `mi_platform.py`: MI platform integration

---

## 📈 Evaluation Metrics

### Pose Quality Metrics

- **DockQ**: Overall pose quality (0-1, higher better)
- **iRMSD**: Interface RMSD (Å, lower better)
- **Fnat**: Fraction of native contacts (0-1, higher better)
- **BSA**: Buried surface area (Å²)

### Epitope-Specific Metrics

- **Epitope Adherence**: % contacts within epitope region (your advantage!)
- **Epitope Coverage**: % epitope residues contacted
- **Epitope Precision**: Specificity of epitope targeting

### Composite Scoring

Weighted combination of:
- **Affinity** (40%): HADDOCK score, BSA, desolvation
- **Specificity** (25%): Epitope coverage
- **Stability** (25%): ESMFold confidence (pLDDT)
- **Developability** (25%): QC metrics

---

## ⚙️ Configuration

### Dataset Configuration (`configs/dataset.yaml`)

```yaml
datasets:
  ab-bench:
    description: "Antibody-antigen complexes from Ab-Bench"
    complexes:
      - pdb_id: "1FBI"
        chain: "H"
        epitope_residues: [100, 101, 102, 103, 104]
        split: "train"
      - pdb_id: "1JRH"
        chain: "H"
        epitope_residues: [50, 51, 52, 53, 54]
        split: "test"
```

### Engine Configuration (`configs/engines.yaml`)

```yaml
engines:
  folding:
    esmfold:
      api_url: "https://api.esmatlas.com/foldSequence/v1/pdb/"
      timeout: 300
  docking:
    haddock3:
      timeout: 3600
      parallel_workers: null
    lightdock:
      timeout: 1800
```

### Constraint Configuration (`configs/constraints.yaml`)

```yaml
constraints:
  epitope_levels:
    - name: "strict"
      coverage_threshold: 0.8
      precision_threshold: 0.9
    - name: "moderate"
      coverage_threshold: 0.6
      precision_threshold: 0.7
    - name: "loose"
      coverage_threshold: 0.3
      precision_threshold: 0.5
```

---

## 🔄 Workflow

### Evaluation Pipeline

1. **Dataset Processing**: Fetch PDBs, generate metadata, SIFTS mapping
2. **Constraint Testing**: Multiple epitope constraint levels
3. **Engine Evaluation**: HADDOCK3, ESMFold, LightDock comparison
4. **Metrics Calculation**: DockQ, iRMSD, Fnat, BSA, epitope adherence
5. **Competitive Analysis**: Chai-2 comparable evaluation
6. **Visualization**: Performance plots and comparative analysis

### Make Targets

```bash
# Setup and installation
make setup          # Install dependencies and setup environment
make test           # Run unit tests
make lint           # Run code linting

# Data management
make fetch-data     # Download benchmark datasets
make process-data   # Process raw data with metadata

# Evaluation
make quick-bench    # Run quick benchmark (5 complexes)
make eval           # Run full evaluation pipeline
make viz            # Generate visualizations

# Cleanup
make clean          # Clean temporary files
make clean-all      # Clean all generated files
```

---

## 📊 Performance

### Runtime Estimates

**Quick Benchmark** (5 complexes):
- ~30 minutes total
- Recommended for validation

**Full Benchmark** (all complexes):
- ~2-3 hours total
- Recommended for publication

### Resource Requirements

- **Memory**: ~4GB per parallel job
- **CPU**: Auto-scales to available cores
- **Storage**: ~1GB for datasets, ~500MB per run

---

## 🧪 Testing

### Unit Tests

```bash
# Run all tests
make test

# Run specific test modules
python -m pytest tests/test_sifts.py -v
python -m pytest tests/test_metrics.py -v
```

### Integration Tests

```bash
# Test CLI functionality
mi-bench --help
mi-bench score --help
mi-bench dock --help

# Test with sample data
mi-bench score tests/data/pose.pdb tests/data/reference.pdb
```

---

## 📚 Usage Examples

### Basic Evaluation

```python
from bench.src.io.datasets import load_dataset
from bench.src.metrics.pose import calculate_dockq

# Load benchmark dataset
dataset = load_dataset("configs/dataset.yaml")

# Calculate metrics for a pose
dockq_score = calculate_dockq("pose.pdb", "reference.pdb")
print(f"DockQ score: {dockq_score}")
```

### Custom Evaluation

```python
from bench.src.integration.mi_platform import run_mi_evaluation

# Run MI platform evaluation
results = run_mi_evaluation(
    target="HER2",
    num_candidates=10,
    config="configs/dataset.yaml"
)

# Analyze results
print(f"Generated {len(results)} candidates")
print(f"Average DockQ: {results['avg_dockq']:.3f}")
```

---

## 🔧 Troubleshooting

### Common Issues

**"SIFTS mapping failed"**
```bash
# Check SIFTS files are downloaded
ls data/sifts/
# Re-download if needed
make fetch-data
```

**"Docking timeout"**
```bash
# Increase timeout in config
# Edit configs/engines.yaml
docking:
  haddock3:
    timeout: 7200  # 2 hours
```

**"Memory error"**
```bash
# Reduce parallel workers
# Edit configs/engines.yaml
docking:
  haddock3:
    parallel_workers: 2
```

### Debug Mode

```bash
# Verbose logging
mi-bench eval --config configs/dataset.yaml --verbose

# Check detailed logs
tail -f runs/latest/logs/evaluation.log
```

---

## 🤝 Contributing

We welcome contributions! Please see our contributing guidelines.

### Development Setup

```bash
# Clone repository
git clone https://github.com/Molecular-Intellect/MI_end_to_end_v1.git
cd MI_end_to_end_v1/bench

# Setup development environment
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt

# Install in development mode
pip install -e .

# Run tests
make test
```

---

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.

---

## 🙏 Acknowledgments

- **Chai Discovery** - Competitive benchmarking inspiration
- **Ab-Bench** - Benchmark dataset
- **SIFTS** - UniProt-PDB mapping
- **HADDOCK** - Molecular docking platform
- **ESMFold** - Structure prediction

---

**Version**: 1.0.0  
**Last Updated**: December 2024  
**Framework**: MI-V1 Benchmarking Framework
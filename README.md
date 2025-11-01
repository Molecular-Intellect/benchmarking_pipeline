# MI-V1 Antibody Design Platform + Benchmarking Framework

**A comprehensive computational pipeline for designing therapeutic VHH nanobodies with epitope-constrained molecular docking, plus a rigorous benchmarking framework for competitive evaluation.**

---

## 🎯 Overview

MI-V1 combines cutting-edge machine learning and structural biology to design single-domain antibodies (VHHs) targeting specific protein epitopes. The platform includes both the core design pipeline and a comprehensive benchmarking framework for competitive evaluation against state-of-the-art methods like Chai Discovery's Chai-2.

### Core Platform Features
- **IgLM**: ML-based CDR3 generation with quality control
- **ESMFold**: 3D structure prediction with confidence scoring  
- **HADDOCK3**: Epitope-constrained protein-protein docking
- **ANARCI**: Antibody numbering for proper CDR identification
- **GPT-5**: Natural language input processing

### Benchmarking Framework Features
- **SIFTS Integration**: UniProt ↔ PDB residue mapping
- **Comprehensive Metrics**: DockQ, iRMSD, Fnat, BSA, epitope adherence
- **Chai-2 Comparable Evaluation**: Standardized benchmarking against industry leaders
- **Epitope Precision Focus**: Unique competitive advantage
- **Open Source & Transparent**: Fully reproducible results

---

## 🚀 Quick Start

### Core Platform Usage

```bash
# Design 2 VHHs targeting CD19
python run_pipeline_enhanced.py "Design 2 antibodies targeting CD19"

# Test mode (faster, minimal sampling)
python run_pipeline_enhanced.py "Design 2 antibodies targeting HER2" --test

# Verbose output with detailed progress
python run_pipeline_enhanced.py "Design 5 VHH candidates for PD-1" --verbose
```

### Benchmarking Framework Usage

```bash
# Setup benchmarking environment
cd bench/
python setup.py

# Run quick benchmark
make quick-bench

# Run full evaluation pipeline
make eval

# Generate visualizations
make viz
```

---

## 📦 Installation

### Prerequisites

**Required:**
- Python 3.11+
- Miniconda or Anaconda (for ANARCI installation)
- Homebrew (macOS only - for installing GCC)
- 8GB RAM minimum
- Internet connection (ESMFold API, RCSB PDB)

### Core Platform Installation

**1. Install Miniconda (if not already installed):**

**For macOS:**
```bash
# For Apple Silicon (M1/M2/M3):
curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh
bash Miniconda3-latest-MacOSX-arm64.sh

# For Intel Mac:
curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh
bash Miniconda3-latest-MacOSX-x86_64.sh
```

**2. Install ANARCI (antibody numbering):**
```bash
conda install -c bioconda anarci hmmer
```

**3. Install Python dependencies:**
```bash
git clone <repository-url>
cd benchmarking_pipeline

# Create and activate virtual environment
python3 -m venv venv
source venv/bin/activate  # Windows: venv\Scripts\activate

# Install requirements
pip install -r requirements.txt

# Install IgLM for VHH generation
pip install git+https://github.com/Graylab/IgLM.git
```

**4. Install HADDOCK3 (for docking):**

**For macOS ARM (Apple Silicon):**
```bash
chmod +x install_haddock3_macos_arm.sh
./install_haddock3_macos_arm.sh
```

**For Linux:**
```bash
# See HADDOCK3 documentation: https://www.bonvinlab.org/software/haddock3/
```

**5. Configure API Keys:**
```bash
# Copy example environment file
cp .env.example .env

# Edit .env and add your OpenAI API key:
# OPENAI_API_KEY=your_key_here
```

---

## 📁 Project Structure

```
benchmarking_pipeline/
├── modules/              # Core pipeline modules
│   ├── antibody_designer.py      # IgLM-based VHH generation
│   ├── structure_predictor.py    # ESMFold integration
│   ├── molecular_docker.py        # HADDOCK3 docking
│   ├── candidate_scorer.py        # Scoring and ranking
│   ├── target_resolver.py         # Target/epitope resolution
│   └── ...
├── bench/               # Benchmarking framework
│   ├── src/             # Core benchmarking code
│   │   ├── io/          # Dataset loading, SIFTS mapping
│   │   ├── metrics/     # Evaluation metrics (DockQ, iRMSD, etc.)
│   │   ├── cli/         # Command-line interface
│   │   └── integration/ # MI platform integration
│   ├── configs/         # Benchmark configurations
│   ├── tests/           # Unit tests
│   └── examples/        # Example scripts
├── data/                # Target databases, templates
├── run_pipeline_enhanced.py  # Main pipeline entry point
├── config.yaml          # Configuration file
└── requirements.txt     # Python dependencies
```

---

## 🔬 Scientific Workflow

### 1. Input Processing
- Natural language request → Structured design specification (GPT-5)
- Target validation and epitope resolution (UniProt/PDB lookup)

### 2. Structure & Epitopes
- PDB structure download (RCSB)
- Epitope mapping and 3D coordinate extraction

### 3. VHH Generation
- Template-based framework design
- IgLM-generated CDR3 sequences with perplexity filtering
- ANARCI numbering for accurate CDR boundary identification

### 4. Structure Modeling
- ESMFold 3D structure prediction
- Confidence scoring and quality control

### 5. Docking
- Epitope-constrained HADDOCK3 docking
- Parallel execution for efficiency
- Epitope coverage analysis

### 6. Scoring & Export
- Composite scoring (docking, structure, sequence)
- Clustering by CDR3 similarity
- Design card generation (per candidate)
- Run summary JSON export

---

## 📊 Benchmarking Framework

The benchmarking framework enables rigorous evaluation against industry standards:

### Features
- **Standardized Datasets**: Pre-configured test cases with known epitopes
- **Metrics**: DockQ, iRMSD, Fnat, BSA, epitope adherence
- **Comparable Evaluation**: Same metrics as Chai Discovery publications
- **Reproducibility**: Full configuration management and result tracking

### Usage

```bash
cd bench/

# Setup environment
python setup.py

# Fetch benchmark datasets
make fetch-data

# Run evaluation
make eval

# Generate comparison reports
make viz
```

See `bench/README.md` for detailed benchmarking documentation.

---

## 📈 Performance Metrics

### Computational Performance
- **VHH Generation**: ~1-2 seconds per candidate (IgLM)
- **Structure Folding**: ~2-5 seconds per sequence (ESMFold API)
- **Docking**: ~30-60 minutes per VHH-antigen pair (HADDOCK3)
- **Total Pipeline**: ~2-3 hours for 10 candidates (sequential docking)

### Quality Metrics
- **Epitope Coverage**: Target ≥80% epitope residue contact
- **Docking Scores**: HADDOCK score typically -50 to -150 (lower is better)
- **Structure Confidence**: ESMFold pLDDT >70 for high confidence
- **Sequence Quality**: IgLM perplexity <3.0 for high-quality sequences

---

## 🔧 Configuration

### Key Configuration Options (`config.yaml`)

```yaml
# VHH Generation
vhh_generation:
  num_candidates: 50
  cdr3_min_length: 12
  cdr3_max_length: 20
  perplexity_threshold: 3.0

# Docking
docking:
  min_epitope_coverage: 0.8
  parallel_workers: 1  # Set to CPU count - 1 for parallel docking
  haddock3_timeout: 7200

# Scoring
scoring:
  max_output_candidates: 24
  clustering_similarity_threshold: 0.8
```

---

## 🐛 Troubleshooting

### Common Issues

**1. HADDOCK3 not found:**
```bash
# Check installation
which haddock3

# macOS ARM: Use provided install script
./install_haddock3_macos_arm.sh
```

**2. ANARCI not found:**
```bash
# Install via conda
conda install -c bioconda anarci hmmer

# Verify installation
ANARCI --version
```

**3. IgLM import errors:**
```bash
# Reinstall IgLM
pip install --force-reinstall git+https://github.com/Graylab/IgLM.git
```

**4. ESMFold API timeout:**
- Check internet connection
- Increase timeout in `config.yaml`: `esmfold.timeout: 300`

---

## 📚 Output Structure

### Design Card (per candidate)
- Sequence information (full sequence, CDRs)
- Structure metrics (pLDDT, confidence)
- Docking results (HADDOCK score, BSA, epitope coverage)
- Composite scores and ranking

### Run Summary (per execution)
- Configuration snapshot
- Top candidate summary
- Pipeline statistics
- Quality metrics

---

## 🧪 Testing

```bash
# Run diagnostic tests
python diagnostic_test.py

# Run unit tests
cd bench/
pytest tests/

# Run integration test
python run_pipeline_enhanced.py "Design 1 antibody targeting HER2" --test
```

---

## 📖 Scientific References

- **ANARCI**: Dunbar et al. Bioinformatics 32(2):298 (2016)
- **HADDOCK3**: van Zundert et al. J Mol Biol 428:720 (2016)
- **ESMFold**: Lin et al. Science 378:1124 (2022)
- **IgLM**: Shuai et al. Cell Systems 14:779 (2023)
- **DockQ**: Basu & Wallner. Bioinformatics 32:2861 (2016)

---

## 🤝 Contributing

This is a research platform. For contributions, please:
1. Fork the repository
2. Create a feature branch
3. Submit a pull request with detailed description

---

## 📝 License

[Specify your license here]

---

## 🙏 Acknowledgments

- Bonvin Lab (HADDOCK3)
- Gray Lab (IgLM)
- Meta AI Research (ESMFold)
- ANARCI developers
- OpenAI (GPT-5)

---

## 📧 Contact

[Your contact information]

---

**Last Updated**: October 2025

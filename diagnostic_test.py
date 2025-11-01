#!/usr/bin/env python3
"""
Comprehensive Diagnostic Test for MI-V1 Pipeline Issues
This script identifies and isolates issues in the antibody design pipeline
"""

import os
import sys
import json
import subprocess
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Tuple
import logging
from Bio import PDB
import numpy as np

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

class PipelineDiagnostics:
    """Comprehensive diagnostics for the MI-V1 pipeline"""

    def __init__(self, work_dir: Path = Path("working")):
        self.work_dir = work_dir
        self.issues = []
        self.test_results = {}

    def run_all_tests(self):
        """Run all diagnostic tests"""
        print("\n" + "="*80)
        print("MI-V1 PIPELINE COMPREHENSIVE DIAGNOSTICS")
        print("="*80 + "\n")

        # Test 1: HADDOCK3 Installation and Version
        self.test_haddock3_installation()

        # Test 2: Directory Structure Analysis
        self.test_directory_structure()

        # Test 3: HADDOCK3 Execution Analysis
        self.test_haddock3_execution()

        # Test 4: Epitope Coverage Analysis
        self.test_epitope_coverage()

        # Test 5: Scoring System Analysis
        self.test_scoring_system()

        # Test 6: Path Resolution Analysis
        self.test_path_resolution()

        # Test 7: CAPRI Metrics Analysis
        self.test_capri_metrics()

        # Test 8: Restraint File Analysis
        self.test_restraint_files()

        # Generate Report
        self.generate_report()

    def test_haddock3_installation(self):
        """Test HADDOCK3 installation and configuration"""
        print("\n[TEST 1] HADDOCK3 Installation Check")
        print("-" * 40)

        try:
            # Check if HADDOCK3 is installed
            result = subprocess.run(['which', 'haddock3'], capture_output=True, text=True)
            if result.returncode == 0:
                haddock_path = result.stdout.strip()
                print(f"✓ HADDOCK3 found at: {haddock_path}")

                # Get version
                version_result = subprocess.run(['haddock3', '--version'], capture_output=True, text=True)
                if version_result.returncode == 0:
                    print(f"✓ Version: {version_result.stdout.strip()}")
                else:
                    print(f"✗ Could not determine version")
                    self.issues.append("HADDOCK3 version check failed")
            else:
                print("✗ HADDOCK3 not found in PATH")
                self.issues.append("HADDOCK3 not installed or not in PATH")

        except Exception as e:
            print(f"✗ Error checking HADDOCK3: {e}")
            self.issues.append(f"HADDOCK3 check error: {e}")

    def test_directory_structure(self):
        """Analyze working directory structure"""
        print("\n[TEST 2] Directory Structure Analysis")
        print("-" * 40)

        dirs_to_check = ['dock', 'antigen', 'folds', 'output']
        for dir_name in dirs_to_check:
            dir_path = self.work_dir / dir_name
            if dir_path.exists():
                file_count = len(list(dir_path.glob('*')))
                print(f"✓ {dir_name}/: {file_count} files")
            else:
                print(f"✗ {dir_name}/: Missing")
                self.issues.append(f"Missing directory: {dir_name}")

    def test_haddock3_execution(self):
        """Analyze HADDOCK3 execution results"""
        print("\n[TEST 3] HADDOCK3 Execution Analysis")
        print("-" * 40)

        dock_dir = self.work_dir / "dock"
        if not dock_dir.exists():
            print("✗ No dock directory found")
            return

        # Find all HADDOCK3 runs
        haddock_dirs = list(dock_dir.glob("VHH_*_haddock3_*"))
        print(f"Found {len(haddock_dirs)} HADDOCK3 run directories")

        for haddock_dir in haddock_dirs[:5]:  # Check first 5
            vhh_id = haddock_dir.name.split('_')[1]
            print(f"\n  Analyzing {vhh_id}:")

            # Check for run directory
            run_dirs = list(haddock_dir.glob("run*"))
            if run_dirs:
                run_dir = run_dirs[0]
                print(f"    ✓ Run directory: {run_dir.name}")

                # Check stages
                stages = ['topoaa', 'rigidbody', 'flexref', 'emref', 'caprieval']
                completed_stages = []
                for stage in stages:
                    stage_dirs = list(run_dir.glob(f"*_{stage}"))
                    if stage_dirs:
                        completed_stages.append(stage)

                print(f"    ✓ Completed stages: {', '.join(completed_stages)}")

                # Check for results
                capri_files = list(run_dir.glob("*/capri_ss.tsv"))
                if capri_files:
                    print(f"    ✓ CAPRI results found")
                else:
                    print(f"    ✗ No CAPRI results")
                    self.issues.append(f"{vhh_id}: Missing CAPRI results")

            else:
                print(f"    ✗ No run directory found")
                self.issues.append(f"{vhh_id}: Missing run directory")

    def test_epitope_coverage(self):
        """Analyze epitope coverage for docked complexes"""
        print("\n[TEST 4] Epitope Coverage Analysis")
        print("-" * 40)

        # Known epitope residues for CD19
        epitope_residues = [60, 61, 62, 80, 81, 82, 100, 101, 102, 120, 121, 122]
        print(f"Expected epitope residues: {epitope_residues}")

        complex_files = list((self.work_dir / "dock").glob("VHH_*_complex.pdb"))
        print(f"Found {len(complex_files)} complex structures")

        parser = PDB.PDBParser(QUIET=True)
        coverage_stats = []

        for complex_file in complex_files[:5]:  # Analyze first 5
            vhh_id = complex_file.name.split('_')[1]

            try:
                structure = parser.get_structure('complex', str(complex_file))

                contacted = set()
                contact_distance = 5.0

                for model in structure:
                    if 'C' not in model or 'B' not in model:
                        print(f"\n  {vhh_id}: ✗ Missing chains")
                        self.issues.append(f"{vhh_id}: Missing chain B or C in complex")
                        continue

                    chain_c = model['C']
                    chain_b = model['B']

                    for res_c in chain_c:
                        res_id = res_c.get_id()[1]
                        if res_id not in epitope_residues:
                            continue

                        for atom_c in res_c:
                            if atom_c.element == 'H':
                                continue
                            for res_b in chain_b:
                                for atom_b in res_b:
                                    if atom_b.element == 'H':
                                        continue
                                    dist = np.linalg.norm(atom_c.coord - atom_b.coord)
                                    if dist <= contact_distance:
                                        contacted.add(res_id)
                                        break
                                if res_id in contacted:
                                    break
                            if res_id in contacted:
                                break

                coverage = len(contacted) / len(epitope_residues)
                coverage_stats.append(coverage)

                status = "✓" if coverage > 0.25 else "✗"
                print(f"\n  {vhh_id}: {status} Coverage: {coverage:.1%} ({len(contacted)}/{len(epitope_residues)})")
                print(f"    Contacted: {sorted(contacted)}")

                if coverage < 0.25:
                    self.issues.append(f"{vhh_id}: Poor epitope coverage ({coverage:.1%})")

            except Exception as e:
                print(f"\n  {vhh_id}: ✗ Error: {e}")
                self.issues.append(f"{vhh_id}: Complex analysis error: {e}")

        if coverage_stats:
            print(f"\n  Average coverage: {np.mean(coverage_stats):.1%}")
            print(f"  Max coverage: {np.max(coverage_stats):.1%}")
            print(f"  Min coverage: {np.min(coverage_stats):.1%}")

    def test_scoring_system(self):
        """Analyze scoring system behavior"""
        print("\n[TEST 5] Scoring System Analysis")
        print("-" * 40)

        # Look for output directories
        output_dirs = list((self.work_dir / "output").glob("run_*"))
        if not output_dirs:
            print("✗ No output directories found")
            return

        latest_output = sorted(output_dirs)[-1]
        results_file = latest_output / "results.json"

        if results_file.exists():
            with open(results_file, 'r') as f:
                results = json.load(f)

            print(f"✓ Results from: {latest_output.name}")
            print(f"  Candidates: {len(results.get('candidates', []))}")

            for i, candidate in enumerate(results.get('candidates', [])[:3]):
                scores = candidate.get('scores', {})
                print(f"\n  Candidate {i+1}:")
                print(f"    HADDOCK Score: {scores.get('haddock_score', 'N/A')}")
                print(f"    Epitope Coverage: {scores.get('epitope_coverage', 'N/A')}")
                print(f"    Composite Score: {scores.get('composite', 'N/A')}")

                # Check for suspicious scores
                if scores.get('epitope_coverage', 0) < 0.1 and scores.get('composite', 0) > 0.5:
                    self.issues.append(f"Candidate {i+1}: High composite score despite low epitope coverage")
        else:
            print("✗ No results.json found")
            self.issues.append("Missing results.json in latest output")

    def test_path_resolution(self):
        """Test path resolution in molecular_docker.py"""
        print("\n[TEST 6] Path Resolution Analysis")
        print("-" * 40)

        # Check if molecular_docker.py correctly finds run directories
        from modules.molecular_docker import run_haddock3_workflow

        dock_dir = self.work_dir / "dock"
        test_dirs = list(dock_dir.glob("VHH_*_haddock3_*"))[:2]

        for test_dir in test_dirs:
            config_file = test_dir / "haddock3_config.yaml"
            if config_file.exists():
                print(f"\n  Testing: {test_dir.name}")

                # Check what run_dir name is in config
                with open(config_file, 'r') as f:
                    config_content = f.read()
                    run_name = None
                    for line in config_content.split('\n'):
                        if line.startswith('run_dir'):
                            run_name = line.split('=')[1].strip().strip('"')
                            print(f"    Config run_dir: {run_name}")
                            break

                # Check if that directory exists
                expected_run_dir = test_dir / run_name if run_name else None
                if expected_run_dir and expected_run_dir.exists():
                    print(f"    ✓ Run directory exists: {expected_run_dir.name}")
                else:
                    print(f"    ✗ Run directory missing")
                    self.issues.append(f"Path resolution issue in {test_dir.name}")

                    # Check what actually exists
                    actual_runs = list(test_dir.glob("run*"))
                    if actual_runs:
                        print(f"    Found instead: {[r.name for r in actual_runs]}")

    def test_capri_metrics(self):
        """Analyze CAPRI evaluation metrics"""
        print("\n[TEST 7] CAPRI Metrics Analysis")
        print("-" * 40)

        dock_dir = self.work_dir / "dock"
        capri_files = list(dock_dir.glob("*/run*/*/capri_ss.tsv"))

        print(f"Found {len(capri_files)} CAPRI result files")

        nan_metrics = {'irmsd': 0, 'fnat': 0, 'lrmsd': 0, 'dockq': 0}

        for capri_file in capri_files[:5]:
            vhh_dir = capri_file.parent.parent.parent.name

            with open(capri_file, 'r') as f:
                lines = f.readlines()
                if len(lines) > 1:
                    header = lines[0].strip().split('\t')
                    data = lines[1].strip().split('\t')

                    # Check for NaN values
                    for metric in nan_metrics.keys():
                        if metric in header:
                            idx = header.index(metric)
                            if idx < len(data) and data[idx] == 'nan':
                                nan_metrics[metric] += 1

        print("\n  NaN occurrences in metrics:")
        for metric, count in nan_metrics.items():
            status = "✗" if count > 0 else "✓"
            print(f"    {status} {metric}: {count}/{min(5, len(capri_files))}")

        if any(count > 0 for count in nan_metrics.values()):
            self.issues.append("CAPRI metrics contain NaN values - likely missing reference structure")

    def test_restraint_files(self):
        """Analyze restraint files for proper epitope targeting"""
        print("\n[TEST 8] Restraint Files Analysis")
        print("-" * 40)

        restraint_files = list((self.work_dir / "dock").glob("*/epitope_restraints.tbl"))
        print(f"Found {len(restraint_files)} restraint files")

        for restraint_file in restraint_files[:3]:
            vhh_dir = restraint_file.parent.name
            print(f"\n  {vhh_dir}:")

            with open(restraint_file, 'r') as f:
                content = f.read()

            # Count CDR residues
            cdr_residues = content.count('segid B and resid')
            epitope_residues = content.count('segid C and resid')

            print(f"    CDR residues defined: {cdr_residues}")
            print(f"    Epitope residues defined: {epitope_residues}")

            if cdr_residues < 10:
                self.issues.append(f"{vhh_dir}: Too few CDR residues in restraints ({cdr_residues})")
            if epitope_residues != 12:
                self.issues.append(f"{vhh_dir}: Incorrect epitope residue count ({epitope_residues})")

    def generate_report(self):
        """Generate comprehensive diagnostic report"""
        print("\n" + "="*80)
        print("DIAGNOSTIC REPORT SUMMARY")
        print("="*80)

        if not self.issues:
            print("\n✓ No critical issues detected!")
        else:
            print(f"\n⚠ Found {len(self.issues)} issues:\n")

            # Group issues by category
            categories = {
                'HADDOCK3': [],
                'Path': [],
                'Coverage': [],
                'Scoring': [],
                'CAPRI': [],
                'Restraints': [],
                'Other': []
            }

            for issue in self.issues:
                categorized = False
                for category in categories.keys():
                    if category.lower() in issue.lower():
                        categories[category].append(issue)
                        categorized = True
                        break
                if not categorized:
                    categories['Other'].append(issue)

            for category, issues in categories.items():
                if issues:
                    print(f"\n{category} Issues:")
                    for issue in issues:
                        print(f"  • {issue}")

        # Recommendations
        print("\n" + "="*80)
        print("RECOMMENDATIONS")
        print("="*80)

        recommendations = []

        if any('coverage' in issue.lower() for issue in self.issues):
            recommendations.append(
                "1. Poor epitope coverage detected:\n"
                "   - Review epitope restraint generation in create_epitope_restraints()\n"
                "   - Consider increasing restraint weight or using tighter distance cutoffs\n"
                "   - Verify CDR residue numbering matches IMGT scheme"
            )

        if any('nan' in issue.lower() or 'capri' in issue.lower() for issue in self.issues):
            recommendations.append(
                "2. CAPRI metrics returning NaN:\n"
                "   - This typically means no reference structure is provided\n"
                "   - For ab initio docking, this is expected behavior\n"
                "   - Consider using alternative metrics (BSA, desolv, total energy)"
            )

        if any('path' in issue.lower() for issue in self.issues):
            recommendations.append(
                "3. Path resolution issues:\n"
                "   - Check run_haddock3_workflow() for correct run_dir parsing\n"
                "   - Ensure config file run_dir matches actual directory created\n"
                "   - Consider using more robust directory discovery"
            )

        if any('haddock3' in issue.lower() and 'not installed' in issue.lower() for issue in self.issues):
            recommendations.append(
                "4. HADDOCK3 installation:\n"
                "   - Ensure HADDOCK3 is properly installed\n"
                "   - Check that 'haddock3' command is in PATH\n"
                "   - Verify CNS is configured correctly"
            )

        for rec in recommendations:
            print(f"\n{rec}")

        # Save report to file
        report_file = Path(f"diagnostic_report_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt")
        with open(report_file, 'w') as f:
            f.write("MI-V1 PIPELINE DIAGNOSTIC REPORT\n")
            f.write(f"Generated: {datetime.now()}\n")
            f.write("="*80 + "\n\n")

            f.write("ISSUES FOUND:\n")
            for issue in self.issues:
                f.write(f"  • {issue}\n")

            f.write("\n\nRECOMMENDATIONS:\n")
            for rec in recommendations:
                f.write(f"\n{rec}\n")

        print(f"\n\n✓ Report saved to: {report_file}")

if __name__ == "__main__":
    diagnostics = PipelineDiagnostics()
    diagnostics.run_all_tests()
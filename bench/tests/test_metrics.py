"""
Tests for pose evaluation metrics.
"""

import pytest
import tempfile
from pathlib import Path
import numpy as np

from bench.src.metrics.pose import (
    calculate_irmsd,
    calculate_fnat,
    calculate_bsa,
    calculate_epitope_adherence,
    calculate_dockq,
    evaluate_pose
)


class TestPoseMetrics:
    """Test pose evaluation metrics."""
    
    def create_test_pdb(self, content: str) -> Path:
        """Create a temporary PDB file with given content."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as f:
            f.write(content)
            return Path(f.name)
    
    def test_calculate_irmsd_identical_structures(self):
        """Test iRMSD calculation with identical structures."""
        pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA A   2      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        ref_pdb = self.create_test_pdb(pdb_content)
        model_pdb = self.create_test_pdb(pdb_content)
        
        try:
            irmsd = calculate_irmsd(ref_pdb, model_pdb, [1, 2], "A")
            assert irmsd == 0.0  # Identical structures should have iRMSD = 0
            
        finally:
            ref_pdb.unlink()
            model_pdb.unlink()
    
    def test_calculate_irmsd_different_structures(self):
        """Test iRMSD calculation with different structures."""
        ref_content = '''HEADER    REFERENCE STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA A   2      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        model_content = '''HEADER    MODEL STRUCTURE
ATOM      1  CA  ALA A   1      25.000  25.000  25.000  1.00 20.00           C
ATOM      2  CA  ALA A   2      26.000  26.000  26.000  1.00 20.00           C
END
'''
        
        ref_pdb = self.create_test_pdb(ref_content)
        model_pdb = self.create_test_pdb(model_content)
        
        try:
            irmsd = calculate_irmsd(ref_pdb, model_pdb, [1, 2], "A")
            assert irmsd > 0.0  # Different structures should have iRMSD > 0
            assert irmsd < 10.0  # But not too large for this simple case
            
        finally:
            ref_pdb.unlink()
            model_pdb.unlink()
    
    def test_calculate_fnat_identical_structures(self):
        """Test Fnat calculation with identical structures."""
        pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        ref_pdb = self.create_test_pdb(pdb_content)
        model_pdb = self.create_test_pdb(pdb_content)
        
        try:
            fnat = calculate_fnat(ref_pdb, model_pdb, "A", "B")
            assert fnat == 1.0  # Identical structures should have Fnat = 1
            
        finally:
            ref_pdb.unlink()
            model_pdb.unlink()
    
    def test_calculate_bsa(self):
        """Test BSA calculation."""
        pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        pdb_path = self.create_test_pdb(pdb_content)
        
        try:
            bsa = calculate_bsa(pdb_path, "A", "B")
            assert bsa >= 0.0  # BSA should be non-negative
            
        finally:
            pdb_path.unlink()
    
    def test_calculate_epitope_adherence(self):
        """Test epitope adherence calculation."""
        pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA A   2      21.000  21.000  21.000  1.00 20.00           C
ATOM      3  CA  ALA B   1      22.000  22.000  22.000  1.00 20.00           C
ATOM      4  CA  ALA B   2      23.000  23.000  23.000  1.00 20.00           C
END
'''
        
        pdb_path = self.create_test_pdb(pdb_content)
        
        try:
            metrics = calculate_epitope_adherence(
                pdb_path, [1, 2], "A", "B", distance_cutoff=5.0
            )
            
            assert 'adherence_fraction' in metrics
            assert 'epitope_coverage' in metrics
            assert 'min_distance_to_epitope' in metrics
            assert 'total_contacts' in metrics
            assert 'epitope_contacts' in metrics
            
            # All metrics should be non-negative
            for key, value in metrics.items():
                if key != 'min_distance_to_epitope':
                    assert value >= 0.0
                else:
                    assert value >= 0.0 or value == float('inf')
            
        finally:
            pdb_path.unlink()
    
    def test_calculate_dockq(self):
        """Test DockQ calculation."""
        ref_content = '''HEADER    REFERENCE STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        model_content = '''HEADER    MODEL STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        ref_pdb = self.create_test_pdb(ref_content)
        model_pdb = self.create_test_pdb(model_content)
        
        try:
            dockq = calculate_dockq(ref_pdb, model_pdb, "A", "B")
            assert 0.0 <= dockq <= 1.0  # DockQ should be between 0 and 1
            
        finally:
            ref_pdb.unlink()
            model_pdb.unlink()
    
    def test_evaluate_pose(self):
        """Test comprehensive pose evaluation."""
        ref_content = '''HEADER    REFERENCE STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        model_content = '''HEADER    MODEL STRUCTURE
ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00 20.00           C
ATOM      2  CA  ALA B   1      21.000  21.000  21.000  1.00 20.00           C
END
'''
        
        ref_pdb = self.create_test_pdb(ref_content)
        model_pdb = self.create_test_pdb(model_content)
        
        try:
            metrics = evaluate_pose(
                ref_pdb, model_pdb, "A", "B", [1], [1]
            )
            
            # Check that all expected metrics are present
            expected_metrics = [
                'dockq', 'irmsd', 'fnat', 'bsa', 'epitope_adherence',
                'epitope_coverage', 'min_distance_to_epitope',
                'total_contacts', 'epitope_contacts'
            ]
            
            for metric in expected_metrics:
                assert metric in metrics
                assert isinstance(metrics[metric], (int, float))
            
        finally:
            ref_pdb.unlink()
            model_pdb.unlink()
    
    def test_evaluate_pose_error_handling(self):
        """Test pose evaluation error handling."""
        # Test with non-existent files
        ref_pdb = Path("nonexistent_ref.pdb")
        model_pdb = Path("nonexistent_model.pdb")
        
        metrics = evaluate_pose(
            ref_pdb, model_pdb, "A", "B", [1], [1]
        )
        
        # Should return default values on error
        assert metrics['dockq'] == 0.0
        assert metrics['irmsd'] == float('inf')
        assert metrics['fnat'] == 0.0

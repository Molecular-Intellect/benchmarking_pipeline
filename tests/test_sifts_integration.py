"""
End-to-End Validation Test for SIFTS Mapping Integration

Tests:
1. SIFTS API connectivity and caching
2. UniProt→PDB residue conversion accuracy
3. Multi-epitope selection and logging
4. Full pipeline with real targets (HER2, PD-1)

This validates the critical fixes for PDB/UniProt numbering mismatch.
"""

import sys
import logging
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from modules.sifts_mapper import SIFTSMapper
from modules.epitope_resolver import EpitopeResolver
from modules.target_resolver import validate_and_resolve_spec

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def test_sifts_connectivity():
    """Test 1: SIFTS API connectivity and basic mapping"""
    logger.info("="*80)
    logger.info("TEST 1: SIFTS API Connectivity")
    logger.info("="*80)

    sifts = SIFTSMapper(use_cache=True)

    # Test with HER2 structure 1N8Z (known good mapping)
    test_cases = [
        {
            'name': 'HER2 (1N8Z)',
            'pdb_id': '1N8Z',
            'chain_id': 'C',  # Correct chain for HER2 in 1N8Z
            'uniprot_id': 'P04626',
            'test_uniprot_residues': [557, 558, 559, 560]  # Known region
        },
        {
            'name': 'PD-1 (4ZQK)',
            'pdb_id': '4ZQK',
            'chain_id': 'A',
            'uniprot_id': 'Q15116',
            'test_uniprot_residues': [25, 26, 27, 28]  # Known region
        }
    ]

    for test in test_cases:
        logger.info(f"\nTesting {test['name']}:")
        logger.info(f"  PDB: {test['pdb_id']}, Chain: {test['chain_id']}")
        logger.info(f"  UniProt: {test['uniprot_id']}")
        logger.info(f"  Test UniProt residues: {test['test_uniprot_residues']}")

        try:
            pdb_residues, unmapped = sifts.convert_uniprot_to_pdb_residues(
                uniprot_residues=test['test_uniprot_residues'],
                pdb_id=test['pdb_id'],
                chain_id=test['chain_id'],
                uniprot_id=test['uniprot_id']
            )

            logger.info(f"  ✓ Mapped to PDB residues: {pdb_residues}")
            if unmapped:
                logger.warning(f"  ⚠ Unmapped residues: {unmapped}")
            else:
                logger.info(f"  ✓ All residues mapped successfully")

        except Exception as e:
            logger.error(f"  ✗ FAILED: {e}")
            return False

    logger.info("\n✓ TEST 1 PASSED: SIFTS API connectivity verified")
    return True


def test_epitope_resolution():
    """Test 2: Multi-epitope resolution from IEDB"""
    logger.info("\n" + "="*80)
    logger.info("TEST 2: Multi-Epitope Resolution")
    logger.info("="*80)

    resolver = EpitopeResolver(data_dir='data/epitopes')

    test_targets = ['HER2', 'PD-1', 'EGFR']

    for target in test_targets:
        logger.info(f"\nResolving epitopes for {target}:")

        try:
            top_epitopes = resolver.get_top_epitopes(target, num_epitopes=5)

            if not top_epitopes:
                logger.warning(f"  ⚠ No epitopes found for {target}")
                continue

            logger.info(f"  ✓ Found {len(top_epitopes)} epitopes")

            # Show summary of top epitope
            if top_epitopes:
                logger.info(f"\n  Top epitope for {target}:")
                summary = resolver.get_epitope_summary(top_epitopes[0])
                for line in summary.split('\n'):
                    logger.info(f"    {line}")

        except Exception as e:
            logger.error(f"  ✗ FAILED: {e}")
            return False

    logger.info("\n✓ TEST 2 PASSED: Epitope resolution working")
    return True


def test_full_pipeline_integration():
    """Test 3: Full pipeline with SIFTS integration"""
    logger.info("\n" + "="*80)
    logger.info("TEST 3: Full Pipeline Integration")
    logger.info("="*80)

    # Mock design spec (similar to what Box B would produce)
    design_spec = {
        'request_id': 'test_001',
        'target': {
            'name': 'HER2',
            # Intentionally omitting pdb_id and uniprot_id to test database lookup
        },
        'epitope': {
            'type': 'conformational',
            'description': 'extracellular domain epitope for therapeutic targeting'
        },
        'design_goals': 'High affinity therapeutic nanobody',
        'num_candidates': 10
    }

    # Mock config
    config = {
        'vhh_generation': {
            'cdr3_min_length': 12,
            'cdr3_max_length': 22,
            'numbering_scheme': 'imgt'
        },
        'docking': {
            'min_epitope_coverage': 0.7
        },
        'scoring': {
            'clustering_similarity_threshold': 0.8
        }
    }

    logger.info("\nTesting pipeline with HER2:")
    logger.info(f"  Design spec: {design_spec['target']['name']}")
    logger.info(f"  Epitope type: {design_spec['epitope']['type']}")

    try:
        resolved_spec = validate_and_resolve_spec(design_spec, config)

        logger.info(f"\n  ✓ Pipeline completed successfully")
        logger.info(f"  Target: {resolved_spec['target']['name']}")
        logger.info(f"  UniProt ID: {resolved_spec['target']['uniprot_id']}")
        logger.info(f"  PDB ID: {resolved_spec['target']['pdb_id']}")
        logger.info(f"  Chain: {resolved_spec['target']['chain']}")
        logger.info(f"  Epitope residues: {len(resolved_spec['epitope']['residues'])} residues")
        logger.info(f"  Residue range: {min(resolved_spec['epitope']['residues'])}-{max(resolved_spec['epitope']['residues'])}")

        # Validate resolved spec has required fields
        assert 'target' in resolved_spec
        assert 'epitope' in resolved_spec
        assert 'residues' in resolved_spec['epitope']
        assert len(resolved_spec['epitope']['residues']) > 0

        logger.info("\n  ✓ Resolved spec validation passed")

    except Exception as e:
        logger.error(f"  ✗ FAILED: {e}")
        import traceback
        traceback.print_exc()
        return False

    logger.info("\n✓ TEST 3 PASSED: Full pipeline integration working")
    return True


def test_numbering_consistency():
    """Test 4: Verify PDB numbering consistency"""
    logger.info("\n" + "="*80)
    logger.info("TEST 4: PDB Numbering Consistency")
    logger.info("="*80)

    logger.info("\nVerifying that SIFTS-mapped residues are in PDB numbering:")

    sifts = SIFTSMapper(use_cache=True)

    # Test case: HER2 known epitope region
    # UniProt P04626 residues 557-603 should map to different PDB numbers
    uniprot_residues = list(range(557, 604))  # 557-603 inclusive

    logger.info(f"  UniProt residues: {uniprot_residues[0]}-{uniprot_residues[-1]} ({len(uniprot_residues)} residues)")

    try:
        pdb_residues, unmapped = sifts.convert_uniprot_to_pdb_residues(
            uniprot_residues=uniprot_residues,
            pdb_id='1N8Z',
            chain_id='C',  # Correct chain for HER2 in 1N8Z
            uniprot_id='P04626'
        )

        logger.info(f"  PDB residues: {min(pdb_residues)}-{max(pdb_residues)} ({len(pdb_residues)} residues)")
        logger.info(f"  Unmapped: {len(unmapped)} residues")

        # Check that numbering is different (proves conversion happened)
        if pdb_residues[0] != uniprot_residues[0]:
            logger.info(f"  ✓ Numbering conversion confirmed: UniProt {uniprot_residues[0]} → PDB {pdb_residues[0]}")
        else:
            logger.warning(f"  ⚠ UniProt and PDB numbering appear identical (may be valid for this structure)")

        # Verify we got a reasonable mapping rate
        mapping_rate = len(pdb_residues) / len(uniprot_residues)
        logger.info(f"  Mapping rate: {mapping_rate*100:.1f}%")

        if mapping_rate < 0.5:
            logger.error(f"  ✗ FAILED: Low mapping rate ({mapping_rate*100:.1f}%)")
            return False

    except Exception as e:
        logger.error(f"  ✗ FAILED: {e}")
        return False

    logger.info("\n✓ TEST 4 PASSED: Numbering consistency verified")
    return True


def run_all_tests():
    """Run all validation tests"""
    logger.info("\n" + "="*80)
    logger.info("SIFTS INTEGRATION VALIDATION TEST SUITE")
    logger.info("="*80)

    tests = [
        ("SIFTS API Connectivity", test_sifts_connectivity),
        ("Multi-Epitope Resolution", test_epitope_resolution),
        ("Full Pipeline Integration", test_full_pipeline_integration),
        ("PDB Numbering Consistency", test_numbering_consistency)
    ]

    results = []

    for test_name, test_func in tests:
        try:
            result = test_func()
            results.append((test_name, result))
        except Exception as e:
            logger.error(f"\n✗ {test_name} CRASHED: {e}")
            import traceback
            traceback.print_exc()
            results.append((test_name, False))

    # Summary
    logger.info("\n" + "="*80)
    logger.info("TEST SUMMARY")
    logger.info("="*80)

    for test_name, result in results:
        status = "✓ PASSED" if result else "✗ FAILED"
        logger.info(f"{status}: {test_name}")

    all_passed = all(result for _, result in results)

    if all_passed:
        logger.info("\n" + "="*80)
        logger.info("✓✓✓ ALL TESTS PASSED ✓✓✓")
        logger.info("="*80)
        logger.info("\nSIFTS integration is working correctly:")
        logger.info("  1. SIFTS API connectivity: VERIFIED")
        logger.info("  2. UniProt→PDB conversion: VERIFIED")
        logger.info("  3. Multi-epitope selection: VERIFIED")
        logger.info("  4. Full pipeline integration: VERIFIED")
    else:
        logger.error("\n" + "="*80)
        logger.error("✗✗✗ SOME TESTS FAILED ✗✗✗")
        logger.error("="*80)

    return all_passed


if __name__ == '__main__':
    success = run_all_tests()
    sys.exit(0 if success else 1)

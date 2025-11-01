"""
Tests for SIFTS mapping functionality.
"""

import pytest
import tempfile
from pathlib import Path
from unittest.mock import patch, MagicMock

from bench.src.io.sifts import (
    download_sifts_xml,
    parse_sifts_xml,
    get_uniprot_to_pdb_mapping,
    renumber_pdb
)


class TestSIFTS:
    """Test SIFTS mapping functionality."""
    
    def test_download_sifts_xml(self):
        """Test SIFTS XML download."""
        with tempfile.TemporaryDirectory() as temp_dir:
            sifts_dir = Path(temp_dir) / "sifts"
            
            # Mock the requests.get call
            with patch('requests.get') as mock_get:
                mock_response = MagicMock()
                mock_response.status_code = 200
                mock_response.content = b'<xml>test content</xml>'
                mock_get.return_value = mock_response
                
                # Mock gzip.open
                with patch('gzip.open') as mock_gzip:
                    mock_gzip.return_value.__enter__.return_value.read.return_value = b'<xml>test content</xml>'
                    
                    xml_path = download_sifts_xml("1N8Z", sifts_dir)
                    
                    assert xml_path.exists()
                    assert xml_path.name == "1n8z.xml"
    
    def test_parse_sifts_xml(self):
        """Test SIFTS XML parsing."""
        # Create a minimal SIFTS XML structure
        xml_content = '''<?xml version="1.0" encoding="UTF-8"?>
        <entry xmlns="http://www.ebi.ac.uk/pdbe/docs/sifts/eFamily.xsd">
            <entity entityId="1">
                <crossRefDb dbSource="UniProt" dbAccessionId="P04626"/>
                <residue entityId="1" chainId="A" dbResNum="557" dbResName="ALA">
                    <crossRefDb dbSource="UniProt" dbAccessionId="P04626" dbResNum="557"/>
                </residue>
            </entity>
        </entry>'''
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False) as f:
            f.write(xml_content)
            xml_path = Path(f.name)
        
        try:
            mappings = parse_sifts_xml(xml_path)
            
            assert "P04626" in mappings
            assert "chains" in mappings["P04626"]
            assert "A" in mappings["P04626"]["chains"]
            assert 557 in mappings["P04626"]["residues"]
            
        finally:
            xml_path.unlink()
    
    def test_get_uniprot_to_pdb_mapping(self):
        """Test UniProt to PDB mapping."""
        with tempfile.TemporaryDirectory() as temp_dir:
            sifts_dir = Path(temp_dir) / "sifts"
            
            # Mock the download and parsing functions
            with patch('bench.src.io.sifts.download_sifts_xml') as mock_download, \
                 patch('bench.src.io.sifts.parse_sifts_xml') as mock_parse:
                
                mock_download.return_value = Path("dummy.xml")
                mock_parse.return_value = {
                    "P04626": {
                        "entity_id": "1",
                        "chains": {
                            "A": {
                                "entity_id": "1",
                                "residues": [
                                    {"uniprot_resnum": 557, "pdb_resnum": 557, "pdb_resname": "ALA"}
                                ]
                            }
                        },
                        "residues": {
                            557: {"pdb_resnum": 557, "pdb_resname": "ALA", "chain_id": "A"}
                        }
                    }
                }
                
                mapping = get_uniprot_to_pdb_mapping("P04626", "1N8Z", "A", sifts_dir)
                
                assert 557 in mapping
                assert mapping[557] == 557
    
    def test_renumber_pdb(self):
        """Test PDB renumbering."""
        with tempfile.TemporaryDirectory() as temp_dir:
            # Create a minimal PDB file
            pdb_content = '''HEADER    TEST STRUCTURE
ATOM      1  CA  ALA A 557      20.000  20.000  20.000  1.00 20.00           C
END
'''
            
            in_pdb = Path(temp_dir) / "input.pdb"
            out_pdb = Path(temp_dir) / "output.pdb"
            sifts_dir = Path(temp_dir) / "sifts"
            
            with open(in_pdb, 'w') as f:
                f.write(pdb_content)
            
            # Mock the SIFTS mapping
            with patch('bench.src.io.sifts.get_pdb_to_uniprot_mapping') as mock_mapping:
                mock_mapping.return_value = {557: 557}
                
                result_path = renumber_pdb(in_pdb, "P04626", sifts_dir, out_pdb)
                
                assert result_path == out_pdb
                assert out_pdb.exists()
    
    def test_map_epitope_residues(self):
        """Test epitope residue mapping."""
        with tempfile.TemporaryDirectory() as temp_dir:
            sifts_dir = Path(temp_dir) / "sifts"
            
            # Mock the mapping function
            with patch('bench.src.io.sifts.get_uniprot_to_pdb_mapping') as mock_mapping:
                mock_mapping.return_value = {557: 557, 558: 558, 559: 559}
                
                from bench.src.io.sifts import map_epitope_residues
                
                pdb_residues = map_epitope_residues(
                    [557, 558, 559], "P04626", "1N8Z", "A", sifts_dir
                )
                
                assert pdb_residues == [557, 558, 559]

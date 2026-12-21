"""Unit tests for PDB structure image URL generation."""

import sys
from pathlib import Path

streamlit_dir = Path(__file__).parent.parent.parent / "streamlit"
sys.path.insert(0, str(streamlit_dir))

from pdb_images import get_pdb_image_url, get_pdb_page_url


def test_image_url_uses_extended_pdb_id():
    info = get_pdb_image_url("egfr")
    assert info["url"] == "https://cdn.rcsb.org/images/structures/pdb/pdb_00001m17_assembly-1.jpeg"
    assert info["pdb_id"] == "1M17"


def test_unmapped_gene_returns_none():
    assert get_pdb_image_url("NOTAGENE") is None
    assert get_pdb_page_url("NOTAGENE") is None

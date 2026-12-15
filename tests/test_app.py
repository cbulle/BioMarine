"""Test de fumée : chaque page de l'application s'exécute sans exception."""
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PAGES = sorted((ROOT / "views").glob("*.py"))
pytestmark = pytest.mark.skipif(not (ROOT / "results" / "analysis.json").exists(),
                                reason="lancer analyse.py d'abord")


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.stem)
def test_page_runs(page):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(page), default_timeout=60).run()
    assert not at.exception, at.exception


def test_alignment_page_with_real_sequences():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "views" / "3_alignement.py"), default_timeout=60).run()
    at.radio[0].set_value("Séquences de l'échantillon").run()
    assert not at.exception, at.exception
    at.selectbox[2].set_value("Local (Smith-Waterman)").run()
    assert not at.exception, at.exception

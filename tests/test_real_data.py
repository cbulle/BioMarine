"""Tests sur les vraies données : mon parseur et mon QC doivent donner exactement
les mêmes résultats que Biopython et que pipeline.py (dont les résultats BLAST sont en cache)."""
import json
from pathlib import Path

import pytest

from biomarine.derep import dereplicate, seq_hash
from biomarine.fastq import read_fastq
from biomarine.qc import quality_control

ROOT = Path(__file__).resolve().parents[1]
FASTQ = ROOT / "data" / "DRR028668.fastq"
pytestmark = pytest.mark.skipif(not FASTQ.exists(), reason="données absentes")


def test_parser_matches_biopython():
    SeqIO = pytest.importorskip("Bio.SeqIO")
    mine = read_fastq(FASTQ)
    for k, ref in enumerate(SeqIO.parse(FASTQ, "fastq")):
        r = next(mine)
        assert r.seq == str(ref.seq).upper()
        assert r.qual.tolist() == ref.letter_annotations["phred_quality"]
        if k == 2000:
            break


def test_qc_matches_pipeline_results():
    kept, report, _ = quality_control(read_fastq(FASTQ))
    expected = json.loads((ROOT / "results" / "qc_stats.json").read_text())
    assert report.counts() == expected

    cache_file = ROOT / "results" / "blast_cache_v2.json"
    if cache_file.exists():
        cache = json.loads(cache_file.read_text())
        top = dereplicate((r.seq for r in kept), min_abundance=5, top=100)
        found = sum(seq_hash(s) in cache for s, _ in top)
        assert found == len(top)          # mêmes séquences que celles envoyées à BLAST

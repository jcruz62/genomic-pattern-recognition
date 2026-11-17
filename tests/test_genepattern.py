"""Unit tests. Run from the repo root with: python -m pytest"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from genepattern.motifs import Motif, PositionWeightMatrix, find_iupac_hits, iupac_to_regex  # noqa: E402
from genepattern.sequences import read_fasta, reverse_complement  # noqa: E402


def test_reverse_complement_handles_iupac():
    assert reverse_complement("ACGTRY") == "RYACGT"


def test_iupac_to_regex():
    assert iupac_to_regex("TATAWAWR") == "TATA[AT]A[AT][AG]"


def test_finds_overlapping_hits_on_forward_strand():
    motif = Motif(name="TA", consensus="TATA", category="custom", organism="any")
    hits = [hit for hit in find_iupac_hits(sequence="GGTATATAGG", motif=motif) if hit["strand"] == "+"]
    assert [hit["start"] for hit in hits] == [2, 4]


def test_reverse_strand_coordinates_are_forward_based():
    # TTGACA on the reverse strand appears as TGTCAA on the forward strand.
    motif = Motif(name="m35", consensus="TTGACA", category="promoter", organism="prokaryote")
    hits = find_iupac_hits(sequence="CCCTGTCAACCC", motif=motif)
    assert len(hits) == 1
    assert hits[0]["strand"] == "-" and hits[0]["start"] == 3 and hits[0]["end"] == 9


def test_palindrome_reported_once():
    motif = Motif(name="Ebox", consensus="CACGTG", category="enhancer", organism="eukaryote")
    assert len(find_iupac_hits(sequence="AACACGTGAA", motif=motif)) == 1


def test_pwm_prefers_consensus():
    pwm = PositionWeightMatrix(sites=["TATAAT", "TATAAT", "TACAAT", "TATATT"])
    assert pwm.score("TATAAT") > pwm.score("GCGCGC")


def test_read_fasta(tmp_path):
    fasta_path = tmp_path / "x.fa"
    fasta_path.write_text(">seq1 description\nacgu\nAC\n>seq2\nTTTT\n")
    assert read_fasta(fasta_path) == [("seq1", "ACGTAC"), ("seq2", "TTTT")]

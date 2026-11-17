"""
Motif definitions and searching.

Two ways to describe a motif:
1. IUPAC consensus strings, e.g. "TATAWAWR" (W = A or T, R = A or G).
   Fast and easy to read, but every allowed base counts the same.
2. Position weight matrices (PWMs), built from example binding sites.
   Each position gets a log-odds score per base, so common bases count more.
"""

import math
import re
from dataclasses import dataclass

from genepattern.sequences import reverse_complement

# IUPAC ambiguity codes -> the bases each one allows.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


@dataclass
class Motif:
    """A named regulatory motif."""
    name: str
    consensus: str            # IUPAC string
    category: str             # promoter / enhancer / silencer / custom
    organism: str             # eukaryote / prokaryote / any
    description: str = ""


# Built-in library of well-known regulatory elements (consensus sequences).
# These are textbook consensus forms; real sites often differ by a base or two,
# which is why PWM scanning is also provided.
MOTIF_LIBRARY = [
    # Eukaryotic core promoter
    Motif("TATA_box", "TATAWAWR", "promoter", "eukaryote", "Core promoter, ~25-30 bp upstream of the TSS"),
    Motif("CAAT_box", "CCAAT", "promoter", "eukaryote", "Proximal promoter element bound by NF-Y"),
    Motif("GC_box", "GGGCGG", "promoter", "eukaryote", "Sp1 binding site in proximal promoters"),
    Motif("Initiator", "YYANWYY", "promoter", "eukaryote", "Overlaps the transcription start site"),
    # Eukaryotic enhancer-associated elements
    Motif("CRE", "TGACGTCA", "enhancer", "eukaryote", "cAMP response element (CREB binding)"),
    Motif("AP1", "TGASTCA", "enhancer", "eukaryote", "AP-1 (Fos/Jun) binding site"),
    Motif("E_box", "CACGTG", "enhancer", "eukaryote", "Canonical E-box (bHLH factors such as MYC)"),
    # Eukaryotic silencer
    Motif("RE1_NRSE", "NTCAGCACCNNGGACAGNNNC", "silencer", "eukaryote", "REST/NRSF repressor element"),
    # Prokaryotic (sigma-70) promoter
    Motif("minus10_box", "TATAAT", "promoter", "prokaryote", "Pribnow box, ~10 bp upstream of the TSS"),
    Motif("minus35_box", "TTGACA", "promoter", "prokaryote", "~35 bp upstream of the TSS"),
]


def library_for(organism):
    """Return built-in motifs for 'eukaryote', 'prokaryote' or 'all'."""
    if organism == "all":
        return list(MOTIF_LIBRARY)
    return [motif for motif in MOTIF_LIBRARY if motif.organism in (organism, "any")]


def iupac_to_regex(consensus):
    """
    Convert an IUPAC string to a regular expression.
    Example: "TATAWAWR" -> "TATA[AT]A[AT][AG]"
    """
    pieces = []
    for code in consensus.upper():
        if code not in IUPAC:
            raise ValueError(f"'{code}' is not a valid IUPAC nucleotide code in motif {consensus}")
        allowed = IUPAC[code]
        pieces.append(allowed if len(allowed) == 1 else f"[{allowed}]")
    return "".join(pieces)


def find_iupac_hits(sequence, motif):
    """
    Find every match of a motif on BOTH strands, including overlapping matches.

    Returns a list of dicts with: start (0-based, forward-strand coordinates),
    end, strand ("+" or "-"), and the matched sequence.
    """
    pattern = iupac_to_regex(motif.consensus)
    # "(?=(...))" is a lookahead: it lets matches overlap (e.g. TATATA has 2 TATA's).
    compiled = re.compile(pattern=f"(?=({pattern}))")
    motif_length = len(motif.consensus)
    sequence_length = len(sequence)
    hits = []

    for match in compiled.finditer(string=sequence):
        start = match.start()
        hits.append({"start": start, "end": start + motif_length, "strand": "+",
                     "matched": match.group(1)})

    # Search the reverse complement, then convert positions back to the forward strand.
    reverse_strand = reverse_complement(sequence)
    for match in compiled.finditer(string=reverse_strand):
        reverse_start = match.start()
        forward_start = sequence_length - reverse_start - motif_length
        hits.append({"start": forward_start, "end": forward_start + motif_length, "strand": "-",
                     "matched": match.group(1)})

    # Palindromic motifs (e.g. CACGTG, TGASTCA) match both strands at the same spot: keep one.
    # setdefault keeps the first (forward-strand) copy of each duplicate.
    unique = {}
    for hit in hits:
        unique.setdefault((hit["start"], hit["end"]), hit)
    return sorted(unique.values(), key=lambda hit: (hit["start"], hit["strand"]))


class PositionWeightMatrix:
    """
    A position weight matrix built from aligned example sites.

    score(window) = sum over positions of log2( P(base | motif) / P(base | background) )
    Higher scores mean the window looks more like the example sites.
    """

    def __init__(self, sites, background=None, pseudocount=0.5):
        sites = [site.upper() for site in sites]
        lengths = {len(site) for site in sites}
        if len(lengths) != 1:
            raise ValueError("All sites must have the same length to build a PWM")
        self.length = lengths.pop()
        self.background = background or {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25}

        # log_odds[position][base]
        self.log_odds = []
        for position in range(self.length):
            column = [site[position] for site in sites]
            total = len(column) + 4 * pseudocount   # pseudocounts avoid log(0)
            row = {}
            for base in "ACGT":
                probability = (column.count(base) + pseudocount) / total
                row[base] = math.log2(probability / self.background[base])
            self.log_odds.append(row)

        self.max_score = sum(max(row.values()) for row in self.log_odds)
        self.min_score = sum(min(row.values()) for row in self.log_odds)

    def score(self, window):
        """Log-odds score of one window (windows containing N score as missing)."""
        if any(base not in "ACGT" for base in window):
            return None
        return sum(self.log_odds[index][base] for index, base in enumerate(window))

    def scan(self, sequence, relative_threshold=0.85):
        """
        Score every window on both strands and keep those above a threshold.

        relative_threshold: 0 = minimum possible score, 1 = best possible score.
        """
        cutoff = self.min_score + relative_threshold * (self.max_score - self.min_score)
        hits = []
        for strand, strand_sequence in (("+", sequence), ("-", reverse_complement(sequence))):
            for offset in range(len(strand_sequence) - self.length + 1):
                window = strand_sequence[offset:offset + self.length]
                window_score = self.score(window)
                if window_score is None or window_score < cutoff:
                    continue
                start = offset if strand == "+" else len(sequence) - offset - self.length
                hits.append({"start": start, "end": start + self.length, "strand": strand,
                             "matched": window, "score": round(window_score, 2)})
        return sorted(hits, key=lambda hit: hit["start"])

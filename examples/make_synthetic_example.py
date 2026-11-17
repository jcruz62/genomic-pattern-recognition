"""
Build a small SYNTHETIC test FASTA with motifs planted at known positions,
so the tool's output can be checked against the truth.

Run from the repo root:
    python examples/make_synthetic_example.py

Writes examples/synthetic_promoters.fa and examples/planted_sites.tsv
"""

import csv
from pathlib import Path

import numpy as np

random_generator = np.random.default_rng(seed=2024)


def random_dna(length, gc_fraction):
    """Random DNA with a chosen GC content."""
    probabilities = [(1 - gc_fraction) / 2, gc_fraction / 2, gc_fraction / 2, (1 - gc_fraction) / 2]
    return "".join(random_generator.choice(a=list("ACGT"), size=length, p=probabilities))


def plant(sequence, site, position):
    """Overwrite the sequence with `site` starting at `position` (0-based)."""
    return sequence[:position] + site + sequence[position + len(site):]


# Each record: name, length, GC content, list of (motif name, site, position)
designs = [
    ("eukaryotic_promoter_A", 600, 0.45, [("GC_box", "GGGCGG", 380), ("CAAT_box", "CCAAT", 470),
                                           ("TATA_box", "TATAAAAG", 568)]),
    ("enhancer_region_B", 600, 0.50, [("CRE", "TGACGTCA", 120), ("AP1", "TGACTCA", 260),
                                       ("E_box", "CACGTG", 400), ("AP1", "TGAGTCA", 455)]),
    ("silencer_region_C", 600, 0.50, [("RE1_NRSE", "TTCAGCACCACGGACAGCGCC", 300)]),
    ("bacterial_promoter_D", 600, 0.40, [("minus35_box", "TTGACA", 512), ("minus10_box", "TATAAT", 535)]),
    ("background_E", 600, 0.50, []),
]

records = []
planted_rows = []
for name, length, gc_fraction, sites in designs:
    sequence = random_dna(length=length, gc_fraction=gc_fraction)
    for motif_name, site, position in sites:
        sequence = plant(sequence=sequence, site=site, position=position)
        planted_rows.append([name, motif_name, position + 1, position + len(site), site])
    records.append((name, sequence))

output_directory = Path("examples")
with open(output_directory / "synthetic_promoters.fa", mode="w") as fasta_file:
    for name, sequence in records:
        fasta_file.write(f">{name} synthetic test sequence\n")
        # Wrap at 60 characters per line, like most FASTA files.
        for start in range(0, len(sequence), 60):
            fasta_file.write(sequence[start:start + 60] + "\n")

with open(output_directory / "planted_sites.tsv", mode="w", newline="") as truth_file:
    writer = csv.writer(truth_file, delimiter="\t")
    writer.writerow(["sequence", "motif", "start", "end", "site"])
    writer.writerows(planted_rows)

print("Wrote examples/synthetic_promoters.fa and examples/planted_sites.tsv")

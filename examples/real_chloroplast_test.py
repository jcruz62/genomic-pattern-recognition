"""
Test on a real genome: are bacterial-type promoter boxes more common just
upstream of real genes than in random stretches of the same genome?

Data: Arabidopsis thaliana chloroplast genome (GenBank NC_000932, 154,478 bp),
taken from the Biopython project's test files on GitHub. Chloroplasts descend
from bacteria, and many chloroplast genes still use bacterial-style
(sigma-70-type) promoters with a -35 box (TTGACA) and a -10 box (TATAAT).

Run from the repo root:
    python examples/real_chloroplast_test.py

Steps
1. Download the GenBank file (if not already present) and read the genome
   sequence and gene coordinates.
2. For each gene, take the 150 bp just upstream of its start (on the gene's
   own strand) and scan for the -10 box, the -35 box, and a full promoter
   (-35 box, then a 15-19 bp spacer, then a -10 box).
3. Build a null: 5,000 random 150 bp windows from anywhere in the genome
   (random position and strand), scanned the same way.
4. Compare the share of windows with at least one hit, with a one-sided
   permutation-style p-value.
"""

import re
import sys
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from genepattern.motifs import Motif, find_iupac_hits  # noqa: E402
from genepattern.sequences import reverse_complement  # noqa: E402

GENBANK_URL = "https://raw.githubusercontent.com/biopython/biopython/master/Tests/GenBank/NC_000932.gb"
GENBANK_PATH = Path("examples/data/NC_000932.gb")
UPSTREAM_LENGTH = 150
NUMBER_OF_RANDOM_WINDOWS = 5000
RANDOM_SEED = 2024

MINUS_10 = Motif(name="minus10_box", consensus="TATAAT", category="promoter", organism="prokaryote")
MINUS_35 = Motif(name="minus35_box", consensus="TTGACA", category="promoter", organism="prokaryote")
# Full promoter: TTGACA, 15-19 bases of anything, then TATAAT.
FULL_PROMOTER = re.compile(pattern=r"(?=(TTGACA[ACGT]{15,19}TATAAT))")


def one_mismatch_regex(consensus):
    """
    Regular expression matching the consensus or any version with exactly
    one base changed. Real promoters rarely match the textbook consensus
    perfectly, so allowing 1 mismatch is a standard relaxation.
    Example for TATAAT: TATAAT | .ATAAT | T.TAAT | ... | TATAA.
    """
    variants = [consensus]
    for position in range(len(consensus)):
        variants.append(consensus[:position] + "[ACGT]" + consensus[position + 1:])
    return "(?:" + "|".join(variants) + ")"


MINUS_10_RELAXED = re.compile(pattern="(?=" + one_mismatch_regex(consensus="TATAAT") + ")")
MINUS_35_RELAXED = re.compile(pattern="(?=" + one_mismatch_regex(consensus="TTGACA") + ")")
FULL_PROMOTER_RELAXED = re.compile(
    pattern="(?=" + one_mismatch_regex(consensus="TTGACA") + "[ACGT]{15,19}" + one_mismatch_regex(consensus="TATAAT") + ")")


def read_genbank(path):
    """Return (genome sequence, list of (start, end, strand, gene name))."""
    text = Path(path).read_text()
    header, _, origin = text.partition("\nORIGIN")
    # The sequence block has line numbers and spaces; keep letters only.
    sequence = re.sub(pattern=r"[^acgtnACGTN]", repl="", string=origin.split("//")[0]).upper()

    genes = []
    # Feature lines look like: "     gene            complement(1234..5678)"
    feature_pattern = re.compile(pattern=r"^     gene\s+(complement\()?(?:join\()?<?(\d+)\.\.>?(\d+)", flags=re.MULTILINE)
    name_pattern = re.compile(pattern=r'/gene="([^"]+)"')
    for match in feature_pattern.finditer(string=header):
        start = int(match.group(2))
        end = int(match.group(3))
        strand = "-" if match.group(1) else "+"
        following_text = header[match.end():match.end() + 300]
        name_match = name_pattern.search(string=following_text)
        genes.append((start, end, strand, name_match.group(1) if name_match else "unknown"))
    return sequence, genes


def upstream_window(sequence, start, end, strand, length):
    """The `length` bases just before the gene start, read in the gene's direction."""
    if strand == "+":
        window_start = max(0, start - 1 - length)
        return sequence[window_start:start - 1]
    window_end = min(len(sequence), end + length)
    return reverse_complement(sequence[end:window_end])


def scan(window):
    """
    Return 6 yes/no values for one window, all read on the gene's own strand:
    exact -10, exact -35, exact full promoter, then the same 3 allowing 1 mismatch per box.
    Promoters only work on the gene's own strand, so only that strand is scanned.
    """
    has_minus_10 = any(hit["strand"] == "+" for hit in find_iupac_hits(sequence=window, motif=MINUS_10))
    has_minus_35 = any(hit["strand"] == "+" for hit in find_iupac_hits(sequence=window, motif=MINUS_35))
    has_full = FULL_PROMOTER.search(string=window) is not None
    has_minus_10_relaxed = MINUS_10_RELAXED.search(string=window) is not None
    has_minus_35_relaxed = MINUS_35_RELAXED.search(string=window) is not None
    has_full_relaxed = FULL_PROMOTER_RELAXED.search(string=window) is not None
    return (has_minus_10, has_minus_35, has_full,
            has_minus_10_relaxed, has_minus_35_relaxed, has_full_relaxed)


def main():
    GENBANK_PATH.parent.mkdir(parents=True, exist_ok=True)
    if not GENBANK_PATH.exists():
        urllib.request.urlretrieve(url=GENBANK_URL, filename=GENBANK_PATH)

    genome, genes = read_genbank(path=GENBANK_PATH)
    print(f"Genome length: {len(genome):,} bp | annotated genes: {len(genes)}")

    # Keep one window per distinct gene start (some genes are listed twice
    # because the chloroplast genome has two inverted-repeat copies).
    seen_starts = set()
    upstream_results = []
    upstream_names = []
    for start, end, strand, name in genes:
        key = (start if strand == "+" else end, strand)
        if key in seen_starts:
            continue
        seen_starts.add(key)
        window = upstream_window(sequence=genome, start=start, end=end, strand=strand, length=UPSTREAM_LENGTH)
        if len(window) == UPSTREAM_LENGTH:
            upstream_results.append(scan(window=window))
            upstream_names.append(name)
    upstream_results = np.array(upstream_results)

    random_generator = np.random.default_rng(seed=RANDOM_SEED)
    random_results = []
    for _ in range(NUMBER_OF_RANDOM_WINDOWS):
        position = int(random_generator.integers(low=0, high=len(genome) - UPSTREAM_LENGTH))
        window = genome[position:position + UPSTREAM_LENGTH]
        if random_generator.random() < 0.5:
            window = reverse_complement(window)
        random_results.append(scan(window=window))
    random_results = np.array(random_results)

    labels = ["-10 box\n(exact)", "-35 box\n(exact)", "Full promoter\n(exact)",
              "-10 box\n(1 mismatch)", "-35 box\n(1 mismatch)", "Full promoter\n(1 mismatch per box)"]
    number_of_genes = len(upstream_results)
    lines = [f"Upstream windows analyzed: {number_of_genes} genes x {UPSTREAM_LENGTH} bp",
             f"Random genome windows: {NUMBER_OF_RANDOM_WINDOWS} x {UPSTREAM_LENGTH} bp", ""]
    upstream_shares = []
    random_shares = []
    for column, label in enumerate(labels):
        upstream_share = upstream_results[:, column].mean()
        random_share = random_results[:, column].mean()
        # Resample random windows in groups the size of the gene set to get a
        # p-value: how often does a random set do as well as the real upstream set?
        group_shares = []
        for _ in range(2000):
            picks = random_generator.choice(a=len(random_results), size=number_of_genes, replace=False)
            group_shares.append(random_results[picks, column].mean())
        p_value = (1 + np.sum(np.array(group_shares) >= upstream_share)) / (1 + 2000)
        upstream_shares.append(upstream_share)
        random_shares.append(random_share)
        lines.append(f"{label.replace(chr(10), ' ')}: upstream {upstream_share:.1%} vs random {random_share:.1%} "
                     f"(ratio {upstream_share / random_share:.2f}, p = {p_value:.4f})")

    exact_genes = [name for name, row in zip(upstream_names, upstream_results) if row[2]]
    relaxed_genes = [name for name, row in zip(upstream_names, upstream_results) if row[5]]
    lines.append("")
    lines.append(f"Genes with an exact full promoter upstream: {', '.join(sorted(set(exact_genes)))}")
    lines.append(f"Genes with a full promoter (1 mismatch per box) upstream: {', '.join(sorted(set(relaxed_genes)))}")
    summary = "\n".join(lines)
    print(summary)
    Path("results").mkdir(exist_ok=True)
    Path("results/real_chloroplast_summary.txt").write_text(data=summary + "\n")

    # Figure: share of windows containing each element, upstream vs random.
    figure, axis = plt.subplots(figsize=(10, 4.5))
    positions = np.arange(len(labels))
    axis.bar(positions - 0.2, [share * 100 for share in upstream_shares], width=0.4,
             color="#2E6FBA", label=f"150 bp upstream of genes (n = {number_of_genes})")
    axis.bar(positions + 0.2, [share * 100 for share in random_shares], width=0.4,
             color="#9AA5B1", label=f"Random genome windows (n = {NUMBER_OF_RANDOM_WINDOWS})")
    axis.set_xticks(ticks=positions, labels=labels, fontsize=8)
    axis.set_ylabel("Windows with at least 1 match (%)")
    axis.set_title("Arabidopsis chloroplast genome: promoter boxes upstream of genes vs random")
    axis.legend(frameon=False, fontsize=8)
    axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout()
    figure.savefig(fname="figures/real_chloroplast_promoters.png", dpi=200, bbox_inches="tight")
    plt.close(fig=figure)


if __name__ == "__main__":
    main()

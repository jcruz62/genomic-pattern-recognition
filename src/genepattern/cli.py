"""
Command-line tool.

Examples
    # Built-in eukaryotic promoter/enhancer/silencer motifs
    python -m genepattern.cli --fasta examples/synthetic_promoters.fa --organism eukaryote

    # Add your own motifs (NAME=IUPAC or NAME=IUPAC:category)
    python -m genepattern.cli --fasta my.fa --organism prokaryote --motif LexA=CTGTNNNNNNNNNNACAG:silencer

Outputs (in --out-dir)
    hits.tsv          every motif match: sequence, motif, category, start, end, strand, matched bases
    enrichment.tsv    observed vs expected counts per sequence and motif, with p-values
    motif_map.png     where each motif falls along each sequence
"""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt

from genepattern.enrichment import motif_enrichment
from genepattern.motifs import Motif, find_iupac_hits, library_for
from genepattern.sequences import gc_content, read_fasta

CATEGORY_COLORS = {"promoter": "#2E6FBA", "enhancer": "#5BA45B", "silencer": "#D1495B", "custom": "#7B4FB0"}


def parse_custom_motif(text):
    """Turn 'NAME=IUPAC' or 'NAME=IUPAC:category' into a Motif."""
    if "=" not in text:
        raise argparse.ArgumentTypeError(f"Use NAME=IUPAC, got '{text}'")
    name, rest = text.split(sep="=", maxsplit=1)
    consensus, _, category = rest.partition(":")
    return Motif(name=name, consensus=consensus.upper(), category=category or "custom",
                 organism="any", description="user-supplied")


def plot_motif_map(records, hits_by_record, motifs, output_path):
    """
    One panel per sequence. Each row in a panel is one motif (labeled on the
    left), and each colored bar marks where that motif was found.
    Only motifs with at least one hit in that sequence are drawn.
    """
    panel_heights = []
    for name, _ in records:
        motifs_with_hits = {hit["motif_object"].name for hit in hits_by_record[name]}
        panel_heights.append(max(len(motifs_with_hits), 1))

    figure, axes = plt.subplots(nrows=len(records), ncols=1, sharex=True,
                                figsize=(10, 0.9 + 0.32 * sum(panel_heights) + 0.35 * len(records)),
                                gridspec_kw={"height_ratios": panel_heights}, squeeze=False)
    for axis, (name, sequence) in zip(axes[:, 0], records):
        motif_order = [motif.name for motif in motifs
                       if any(hit["motif_object"].name == motif.name for hit in hits_by_record[name])]
        row_of = {motif_name: row for row, motif_name in enumerate(motif_order)}
        for hit in hits_by_record[name]:
            motif = hit["motif_object"]
            axis.plot([hit["start"], hit["end"]], [row_of[motif.name]] * 2,
                      color=CATEGORY_COLORS.get(motif.category, "black"),
                      linewidth=6, solid_capstyle="butt")
        axis.set_yticks(ticks=range(len(motif_order)), labels=motif_order, fontsize=7)
        axis.set_ylim(bottom=-0.7, top=max(len(motif_order), 1) - 0.3)
        axis.set_xlim(left=0, right=len(sequence))
        axis.set_title(label=name, fontsize=9, loc="left")
        axis.spines[["top", "right"]].set_visible(False)
    axes[-1, 0].set_xlabel("Position (bp)")
    for category, color in CATEGORY_COLORS.items():
        axes[0, 0].plot([], [], color=color, linewidth=6, label=category)
    axes[0, 0].legend(frameon=False, fontsize=8, loc="lower right", ncol=4, bbox_to_anchor=(1.0, 1.0))
    figure.tight_layout()
    figure.savefig(fname=output_path, dpi=200, bbox_inches="tight")
    plt.close(fig=figure)


def main():
    parser = argparse.ArgumentParser(description="Find regulatory motifs in FASTA sequences")
    parser.add_argument("--fasta", required=True, help="input FASTA file")
    parser.add_argument("--organism", choices=["eukaryote", "prokaryote", "all", "none"], default="eukaryote",
                        help="which built-in motif library to use ('none' = custom motifs only)")
    parser.add_argument("--motif", action="append", type=parse_custom_motif, default=[],
                        help="custom motif NAME=IUPAC[:category]; repeat for several")
    parser.add_argument("--shuffles", type=int, default=200, help="null sequences for enrichment testing")
    parser.add_argument("--out-dir", default="results", help="folder for outputs")
    arguments = parser.parse_args()

    motifs = ([] if arguments.organism == "none" else library_for(organism=arguments.organism)) + arguments.motif
    if not motifs:
        parser.error("No motifs selected: choose an --organism or add --motif")

    records = read_fasta(path=arguments.fasta)
    output_directory = Path(arguments.out_dir)
    output_directory.mkdir(parents=True, exist_ok=True)

    hits_by_record = {}
    enrichment_rows = []
    with open(output_directory / "hits.tsv", mode="w", newline="") as hits_file:
        writer = csv.writer(hits_file, delimiter="\t")
        writer.writerow(["sequence", "motif", "category", "start", "end", "strand", "matched"])
        for name, sequence in records:
            hits_by_record[name] = []
            for motif in motifs:
                for hit in find_iupac_hits(sequence=sequence, motif=motif):
                    # Write 1-based start so coordinates match genome browsers.
                    writer.writerow([name, motif.name, motif.category, hit["start"] + 1, hit["end"],
                                     hit["strand"], hit["matched"]])
                    hits_by_record[name].append({**hit, "motif_object": motif})
            for row in motif_enrichment(sequence=sequence, motifs=motifs, number_of_shuffles=arguments.shuffles):
                enrichment_rows.append({"sequence": name, "length": len(sequence),
                                        "gc_content": round(gc_content(sequence=sequence), 3), **row})

    with open(output_directory / "enrichment.tsv", mode="w", newline="") as enrichment_file:
        writer = csv.DictWriter(enrichment_file, fieldnames=list(enrichment_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(enrichment_rows)

    plot_motif_map(records=records, hits_by_record=hits_by_record, motifs=motifs,
                   output_path=output_directory / "motif_map.png")

    total_hits = sum(len(hits) for hits in hits_by_record.values())
    print(f"Scanned {len(records)} sequence(s) for {len(motifs)} motif(s): {total_hits} hits.")
    print(f"Outputs written to {output_directory}/ (hits.tsv, enrichment.tsv, motif_map.png)")


if __name__ == "__main__":
    main()

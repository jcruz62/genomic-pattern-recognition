# Genomic Pattern Recognition Tool

**Full write-up:** [REPORT.md](REPORT.md) (JAMA-style: key points, structured abstract, methods, results, discussion)

A Python command-line tool that scans DNA sequences in FASTA files for **regulatory motifs** (promoters, enhancers and silencers) on **both strands**. It reports where each motif occurs and whether it appears more often than chance would predict.

This is a rebuild of a team project from UC Santa Cruz (Jan–Mar 2024). The original code was lost, so the tool was rewritten from scratch with added strand handling, position weight matrices, statistical enrichment testing, tests and figures.

![Motif map](figures/motif_map_synthetic.png)

## Features
- **FASTA input**: multi-record, line-wrapped, DNA or RNA (U is converted to T).
- **Built-in motif library**:
  - eukaryotic promoter: TATA box, CAAT box, GC box, Initiator
  - enhancer: CRE, AP-1, E-box
  - silencer: RE1/NRSE
  - prokaryotic promoter: −10 and −35 boxes
- **Custom motifs** on the command line in IUPAC notation (e.g. `--motif LexA=CTGTNNNNNNNNNNACAG:silencer`), so the tool works for any organism.
- **Both strands**: reverse-strand matches are reported in forward-strand coordinates. Palindromic sites are counted once, and overlapping matches are kept.
- **Position weight matrices**: score windows against example binding sites instead of requiring an exact consensus match.
- **Enrichment testing**: compares observed hits with sequences generated from a first-order Markov model of the input, which keeps base and dinucleotide composition. Output is observed/expected ratios and empirical *p*-values.
- **Outputs**:
  - `hits.tsv`: every match, with 1-based coordinates
  - `enrichment.tsv`: observed vs expected counts and *p*-values
  - `motif_map.png`: where each motif falls along each sequence

## Quick start
```bash
pip install -r requirements.txt

# Make the synthetic test set (motifs planted at known positions)
python examples/make_synthetic_example.py

# Scan it with every built-in motif
PYTHONPATH=src python -m genepattern.cli \
    --fasta examples/synthetic_promoters.fa \
    --organism all \
    --shuffles 200 \
    --out-dir results

# Run the tests
python -m pytest
```

## Results on the synthetic test set
- **All 10 planted sites were recovered** at the exact positions and strands.
- **Planted enhancer and silencer sites stood out from chance:**

  | Motif | Observed | Expected | *P* |
  |---|---|---|---|
  | CRE | 1 | 0.01 | .01 |
  | AP-1 | 2 | 0.10 | .01 |
  | E-box | 2 | 0.12 | .01 |
  | RE1/NRSE | 1 | 0.00 | .005 |

- **Short, degenerate motifs show why enrichment testing matters.** The 7-bp Initiator pattern (YYANWYY) matched 67 times across five 600-bp sequences, about 10 per sequence by chance alone. That includes a background sequence with nothing planted.
- **A single planted promoter element in one 600-bp sequence is not enough evidence on its own.** TATA box: *P* = .22. GC box: *P* = .08. Promoter elements become convincing when tested across many promoters at once, or with positional constraints such as a TATA box about 30 bp upstream of the transcription start site.

## Repository layout
```
src/genepattern/sequences.py   FASTA reader, reverse complement, GC content
src/genepattern/motifs.py      motif library, IUPAC search (both strands), position weight matrices
src/genepattern/enrichment.py  Markov-chain null model and enrichment p-values
src/genepattern/cli.py         command-line interface and motif map figure
examples/                      synthetic test set with planted sites
tests/                         unit tests (pytest)
results/, figures/             outputs from the synthetic example
```

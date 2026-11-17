# Genomic Pattern Recognition Tool

Full write-up: [REPORT.md](REPORT.md)

A Python command-line tool that scans deoxyribonucleic acid (DNA) sequences in FASTA files for regulatory motifs (promoters, enhancers and silencers) on both strands. It reports where each motif occurs and whether it appears more often than chance would predict.

![Motif map](figures/motif_map_synthetic.png)

## Features
- FASTA input: multiple records, line-wrapped sequences, and DNA or ribonucleic acid (RNA). Uracil (U) is converted to thymine (T).
- Built-in motif library:
  - eukaryotic promoter: TATA box, CAAT box, GC box (guanine-cytosine-rich box), Initiator
  - enhancer: cyclic adenosine monophosphate (cAMP) response element (CRE), activator protein 1 (AP-1), enhancer box (E-box)
  - silencer: repressor element 1 / neuron-restrictive silencer element (RE1/NRSE)
  - prokaryotic promoter: −10 and −35 boxes
- Custom motifs on the command line in International Union of Pure and Applied Chemistry (IUPAC) notation, so the tool works for any organism. Example: `--motif LexA=CTGTNNNNNNNNNNACAG:silencer`.
- Both strands: reverse-strand matches are reported in forward-strand coordinates. Palindromic sites are counted once, and overlapping matches are kept.
- Position weight matrices (PWMs): score windows against example binding sites instead of requiring an exact consensus match.
- Enrichment testing: compares observed hits with sequences generated from a first-order Markov model of the input, which keeps base and dinucleotide composition. Output is observed/expected ratios and empirical *p*-values.
- Outputs:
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

# Test on a real genome (Arabidopsis thaliana chloroplast)
python examples/real_chloroplast_test.py

# Run the unit tests
python -m pytest
```

## Results

### Synthetic test set
- All 10 planted sites were recovered at the exact positions and strands.
- Planted enhancer and silencer sites stood out from chance:

  | Motif | Observed | Expected | *P* |
  |---|---|---|---|
  | CRE | 1 | 0.01 | .01 |
  | AP-1 | 2 | 0.10 | .01 |
  | E-box | 2 | 0.12 | .01 |
  | RE1/NRSE | 1 | 0.00 | .005 |

- Short, degenerate motifs show why enrichment testing matters. The 7–base pair (bp) Initiator pattern (YYANWYY) matched 67 times across five 600-bp sequences, about 10 per sequence by chance alone. That includes a background sequence with nothing planted.

### Real genome: *Arabidopsis thaliana* chloroplast
Chloroplasts descend from bacteria, and many chloroplast genes still use bacterial-style promoters: a −35 box (TTGACA), a 15–19 bp spacer, and a −10 box (TATAAT). The tool scanned the 150 bp upstream of each of 128 annotated genes in the 154,478-bp chloroplast genome (GenBank NC_000932) and compared them with 5,000 random 150-bp windows from the same genome.

![Real genome results](figures/real_chloroplast_promoters.png)

| Element | Upstream of genes | Random windows | Ratio | *P* |
|---|---|---|---|---|
| −10 box, exact | 14.1% | 8.9% | 1.58 | .03 |
| −35 box, exact | 8.6% | 3.4% | 2.50 | .004 |
| −10 box, 1 mismatch | 85.2% | 74.0% | 1.15 | .002 |
| −35 box, 1 mismatch | 60.9% | 52.6% | 1.16 | .04 |
| Full promoter, 1 mismatch per box | 7.0% | 3.5% | 2.00 | .04 |

Every promoter element was more common upstream of real genes than elsewhere in the genome. The full-promoter scan found the promoter of *psbA*, one of the best-characterized chloroplast promoters, along with *ndhE*, *ndhH*, *petL*, *petN*, *rps11*, *trnG*, *trnK* and *ycf4*.

## Repository layout
```
src/genepattern/sequences.py   FASTA reader, reverse complement, GC content
src/genepattern/motifs.py      motif library, IUPAC search (both strands), position weight matrices
src/genepattern/enrichment.py  Markov-chain null model and enrichment p-values
src/genepattern/cli.py         command-line interface and motif map figure
examples/                      synthetic test set and real chloroplast genome test
tests/                         unit tests (pytest)
results/, figures/             outputs from the examples
```

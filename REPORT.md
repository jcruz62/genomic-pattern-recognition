# A Strand-Aware Tool for Detecting and Testing Enrichment of Regulatory Motifs in DNA Sequences

Jade Cruz
University of California, Santa Cruz
Original Investigation · Bioinformatics Software

---

## Key Points

**Question** Can a lightweight tool locate promoter, enhancer and silencer motifs in deoxyribonucleic acid (DNA) sequences from any organism, and tell real signals apart from chance matches?

**Findings** On synthetic sequences with 10 planted regulatory sites, the tool recovered all 10 at the correct positions and strands. In the real *Arabidopsis thaliana* chloroplast genome, bacterial-style promoter elements were 1.2 to 2.5 times more common in the 150 base pairs (bp) upstream of 128 genes than in random genome windows (all *P* < .05), and a full promoter was found upstream of the well-characterized *psbA* gene.

**Meaning** Searching for motifs is easy; deciding which matches matter is not. Pairing motif search with enrichment testing helps separate real regulatory signals from the many matches that short motifs produce by chance.

---

## Abstract

**Importance** Gene expression is controlled by short DNA elements such as promoters, enhancers and silencers. Finding these elements is a routine first step in genome annotation, but many regulatory motifs are short enough to occur by chance thousands of times in a genome.

**Objective** To develop an open, reproducible tool that scans FASTA sequences for regulatory motifs on both DNA strands, supports user-defined motifs for any organism, and tests whether observed motif counts exceed chance expectation.

**Design, Setting, and Participants** A software development and validation study. The tool was written in Python and evaluated on (1) synthetic sequences with known, planted regulatory sites and (2) the real *A. thaliana* chloroplast genome (GenBank NC_000932; 154,478 bp; 128 annotated genes).

**Exposures** Built-in motifs: TATA box; CAAT box; guanine-cytosine-rich (GC) box; Initiator; cyclic adenosine monophosphate (cAMP) response element (CRE); activator protein 1 (AP-1); enhancer box (E-box); repressor element 1 / neuron-restrictive silencer element (RE1/NRSE); and bacterial −10 and −35 boxes. User-supplied motifs in International Union of Pure and Applied Chemistry (IUPAC) notation are also supported.

**Main Outcomes and Measures** In synthetic data: recovery of planted sites and observed vs expected counts under a first-order Markov null model, with one-sided empirical *P* values. In the chloroplast genome: the share of 150-bp upstream windows containing −10 boxes, −35 boxes and full promoters, compared with 5,000 random 150-bp windows from the same genome.

**Results** All 10 planted sites were recovered at their exact coordinates. Planted enhancer and silencer motifs were significantly enriched (*P* ≤ .01), whereas the short Initiator motif matched 67 times across the 5 sequences, mostly by chance. In the chloroplast genome, exact −10 boxes appeared upstream of 14.1% of genes vs 8.9% of random windows (*P* = .03), and exact −35 boxes appeared upstream of 8.6% vs 3.4% (*P* = .004). Allowing 1 mismatch per box, a full −35/−10 promoter appeared upstream of 7.0% of genes vs 3.5% of random windows (*P* = .04), including *psbA*.

**Conclusions and Relevance** The tool accurately locates regulatory motifs on both strands, detects real promoter enrichment in a natural genome, and adds a statistical check against chance matches. Long, specific motifs can be detected in single sequences, whereas short promoter elements are best interpreted across many genes or with positional information.

---

## Introduction

Every cell in an organism carries the same DNA, yet different cells express very different genes. Much of that control comes from short regulatory elements. Promoters sit just upstream of a gene and recruit the machinery that starts transcription. Enhancers can lie far from the gene and boost transcription when bound by activating proteins. Silencers bind repressors and turn genes down. Finding these elements is one of the first steps in understanding how a genome is regulated.

Many regulatory elements can be described by a consensus sequence. A well-known example is the TATA box, about 25 to 30 bp upstream of many eukaryotic transcription start sites. In bacteria, the −10 box (TATAAT) and −35 box (TTGACA) are recognized by sigma factors, separated by a spacer of about 17 bp. Because binding proteins tolerate some variation, consensus sequences are usually written in IUPAC notation, where a letter can stand for more than 1 base (for example, W = A or T). A richer description, the position weight matrix (PWM), assigns each base at each position a score based on how often it appears in known binding sites.

What makes motif searching tricky is chance. A 6-bp motif is expected to occur about once every 4096 bp on each strand of random sequence, so a single bacterial genome contains thousands of "TATAAT" matches that have nothing to do with transcription. Shorter or more degenerate motifs occur even more often. Base composition matters too: adenine-thymine (AT)–rich sequence produces more TATA-like matches. A useful tool should therefore report not only where motifs occur, but also whether they occur more often than expected.

This study had 3 goals. First, develop a tool that reads FASTA files, locates regulatory motifs on both strands, and accepts user-specified motifs for any organism. Second, add statistical enrichment testing so results can be interpreted with appropriate caution. Third, validate the tool on synthetic data with a known answer and on a real genome.

## Methods

### Sequence Input
FASTA files with 1 or more records and wrapped lines were parsed into name and sequence pairs. Sequences were converted to upper case, and uracil (U) was converted to thymine (T), so DNA and ribonucleic acid (RNA) inputs are handled the same way.

### Motif Library
The built-in library contains 10 textbook consensus motifs (Table 1). Users can add motifs on the command line in the form `NAME=IUPAC:category`, which allows the tool to be used for any organism or regulatory factor.

**Table 1. Built-in Motif Library**

| Motif | Consensus (IUPAC) | Category | Organism |
|---|---|---|---|
| TATA box | TATAWAWR | Promoter | Eukaryote |
| CAAT box | CCAAT | Promoter | Eukaryote |
| GC box (Sp1) | GGGCGG | Promoter | Eukaryote |
| Initiator | YYANWYY | Promoter | Eukaryote |
| CRE | TGACGTCA | Enhancer | Eukaryote |
| AP-1 | TGASTCA | Enhancer | Eukaryote |
| E-box | CACGTG | Enhancer | Eukaryote |
| RE1/NRSE | NTCAGCACCNNGGACAGNNNC | Silencer | Eukaryote |
| −10 box | TATAAT | Promoter | Prokaryote |
| −35 box | TTGACA | Promoter | Prokaryote |

### Motif Search
Each IUPAC motif was converted to a regular expression (for example, TATAWAWR became TATA[AT]A[AT][AG]). Searches used a lookahead pattern so that overlapping matches were all reported. Both the forward strand and the reverse complement were searched, and reverse-strand matches were converted back to forward-strand coordinates. Matches at the same coordinates on both strands, which occur for palindromic motifs such as CACGTG, were counted once. Output coordinates are 1-based to match genome browsers.

For PWM searching, a matrix was built from aligned example sites with a pseudocount of 0.5 per base. Each position contributed a log-odds score, log₂(*P*(base | motif) / *P*(base | background)). Windows on both strands were reported when their score exceeded a user-chosen fraction (default, 0.85) of the range between the minimum and maximum possible scores.

### Enrichment Testing
To estimate how many matches would be expected by chance, a first-order Markov chain was fit to each input sequence. This model draws each base based on the base before it, so it keeps the sequence's base and dinucleotide composition, including features such as cytosine-phosphate-guanine (CpG) depletion. For each sequence, 200 random sequences of the same length were generated from this model and scanned with the same motifs. For each motif, the expected count was the mean across simulated sequences, and the one-sided empirical *P* value was (1 + number of simulated sequences with at least as many matches as observed) / (1 + 200).

### Validation 1: Synthetic Sequences
Five 600-bp sequences were generated with controlled GC content (40%-50%):
- Eukaryotic promoter: a GC box, CAAT box and TATA box at typical upstream spacing.
- Enhancer region: 1 CRE, 2 AP-1 sites and 1 E-box.
- Silencer region: 1 RE1/NRSE.
- Bacterial promoter: −35 and −10 boxes separated by 17 bp.
- Background: nothing planted.

The 10 planted sites served as ground truth.

### Validation 2: Real Chloroplast Genome
Chloroplasts descend from free-living bacteria, and many chloroplast genes are still transcribed by a bacterial-type polymerase that recognizes −35 and −10 promoter boxes. The *A. thaliana* chloroplast genome (GenBank NC_000932) was obtained from the Biopython project's public test files. For each of 128 annotated genes, the 150 bp immediately upstream of the gene start were extracted and read on the gene's own strand, since promoters act only on that strand. Each window was scanned for an exact −10 box, an exact −35 box, and a full promoter (−35 box, 15-19 bp spacer, −10 box). Because real promoters rarely match the textbook consensus exactly, the same 3 elements were also scanned allowing 1 mismatched base per box. The comparison group was 5,000 random 150-bp windows drawn from anywhere in the genome on a random strand. *P* values were computed by repeatedly drawing random sets of 128 windows (2,000 draws) and counting how often a random set matched the upstream share.

### Software
The tool was written in Python 3 (NumPy and matplotlib) with no other dependencies. Seven unit tests (pytest) check FASTA parsing, reverse complements of ambiguous bases, IUPAC conversion, overlapping matches, reverse-strand coordinates, palindrome handling and PWM scoring. Code is in `src/genepattern/` and `examples/`.

## Results

### Synthetic Sequences
All 10 planted sites were recovered at their exact coordinates. Across the 5 sequences, the tool reported 88 matches in total (Figure 1). Several were chance matches outside the planted sites. For example, the −10 box consensus (TATAAT) matched twice in the eukaryotic promoter sequence, and the TATA box consensus matched the planted bacterial −10 box, because the 2 motifs share the core TATA.

![Figure 1](figures/motif_map_synthetic.png)
**Figure 1. Motif Map of the Synthetic Test Set.** Each panel is 1 sequence; each row is 1 motif with at least 1 match; colors indicate motif category.

The 7-bp Initiator motif (YYANWYY) accounted for 67 of the 88 matches (76%). Its expected count under the null model ranged from 8.6 to 13.1 per sequence, so most of these matches would be expected by chance. In the background sequence, where nothing was planted, it matched 7 times against an expectation of 9.72 (*P* = .86).

Planted enhancer and silencer motifs were strongly enriched relative to the null model (Table 2). Planted promoter elements were not significant when tested in a single sequence, because short motifs such as the GC box (6 bp) and TATA box (8 bp, partly degenerate) are expected by chance at rates that a single occurrence cannot convincingly exceed.

**Table 2. Enrichment of Planted Motifs in Their Synthetic Test Sequences**

| Sequence | Motif | Observed | Expected | Observed/expected | *P* valueᵃ |
|---|---|---|---|---|---|
| Enhancer region | CRE | 1 | 0.01 | 100 | .01 |
| Enhancer region | AP-1 | 2 | 0.10 | 20 | .01 |
| Enhancer region | E-box | 2 | 0.12 | 17 | .01 |
| Silencer region | RE1/NRSE | 1 | 0.00 | — | .005 |
| Eukaryotic promoter | GC box | 1 | 0.08 | 12.5 | .08 |
| Eukaryotic promoter | TATA box | 1 | 0.28 | 3.6 | .22 |
| Eukaryotic promoter | CAAT box | 1 | 1.25 | 0.8 | .70 |

ᵃ One-sided empirical *P* value from 200 sequences simulated under a first-order Markov model fit to each sequence. The smallest possible value is 1/201 ≈ .005.

### Real Chloroplast Genome
Every promoter element was more common in the 150 bp upstream of chloroplast genes than in random windows from the same genome (Table 3; Figure 2). Exact matches were rare but strongly enriched: exact −35 boxes were 2.5 times more common upstream of genes. Allowing 1 mismatch made the elements far more common in both groups, which shows how often near-matches occur by chance, but the upstream excess remained significant. A full promoter with at most 1 mismatch per box appeared upstream of 9 genes: *ndhE*, *ndhH*, *petL*, *petN*, *psbA*, *rps11*, *trnG*, *trnK* and *ycf4*. Only *trnK* had an exact full promoter.

**Table 3. Promoter Elements Upstream of Chloroplast Genes vs Random Genome Windows**

| Element | Upstream of genes (n = 128) | Random windows (n = 5,000) | Ratio | *P* valueᵃ |
|---|---|---|---|---|
| −10 box, exact | 14.1% | 8.9% | 1.58 | .03 |
| −35 box, exact | 8.6% | 3.4% | 2.50 | .004 |
| Full promoter, exact | 0.8% | 0.0% | — | .04 |
| −10 box, 1 mismatch | 85.2% | 74.0% | 1.15 | .002 |
| −35 box, 1 mismatch | 60.9% | 52.6% | 1.16 | .04 |
| Full promoter, 1 mismatch per box | 7.0% | 3.5% | 2.00 | .04 |

ᵃ One-sided; share of 2,000 random sets of 128 windows with at least the upstream share.

![Figure 2](figures/real_chloroplast_promoters.png)
**Figure 2. Promoter Elements in the *Arabidopsis thaliana* Chloroplast Genome.** Share of 150-bp windows containing each element, upstream of genes (blue) vs random genome windows (gray).

## Discussion

The tool reads FASTA files, locates regulatory motifs and accepts user-defined motifs for any organism. Two features set it apart from simple pattern matching. First, it searches both DNA strands. Regulatory proteins bind double-stranded DNA, so a motif on the reverse strand is just as real as one on the forward strand, and a forward-only search misses about half of all sites. Second, it tests whether a motif is found more often than chance would predict.

The synthetic results show why that second step matters. Long, specific motifs such as the 21-bp RE1 silencer element are essentially never found by chance, so even a single occurrence is meaningful. Short, degenerate motifs behave very differently: the Initiator pattern matched about once every 45 bp, and the planted TATA and GC boxes could not be distinguished from chance in a single 600-bp sequence.

The chloroplast results show the same principle working on real biology. No single upstream window is convincing on its own, since near-matches to TATAAT occur in about 3 of every 4 random windows. Across 128 genes, however, promoter elements were consistently overrepresented upstream of genes, matching the bacterial origin of chloroplast transcription. Finding a full promoter upstream of *psbA*, which encodes the D1 protein of photosystem II and has one of the most studied chloroplast promoters, is a useful positive check. This is the setting where motif scanning is most informative: testing for enrichment across many co-regulated sequences rather than calling individual sites.

### Limitations
This study has several limitations. First, the chloroplast analysis used gene starts as a stand-in for transcription start sites; true start sites lie at varying distances upstream, and some chloroplast genes are transcribed as part of longer operons or by a nuclear-encoded polymerase that uses different promoters. Second, the first-order Markov null model keeps dinucleotide composition but not longer-range structure, so it may underestimate how often some motifs appear by chance. Third, *P* values were not corrected for multiple testing across motifs. Fourth, the built-in library uses textbook consensus sequences, which miss weaker real binding sites; curated PWMs from databases such as JASPAR would improve sensitivity.

### Future Directions
Planned extensions include loading PWMs directly from JASPAR files, adding false discovery rate correction, testing positional enrichment relative to experimentally mapped transcription start sites, and applying the tool to larger bacterial genomes with curated promoter sets.

## Conclusions

The Genomic Pattern Recognition Tool accurately locates regulatory motifs on both DNA strands, supports custom motifs for any organism, and detects real promoter enrichment in a natural genome. Combining motif search with a check against chance matches helps separate meaningful regulatory signals from the many matches that short motifs produce by chance.

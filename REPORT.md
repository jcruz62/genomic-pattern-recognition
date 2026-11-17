# A Strand-Aware Tool for Detecting and Testing Enrichment of Regulatory Motifs in DNA Sequences

**Jade Cruz**
Rebuilt from a team project at the University of California, Santa Cruz (2024)
Original Investigation · Bioinformatics Software

---

## Key Points

**Question** Can a lightweight tool locate promoter, enhancer and silencer motifs in DNA sequences from any organism, and tell real signals apart from chance matches?

**Findings** On a synthetic test set of five 600-bp sequences with 10 planted regulatory sites, the tool recovered all 10 sites at the correct positions and strands. Planted enhancer and silencer sites were significantly enriched relative to a composition-matched null model (*P* ≤ .01), whereas the short Initiator motif matched 67 times across the 5 sequences, mostly by chance.

**Meaning** Searching for motifs is easy; deciding which matches matter is not. Pairing motif search with enrichment testing helps prevent short, degenerate motifs from being over-interpreted.

---

## Abstract

**Importance** Gene expression is controlled by short DNA elements such as promoters, enhancers and silencers. Finding these elements is a routine first step in genome annotation, but many regulatory motifs are short enough to occur by chance thousands of times in a genome.

**Objective** To build an open, reproducible tool that scans FASTA sequences for regulatory motifs on both DNA strands, supports user-defined motifs for any organism, and tests whether observed motif counts exceed chance expectation.

**Design, Setting, and Participants** A software development and validation study. The tool was rebuilt in Python from a 2024 team project and evaluated on synthetic sequences with known, planted regulatory sites.

**Exposures** Built-in motifs: TATA box, CAAT box, GC box, Initiator, cAMP response element (CRE), activator protein 1 (AP-1), E-box, repressor element 1 (RE1/NRSE), and bacterial −10 and −35 boxes. User-supplied motifs in International Union of Pure and Applied Chemistry (IUPAC) notation are also supported.

**Main Outcomes and Measures** Recovery of planted sites (position and strand); total matches per motif; and, for each sequence and motif, observed vs expected counts under a first-order Markov null model (200 simulated sequences), with one-sided empirical *P* values.

**Results** All 10 planted sites were recovered at their exact coordinates. Across the 5 sequences, the tool reported 88 matches, 67 (76%) of which were to the 7-bp Initiator motif. In the enhancer test sequence, CRE (observed, 1; expected, 0.01), AP-1 (2 vs 0.10) and E-box (2 vs 0.12) were each significantly enriched (*P* = .01). The RE1/NRSE silencer was enriched in the silencer test sequence (1 vs 0.00; *P* = .005). Single planted promoter elements were not significant on their own (TATA box, *P* = .22; GC box, *P* = .08), and the Initiator motif was not enriched in the background sequence (7 vs 9.72; *P* = .86).

**Conclusions and Relevance** The rebuilt tool accurately locates regulatory motifs on both strands and adds a statistical check against chance matches. Long, specific motifs can be detected in single sequences, whereas short promoter elements need many sequences or positional information to be interpreted with confidence.

---

## Introduction

Every cell in an organism carries the same DNA, yet different cells express very different genes. Much of that control comes from short regulatory elements. **Promoters** sit just upstream of a gene and recruit the machinery that starts transcription. **Enhancers** can lie far from the gene and boost transcription when bound by activating proteins. **Silencers** bind repressors and turn genes down. Finding these elements is one of the first steps in understanding how a genome is regulated.

Many regulatory elements can be described by a consensus sequence. A well-known example is the TATA box, about 25 to 30 bp upstream of many eukaryotic transcription start sites, and in bacteria the −10 (TATAAT) and −35 (TTGACA) boxes recognized by sigma factors. Because binding proteins tolerate some variation, consensus sequences are usually written in IUPAC notation, where a letter can stand for more than 1 base (for example, W = A or T). A richer description, the position weight matrix (PWM), assigns each base at each position a score based on how often it appears in known binding sites.

What makes motif searching tricky is chance. A 6-bp motif is expected to occur about once every 4096 bp on each strand of random sequence, so a single bacterial genome contains thousands of "TATAAT" matches that have nothing to do with transcription. Shorter or more degenerate motifs occur even more often. Base composition matters too: AT-rich sequence produces more TATA-like matches. A useful tool should therefore report not only where motifs occur, but also whether they occur more often than expected.

The original version of this tool was built as a team project in 2024. It scanned FASTA files for regulatory regions using pattern recognition, accepted user-specified motifs, and was extended from human sequences to other animals, organisms and bacteria. The original code was lost, so this study rebuilt the tool from scratch with 3 goals. First, reproduce the original functions. Second, add strand-aware searching and PWMs. Third, add statistical enrichment testing so results can be interpreted with appropriate caution.

## Methods

### Sequence Input
FASTA files with 1 or more records and wrapped lines were parsed into name and sequence pairs. Sequences were converted to upper case, and uracil (U) was converted to thymine (T), so DNA and RNA inputs are handled the same way.

### Motif Library
The built-in library contains 10 textbook consensus motifs (**Table 1**). Users can add motifs on the command line in the form `NAME=IUPAC:category`, which allows the tool to be used for any organism or regulatory factor.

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
To estimate how many matches would be expected by chance, a first-order Markov chain was fit to each input sequence. This model draws each base based on the base before it, so it keeps the sequence's base and dinucleotide composition, including features such as CpG depletion. For each sequence, 200 random sequences of the same length were generated from this model and scanned with the same motifs. For each motif, the expected count was the mean across simulated sequences, and the one-sided empirical *P* value was (1 + number of simulated sequences with at least as many matches as observed) / (1 + 200).

### Validation Data
A synthetic test set of five 600-bp sequences was generated with controlled guanine-cytosine (GC) content (40%-50%):
- **Eukaryotic promoter:** a GC box, CAAT box and TATA box at typical upstream spacing.
- **Enhancer region:** 1 CRE, 2 AP-1 sites and 1 E-box.
- **Silencer region:** 1 RE1/NRSE.
- **Bacterial promoter:** −35 and −10 boxes separated by 17 bp.
- **Background:** nothing planted.

The 10 planted sites served as ground truth.

### Software
The tool was written in Python 3 (NumPy and matplotlib) with no other dependencies. Seven unit tests (pytest) check FASTA parsing, reverse complements of ambiguous bases, IUPAC conversion, overlapping matches, reverse-strand coordinates, palindrome handling and PWM scoring. Code is in `src/genepattern/`.

## Results

### Detection Accuracy
All 10 planted sites were recovered at their exact coordinates. Across the 5 sequences, the tool reported 88 matches in total (**Figure**). Several of these were chance matches outside the planted sites. For example, the −10 box consensus (TATAAT) matched twice in the eukaryotic promoter sequence, and the TATA box consensus matched the planted bacterial −10 box, because the 2 motifs share the core TATA.

![Figure](figures/motif_map_synthetic.png)
**Figure.** Motif map of the synthetic test set. Each panel is 1 sequence; each row is 1 motif with at least 1 match; colors indicate motif category.

### Chance Matches From Short Motifs
The 7-bp Initiator motif (YYANWYY) accounted for 67 of the 88 matches (76%). Its expected count under the null model ranged from 8.6 to 13.1 per sequence, so most of these matches would be expected by chance. In the background sequence, where nothing was planted, the Initiator motif matched 7 times against an expectation of 9.72 (*P* = .86).

### Enrichment
Planted enhancer and silencer motifs were strongly enriched relative to the null model (**Table 2**). Planted promoter elements were not significant when tested in a single sequence, because short motifs such as the GC box (6 bp) and TATA box (8 bp, partly degenerate) are expected to appear by chance at rates that a single occurrence cannot exceed convincingly.

**Table 2. Enrichment of Planted Motifs in Their Test Sequences**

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

## Discussion

The rebuilt tool reproduced the main functions of the original project: reading FASTA files, locating regulatory motifs and accepting user-defined motifs for any organism. It also adds 2 things the original lacked. First, it searches both DNA strands. Regulatory proteins bind double-stranded DNA, so a motif on the reverse strand is just as real as one on the forward strand, and a forward-only search misses about half of all sites. Second, it tests whether a motif is found more often than chance would predict.

The enrichment results show why that second step matters. Long, specific motifs such as the 21-bp RE1 silencer element are essentially never found by chance, so even a single occurrence is meaningful. Short, degenerate motifs behave very differently. The Initiator pattern matched about once every 45 bp, and the planted TATA and GC boxes, though real, could not be distinguished from chance in a single 600-bp sequence. This matches a well-known challenge in regulatory genomics: short promoter elements are informative mainly in context, such as their position relative to the transcription start site, their spacing from other elements, or their enrichment across many co-regulated promoters.

Practical use follows from these results. To find candidate silencers or enhancer modules in a single region, the tool's enrichment *P* values are directly useful. To study core promoter elements, it is better to scan many promoters aligned on their transcription start sites and test for enrichment of a motif at a fixed position.

### Limitations
This study has several limitations. First, validation used synthetic sequences, which are simpler than real genomic DNA with its repeats, low-complexity regions and nonrandom composition. Second, the first-order Markov null model keeps dinucleotide composition but not longer-range structure, so it may underestimate how often some motifs appear by chance in real genomes. Third, enrichment *P* values are computed separately for each sequence and motif without correction for multiple testing. Fourth, the built-in library uses textbook consensus sequences, which miss weaker real binding sites; curated PWMs from databases such as JASPAR would improve sensitivity.

### Future Directions
Planned extensions include loading PWMs directly from JASPAR files, adding false discovery rate correction across motifs and sequences, supporting set-level enrichment across many promoters, and adding a positional test for motifs relative to annotated transcription start sites. Testing on real promoter sets with experimentally confirmed elements would provide a stronger benchmark than synthetic data.

## Conclusions

The rebuilt Genomic Pattern Recognition Tool accurately locates regulatory motifs on both DNA strands, supports custom motifs for any organism, and adds enrichment testing against a composition-matched null model. Combining motif search with a check against chance matches helps separate meaningful regulatory signals from the many matches that short motifs produce by chance.

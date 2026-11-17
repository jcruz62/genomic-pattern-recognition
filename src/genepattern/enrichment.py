"""
Is a motif found more often than chance would predict?

Counting hits alone is misleading: short or degenerate motifs (like CCAAT)
appear by chance all the time, and AT-rich sequences produce more TATA-like
matches. This module builds a null distribution by generating random
sequences that keep the composition of the real sequence, then compares.

Null model: a first-order Markov chain fit to the input sequence. Each base
is drawn based on the base before it, so dinucleotide frequencies (for
example, CpG depletion) are preserved on average.
"""

import numpy as np

from genepattern.motifs import find_iupac_hits

BASES = np.array(["A", "C", "G", "T"])
BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}


def fit_markov_chain(sequence, pseudocount=1.0):
    """
    Estimate starting probabilities and a 4x4 transition matrix
    P(next base | current base) from a sequence.
    """
    clean = [base for base in sequence if base in BASE_INDEX]
    start_counts = np.full(shape=4, fill_value=pseudocount)
    transition_counts = np.full(shape=(4, 4), fill_value=pseudocount)
    for base in clean:
        start_counts[BASE_INDEX[base]] += 1
    for current_base, next_base in zip(clean[:-1], clean[1:]):
        transition_counts[BASE_INDEX[current_base], BASE_INDEX[next_base]] += 1

    start_probabilities = start_counts / start_counts.sum()
    # Divide each row by its sum so each row is a probability distribution.
    transition_matrix = transition_counts / transition_counts.sum(axis=1, keepdims=True)
    return start_probabilities, transition_matrix


def sample_markov_sequence(length, start_probabilities, transition_matrix, random_generator):
    """Generate one random sequence of a given length from the Markov chain."""
    indices = np.empty(shape=length, dtype=int)
    indices[0] = random_generator.choice(a=4, p=start_probabilities)
    # Pre-draw uniform numbers, then pick the next base with the cumulative row.
    cumulative = np.cumsum(transition_matrix, axis=1)
    uniforms = random_generator.random(size=length)
    for position in range(1, length):
        row = cumulative[indices[position - 1]]
        indices[position] = min(int(np.searchsorted(a=row, v=uniforms[position])), 3)
    return "".join(BASES[indices])


def motif_enrichment(sequence, motifs, number_of_shuffles=200, random_seed=160):
    """
    For each motif: observed hits, mean hits in null sequences, the
    observed/expected ratio, and a one-sided empirical p-value for enrichment.

    p-value = (1 + number of null sequences with >= observed hits) / (1 + number_of_shuffles)
    The +1 keeps the p-value from ever being exactly 0.
    """
    random_generator = np.random.default_rng(seed=random_seed)
    start_probabilities, transition_matrix = fit_markov_chain(sequence=sequence)

    observed_counts = {motif.name: len(find_iupac_hits(sequence=sequence, motif=motif)) for motif in motifs}
    null_counts = {motif.name: [] for motif in motifs}

    for _ in range(number_of_shuffles):
        null_sequence = sample_markov_sequence(length=len(sequence),
                                               start_probabilities=start_probabilities,
                                               transition_matrix=transition_matrix,
                                               random_generator=random_generator)
        for motif in motifs:
            null_counts[motif.name].append(len(find_iupac_hits(sequence=null_sequence, motif=motif)))

    results = []
    for motif in motifs:
        null_array = np.array(null_counts[motif.name])
        observed = observed_counts[motif.name]
        expected = float(null_array.mean())
        p_value = (1 + int(np.sum(null_array >= observed))) / (1 + number_of_shuffles)
        results.append({
            "motif": motif.name,
            "category": motif.category,
            "observed": observed,
            "expected": round(expected, 2),
            "obs_to_exp": round(observed / expected, 2) if expected > 0 else float("inf"),
            "p_value": round(p_value, 4),
        })
    return results

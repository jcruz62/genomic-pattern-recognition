"""
Reading FASTA files and basic sequence helpers.

A FASTA file looks like:
    >sequence_name optional description
    ACGTACGTTTGACA...
    ACGT...            (sequence can wrap over many lines)
"""

from pathlib import Path

# Complement of every IUPAC nucleotide code (so reverse complements work for
# ambiguous motifs too, e.g. R = A/G pairs with Y = C/T).
COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "N": "N",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D",
}


def read_fasta(path):
    """
    Read a FASTA file and return a list of (name, sequence) pairs.

    Sequences are converted to upper case and "U" (RNA) is converted to "T",
    so DNA and RNA files are handled the same way.
    """
    records = []
    current_name = None
    current_chunks = []

    # Path(...).read_text() reads the whole file as one string.
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue                      # skip blank lines
        if line.startswith(">"):
            # A new record starts: save the previous one first.
            if current_name is not None:
                records.append((current_name, "".join(current_chunks)))
            # Keep only the first word after ">" as the name.
            current_name = line[1:].split()[0] if len(line) > 1 else f"sequence_{len(records) + 1}"
            current_chunks = []
        else:
            current_chunks.append(line.upper().replace("U", "T"))

    if current_name is not None:
        records.append((current_name, "".join(current_chunks)))

    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def reverse_complement(sequence):
    """Return the reverse complement (the other DNA strand, read 5' to 3')."""
    # reversed(...) walks the string backwards; .get(base, "N") handles odd characters.
    return "".join(COMPLEMENT.get(base, "N") for base in reversed(sequence))


def gc_content(sequence):
    """Share of G and C among unambiguous bases (A, C, G, T)."""
    counted = [base for base in sequence if base in "ACGT"]
    if not counted:
        return 0.0
    return sum(base in "GC" for base in counted) / len(counted)

"""
Module 2: Hydropathy Score Table
Project: Predicting Transmembrane Regions Using the Kyte-Doolittle Method

What this module does
---------------------
1. Stores the 20 Kyte-Doolittle hydropathy values in a dictionary.
2. Turns a cleaned protein sequence of length N into a NumPy array
   h = [h1, h2, ..., hN], where every hj is between -4.5 and +4.5.
3. Gives the mean hydropathy of a whole protein (used in Module 4's table).

Input:  a cleaned sequence string from Module 1, e.g. "MLELLPTAVEG..."
Output: a NumPy array of scores, passed to Module 3 (sliding window).

Reference: Kyte, J., & Doolittle, R. F. (1982). Journal of Molecular
Biology, 157(1), 105-132.
"""

import numpy as np

# Kyte-Doolittle hydropathy scale (1982).
# Positive = hydrophobic (likes the inside of the membrane)
# Negative = hydrophilic (likes water)
KD_SCALE = {
    "I": 4.5,   # Isoleucine     (most hydrophobic)
    "V": 4.2,   # Valine
    "L": 3.8,   # Leucine
    "F": 2.8,   # Phenylalanine
    "C": 2.5,   # Cysteine
    "M": 1.9,   # Methionine
    "A": 1.8,   # Alanine
    "G": -0.4,  # Glycine
    "T": -0.7,  # Threonine
    "S": -0.8,  # Serine
    "W": -0.9,  # Tryptophan
    "Y": -1.3,  # Tyrosine
    "P": -1.6,  # Proline
    "H": -3.2,  # Histidine
    "E": -3.5,  # Glutamic acid
    "Q": -3.5,  # Glutamine
    "D": -3.5,  # Aspartic acid
    "N": -3.5,  # Asparagine
    "K": -3.9,  # Lysine
    "R": -4.5,  # Arginine       (most hydrophilic)
}


def to_clean_string(data):
    """
    Turn whatever Module 1 gives us into one plain uppercase string.

    Accepts:
      - a string, even with spaces, newlines, lowercase or numbers
        ("mle llp\\ntav" -> "MLELLPTAV")
      - raw FASTA text with a ">" header line (the header is dropped)
      - a list or tuple of letters ["M", "L", "E"] or of lines ["MLE", "LLP"]
      - a string ending in "*" (stop symbol some files add)

    Letters that are not amino acids (X, B, Z ...) are kept, so that
    sequence_to_scores can report exactly where they are.
    """
    if isinstance(data, (list, tuple)):
        data = "".join(str(part) for part in data)
    elif not isinstance(data, str):
        raise TypeError(
            f"Expected a string or a list of letters, got {type(data).__name__}"
        )

    # Drop FASTA header lines if the raw file text was passed in
    lines = [line for line in data.splitlines() if not line.startswith(">")]
    text = "".join(lines)

    # Keep letters only: removes spaces, tabs, numbers and the "*" stop symbol
    return "".join(char for char in text if char.isalpha()).upper()


def get_score(amino_acid):
    """Return the Kyte-Doolittle score of one amino acid letter."""
    letter = amino_acid.upper()
    if letter not in KD_SCALE:
        raise ValueError(f"'{amino_acid}' is not one of the 20 standard amino acids")
    return KD_SCALE[letter]


def sequence_to_scores(sequence):
    """
    Map a protein sequence to its array of hydropathy scores.

    Example:
        sequence_to_scores("IVKLR") -> array([ 4.5,  4.2, -3.9,  3.8, -4.5])

    If the sequence still has a non-standard letter (X, B, Z, U ...),
    the function stops and says where it is. We do not skip it, because
    skipping would shift every position after it and the predicted TM
    regions would no longer line up with the UniProt positions.
    """
    sequence = to_clean_string(sequence)
    scores = np.zeros(len(sequence))

    for position, letter in enumerate(sequence):
        if letter not in KD_SCALE:
            raise ValueError(
                f"Unknown amino acid '{letter}' at position {position + 1}. "
                "Clean the sequence in Module 1 first."
            )
        scores[position] = KD_SCALE[letter]

    return scores


def mean_hydropathy(sequence):
    """
    Average hydropathy of the whole protein (also called the GRAVY score).
    Membrane proteins usually come out higher than soluble ones.
    """
    return float(np.mean(sequence_to_scores(sequence)))


def all_sequences_to_scores(sequences):
    """
    For when Module 1 returns a dictionary of proteins, e.g.
        {"P02945": "MLELLPTAV...", "P00698": "KVFGRCELA..."}

    Returns a dictionary with the same IDs and a score array for each:
        {"P02945": array([...]), "P00698": array([...])}
    """
    return {protein_id: sequence_to_scores(seq) for protein_id, seq in sequences.items()}


# Quick self-test: run "python hydropathy_scores.py"
if __name__ == "__main__":
    # The table has all 20 amino acids and stays inside [-4.5, +4.5]
    assert len(KD_SCALE) == 20
    assert min(KD_SCALE.values()) == -4.5
    assert max(KD_SCALE.values()) == 4.5

    # Same small example as in our explanation
    example = "IVKLR"
    h = sequence_to_scores(example)
    print("Sequence:", example)
    print("Scores:  ", h)
    assert list(h) == [4.5, 4.2, -3.9, 3.8, -4.5]

    # Messy inputs from Module 1 all give the same result
    assert list(sequence_to_scores("ivklr")) == list(h)
    assert list(sequence_to_scores(" iv kl\nr ")) == list(h)
    assert list(sequence_to_scores(["I", "V", "K", "L", "R"])) == list(h)
    assert list(sequence_to_scores(["IVK", "LR"])) == list(h)
    assert list(sequence_to_scores(">sp|TEST|demo protein\nIVK\nLR*")) == list(h)
    print("Cleaned:  ", to_clean_string(">header\n iv kl\n r* "))

    # Several proteins at once, as a dictionary
    results = all_sequences_to_scores({"A": "IVKLR", "B": "kkr"})
    print("Dict out: ", results)

    # Mean hydropathy of a very hydrophobic and a very hydrophilic stretch
    print("Mean of 'IIIIVVVVLLLL':", round(mean_hydropathy("IIIIVVVVLLLL"), 2))
    print("Mean of 'KKKRRRDDDEEE':", round(mean_hydropathy("KKKRRRDDDEEE"), 2))

    # A bad letter gives a clear error
    try:
        sequence_to_scores("IVXLR")
    except ValueError as error:
        print("Error check:", error)

    print("All tests passed.")
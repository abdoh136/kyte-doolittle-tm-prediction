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
    sequence = sequence.upper()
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

    # Lowercase input works too
    assert list(sequence_to_scores("ivklr")) == list(h)

    # Mean hydropathy of a very hydrophobic and a very hydrophilic stretch
    print("Mean of 'IIIIVVVVLLLL':", round(mean_hydropathy("IIIIVVVVLLLL"), 2))
    print("Mean of 'KKKRRRDDDEEE':", round(mean_hydropathy("KKKRRRDDDEEE"), 2))

    # A bad letter gives a clear error
    try:
        sequence_to_scores("IVXLR")
    except ValueError as error:
        print("Error check:", error)

    print("All tests passed.")
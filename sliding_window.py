"""
Module 3: Sliding-Window Hydropathy Analysis (NumPy)
Group 1 - Predicting Transmembrane Regions Using the Kyte-Doolittle Method

Computes the local average hydropathy along a protein chain.

For a window of size w = 2k + 1 (default w = 19, k = 9), the window mean
centred on residue i is:

    H_i = (1/w) * sum_{j = i-k}^{i+k} h_j

where h_j is the Kyte-Doolittle score of residue j (from Module 2).
The window moves one residue at a time. A full window only fits when
i - k >= 1 and i + k <= N, so for a protein of length N we get N - w + 1
values, centred on residues k+1 ... N-k (1-based, same numbering as UniProt).

Input : a protein sequence (string) or a dictionary {ID: sequence}
Output: positions (1-based residue numbers) and H values as NumPy arrays
"""

import numpy as np

from hydropathy_scores import sequence_to_scores  # Module 2

DEFAULT_WINDOW = 19        # w = 2k + 1, Kyte & Doolittle (1982) value for TM detection


def window_means(scores, window=DEFAULT_WINDOW):
    """
    Sliding-window mean of a hydropathy score array.

    Parameters
    ----------
    scores : array-like of float
        Per-residue hydropathy scores h = [h1, ..., hN].
    window : int
        Odd window size w = 2k + 1.

    Returns
    -------
    numpy.ndarray of length N - w + 1 (empty if N < w)
    """
    if window < 1 or window % 2 == 0:
        raise ValueError("window must be a positive odd number (w = 2k + 1)")

    h = np.asarray(scores, dtype=float)
    if len(h) < window:
        return np.array([])

    # Each output value is the sum of w neighbouring scores divided by w.
    # np.convolve with a box of w equal weights (1/w) does exactly this;
    # mode="valid" keeps only positions where the whole window fits.
    box = np.ones(window) / window
    return np.convolve(h, box, mode="valid")


def sliding_window_hydropathy(seq, window=DEFAULT_WINDOW):
    """
    Hydropathy profile of one protein.

    Parameters
    ----------
    seq : str
        Protein sequence (cleaned by Module 2's sequence_to_scores).
    window : int
        Odd window size (default 19).

    Returns
    -------
    positions : numpy.ndarray of int
        1-based residue number i at the centre of each window.
    H : numpy.ndarray of float
        Window mean H_i for each position.
    """
    scores = sequence_to_scores(seq)
    H = window_means(scores, window)

    k = window // 2
    positions = np.arange(k + 1, k + 1 + len(H))   # centres: k+1 ... N-k
    return positions, H


def hydropathy_profiles(proteins, window=DEFAULT_WINDOW):
    """
    Hydropathy profiles for several proteins.

    Parameters
    ----------
    proteins : dict
        {protein ID: sequence}, e.g. the output of Module 1.

    Returns
    -------
    dict
        {protein ID: (positions, H)}
    """
    return {pid: sliding_window_hydropathy(seq, window)
            for pid, seq in proteins.items()}


def window_means_loop(scores, window=DEFAULT_WINDOW):
    """
    Same calculation written as a plain loop over the formula.
    Used only to check that the NumPy version is correct.
    """
    k = window // 2
    h = list(scores)
    result = []
    for i in range(k, len(h) - k):              # 0-based centre index
        result.append(sum(h[i - k:i + k + 1]) / window)
    return np.array(result)


if __name__ == "__main__":
    # Small demo: hydrophobic stretch in the middle of a polar sequence
    demo = "MKDNERQS" + "LIVAFLLIVGALIFVLAVL" + "KDERNQSTKE"

    positions, H = sliding_window_hydropathy(demo)
    print(f"Sequence length: {len(demo)}")
    print(f"Number of windows: {len(H)}  (N - w + 1 = {len(demo) - 19 + 1})")
    print(f"First centre: {positions[0]}, last centre: {positions[-1]}")
    print(f"Max H = {H.max():.2f} at residue {positions[H.argmax()]}")
    print("Residues with H > 1.6:", positions[H > 1.6])

    # Check NumPy result against the plain-loop version of the formula
    scores = sequence_to_scores(demo)
    same = np.allclose(window_means(scores), window_means_loop(scores))
    print("NumPy result matches loop formula:", same)

    # Short sequence (N < w) gives empty arrays
    print("Short sequence:", sliding_window_hydropathy("MKV"))

    # Dictionary input
    profiles = hydropathy_profiles({"demo": demo, "short": "MKV"})
    for pid, (pos, h) in profiles.items():
        print(pid, "->", len(h), "windows")

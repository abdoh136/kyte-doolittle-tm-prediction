"""
Module 4 - Transmembrane Region Detection and Evaluation
Kyte & Doolittle (1982): a 19-residue window with mean hydropathy > +1.6
suggests a membrane-spanning segment.

Input from Module 3: an array H of window means.
  H[0] is the mean of residues 1..19, H[1] of residues 2..20, and so on.
  So H[idx] belongs to the window that starts at residue idx+1 (1-based)
  and its center residue is idx + 1 + k  (k = 9).

All residue positions in this module are 1-based (like UniProt).
"""

import numpy as np
import pandas as pd

THRESHOLD = 1.6
WINDOW = 19


# ---------------------------------------------------------------------------
# 1) Find predicted TM regions
# ---------------------------------------------------------------------------
def find_tm_regions(H, window=WINDOW, threshold=THRESHOLD, centers=None, seq_len=None):
    """
    Return a list of predicted TM regions as (start, end) tuples, 1-based,
    both ends included.

    H       : window means from Module 3
    centers : (optional) 1-based center residue of each value in H.
              Give this if Module 3 does NOT use the "valid" layout
              (H[0] = residues 1..19). Then indexing does not matter.
    seq_len : (optional) protein length, used to keep regions inside 1..N

    Steps:
      a) find windows whose mean is above the threshold
      b) turn each one into its full residue range [i-k, i+k]
      c) merge ranges that overlap
    """
    if isinstance(window, bool) or not isinstance(window, (int, np.integer)) or window < 1 or window % 2 == 0:
        raise ValueError("Expected a positive odd window size")
    if seq_len is not None and (not isinstance(seq_len, (int, np.integer)) or seq_len < 0):
        raise ValueError("Invalid sequence length")
    H = np.asarray(H, dtype=float)
    if H.ndim != 1 or np.isinf(H).any() or not np.isfinite(threshold):
        raise ValueError("Check window means and threshold")
    k = window // 2
    if centers is None:
        if seq_len is not None and len(H) != max(0, seq_len-window+1):
            raise ValueError("Expected valid windows or explicit centers")
        centers = np.arange(len(H)) + 1 + k
    centers = np.asarray(centers, dtype=float)
    if (centers.shape != H.shape or not np.isfinite(centers).all()
            or (centers < 1).any() or (centers != np.floor(centers)).any()
            or (seq_len is not None and (centers > seq_len).any())):
        raise ValueError("Check length and 1-based center positions")

    # a) windows above the threshold (NaN values are ignored)
    above = np.where(H > threshold)[0]
    if len(above) == 0:
        return []

    # b) full residue range of each window, clipped to the protein
    last = seq_len if seq_len is not None else int(centers.max()) + k
    ranges = [(max(1, int(centers[i]) - k), min(last, int(centers[i]) + k))
              for i in above]

    ranges.sort()  # Explicit centers may arrive in any order.
    merged = [list(ranges[0])]
    for start, end in ranges[1:]:
        last = merged[-1]
        if start <= last[1]:  # Require a shared residue.
            last[1] = max(last[1], end)
        else:
            merged.append([start, end])

    return [tuple(r) for r in merged]


# ---------------------------------------------------------------------------
# 2) Compare with known regions
# ---------------------------------------------------------------------------
def overlaps(a, b):
    """True if two (start, end) regions share at least one residue."""
    return a[0] <= b[1] and b[0] <= a[1]


def evaluate(predicted, known):
    """
    A predicted region is correct if it overlaps a known TM region.

    sensitivity     = known regions that were found / total known regions
    false_positives = predicted regions that overlap no known region
    """
    detected_known = [k for k in known if any(overlaps(k, p) for p in predicted)]
    false_pos = [p for p in predicted if not any(overlaps(p, k) for k in known)]

    sensitivity = len(detected_known) / len(known) if known else None  # no known TM -> not defined

    return {
        "n_known": len(known),
        "n_predicted": len(predicted),
        "n_detected": len(detected_known),
        "sensitivity": sensitivity,
        "false_positives": len(false_pos),
        "false_positive_regions": false_pos,
    }


# ---------------------------------------------------------------------------
# 3) Put everything in a table
# ---------------------------------------------------------------------------
def analyze_protein(protein_id, h, H, known, window=WINDOW, threshold=THRESHOLD,
                    centers=None):
    """
    h       : per-residue scores (Module 2)
    H       : window means (Module 3)
    known   : list of known TM regions from UniProt, e.g. [(10, 32), (45, 67)]
    centers : optional, see find_tm_regions
    Returns one row (dict) for the results table.
    """
    h = np.asarray(h, dtype=float)
    H = np.asarray(H, dtype=float)
    if h.ndim != 1 or not len(h) or not np.isfinite(h).all():
        raise ValueError("Expected nonempty, finite residue scores")
    known = [tuple(pair) for pair in known]
    if any(not (isinstance(a, (int, np.integer)) and isinstance(b, (int, np.integer))
                and 1 <= a <= b <= len(h)) for a,b in known):
        raise ValueError("Invalid reference interval")
    if H.size and np.isnan(H).all():
        raise ValueError("No valid window means")
    predicted = find_tm_regions(H, window, threshold, centers=centers, seq_len=len(h))
    metrics = evaluate(predicted, known)
    return {
        "protein_id": protein_id,
        "length": len(h),
        "mean_hydropathy": round(float(np.mean(h)), 3),   # GRAVY score
        "max_window_mean": round(float(np.nanmax(H)), 3) if H.size else None,
        "predicted_regions": predicted,
        "known_regions": known,
        **{k: v for k, v in metrics.items() if k != "false_positive_regions"},
    }


def results_table(rows):
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    from run_real_data import main
    main()

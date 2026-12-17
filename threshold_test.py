"""
Extra test for Discussion section 4.3: effect of the threshold.

Runs the pipeline on bacteriorhodopsin (P02945) with thresholds
1.6, 1.4 and 1.2 and prints how many known helices are found and
which predicted regions merge together.

Uses Module 2 (hydropathy_scores), Module 3 (sliding_window) and
Module 4 (tm_detection). Run with:  python threshold_test.py
"""

import pandas as pd

from sliding_window import sliding_window_hydropathy   # Module 3
from tm_detection import find_tm_regions, evaluate      # Module 4

PROTEIN = "P02945"
THRESHOLDS = [1.6, 1.4, 1.2]


def read_sequence(path, protein_id):
    """Return the sequence of one protein from a FASTA file."""
    sequence, reading = "", False
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                reading = protein_id in line
            elif reading:
                sequence += line
    return sequence


seq = read_sequence("data/proteins.fasta", PROTEIN)
known_table = pd.read_csv("data/known_tm.csv")
rows = known_table[known_table.protein_id == PROTEIN]
known = list(zip(rows.start, rows.end))

positions, H = sliding_window_hydropathy(seq)

results = []
for t in THRESHOLDS:
    predicted = find_tm_regions(H, threshold=t, centers=positions, seq_len=len(seq))
    m = evaluate(predicted, known)
    # A predicted region that overlaps 2 or more known helices = merged helices
    merged = sum(1 for p in predicted
                 if sum(1 for k in known if p[0] <= k[1] and k[0] <= p[1]) >= 2)
    results.append({
        "threshold": t,
        "predicted_regions": m["n_predicted"],
        "known_detected": f'{m["n_detected"]}/{m["n_known"]}',
        "sensitivity": round(m["sensitivity"], 2),
        "false_positives": m["false_positives"],
        "merged_regions": merged,
        "regions": predicted,
    })

table = pd.DataFrame(results)
print(table.to_string(index=False))
table.to_csv("threshold_test_results.csv", index=False)

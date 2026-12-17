"""
Connects all five modules and produces the final figure.
Project: Predicting Transmembrane Regions Using the Kyte-Doolittle Method
"""

import pandas as pd
import matplotlib.pyplot as plt

from protein_sequence_reading_cleaning import read_fasta                # Module 1
from hydropathy_scores import mean_hydropathy                           # Module 2
from sliding_window import sliding_window_hydropathy                    # Module 3
from tm_detection import find_tm_regions, evaluate                      # Module 4
from visualization import plot_profile, plot_comparison              # Module 5


def known_regions(table, protein_id):
    """The UniProt regions of one protein, as [start, end] pairs."""
    rows = table[table['protein_id'] == protein_id]
    regions = []
    for start, end in zip(rows['start'], rows['end']):
        regions.append([int(start), int(end)])
    return regions


sequences = read_fasta('data/proteins.fasta')
reference = pd.read_csv('data/known_tm.csv')

names = []
means = []
counts = []
panels = []

for protein_id in sequences:
    sequence = sequences[protein_id]

    positions, averages = sliding_window_hydropathy(sequence)              # Modules 2+3
    predicted = find_tm_regions(averages, seq_len=len(sequence))           # Module 4
    known = known_regions(reference, protein_id)
    metrics = evaluate(predicted, [tuple(r) for r in known])

    panels.append([positions, averages, predicted, known, protein_id])
    names.append(protein_id)
    means.append(round(mean_hydropathy(sequence), 3))
    counts.append(len(predicted))

    print(protein_id, '| length', len(sequence))
    print('  predicted:', predicted)
    print('  known:    ', known)
    print('  detected %d/%d, sensitivity %s, false positives %d'
          % (metrics['n_detected'], metrics['n_known'],
             metrics['sensitivity'], metrics['false_positives']))

fig = plt.figure(figsize=(9, 11))
for i in range(len(panels)):
    plt.subplot(3, 1, i + 1)
    plot_profile(panels[i][0], panels[i][1], panels[i][2], panels[i][3], panels[i][4])
plt.subplot(3, 1, 3)
plot_comparison(names, means, counts)
plt.tight_layout()
fig.savefig('hydropathy_figure.png')
print('\nFigure saved as hydropathy_figure.png')

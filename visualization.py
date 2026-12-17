"""
Module 5: Visualization
Project: Predicting Transmembrane Regions Using the Kyte-Doolittle Method

Draws the hydropathy profile of each protein with the +1.6 threshold line,
the predicted TM regions and the known UniProt regions, plus a bar chart
comparing the proteins.

Input (from the other modules):
    positions  : residue numbers, 1-based centres  (Module 3)
    averages   : window means H_i                  (Module 3)
    predicted  : list of (start, end) pairs        (Module 4)
    known      : list of [start, end] pairs        (UniProt, via Module 4)
    mean value : mean hydropathy of the protein    (Module 2)

Reference: Kyte & Doolittle (1982), J. Mol. Biol. 157:105-132.
"""

import matplotlib.pyplot as plt

THRESHOLD = 1.6    # same value as Module 4
Y_PREDICTED = -3.4  # height of the predicted bars
Y_KNOWN = -4.0      # height of the known bars


def plot_profile(positions, averages, predicted, known, title):
    """Draw the hydropathy profile of one protein."""

    # the profile
    plt.plot(positions, averages, color='blue', label='Hydropathy')

    # the +1.6 threshold line (a line between two points)
    plt.plot([positions[0], positions[-1]], [THRESHOLD, THRESHOLD],
             color='red', linestyle='--', label='Threshold +1.6')

    # our predicted TM regions, as thick bars
    for i in range(len(predicted)):
        start = predicted[i][0]
        end = predicted[i][1]
        if i == 0:
            plt.plot([start, end], [Y_PREDICTED, Y_PREDICTED],
                     color='orange', linewidth=6, label='Predicted TM')
        else:
            plt.plot([start, end], [Y_PREDICTED, Y_PREDICTED],
                     color='orange', linewidth=6)

    # the known TM regions from UniProt, drawn just below
    for i in range(len(known)):
        start = known[i][0]
        end = known[i][1]
        if i == 0:
            plt.plot([start, end], [Y_KNOWN, Y_KNOWN],
                     color='green', linewidth=6, label='Known TM (UniProt)')
        else:
            plt.plot([start, end], [Y_KNOWN, Y_KNOWN],
                     color='green', linewidth=6)

    plt.title(title)
    plt.xlabel('Residue position')
    plt.ylabel('Mean hydropathy')
    plt.ylim(-4.5, 4.5)
    plt.grid(True)
    plt.legend(loc='upper right', fontsize=8)


def plot_comparison(names, means, counts):
    """Bar chart: mean hydropathy of each protein."""

    plt.bar(names, means, color='blue', width=0.4)

    # write the number of predicted regions next to each bar
    for i in range(len(names)):
        if means[i] >= 0:
            height = means[i] + 0.05
        else:
            height = means[i] - 0.15
        plt.text(i, height, str(counts[i]) + ' predicted region(s)',
                 ha='center', fontsize=9)

    plt.title('Mean hydropathy per protein')
    plt.ylabel('Mean hydropathy')
    plt.ylim(min(means) - 0.5, max(means) + 0.5)
    plt.grid(True)


# Quick self-test: run "python visualization.py"
# The real figure is produced by make_figure.py, which feeds this module
# with the output of Modules 1-4.
if __name__ == '__main__':
    positions = [10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
    averages = [-1.0, -0.5, 0.4, 1.3, 2.0, 2.4, 2.1, 1.2, 0.2, -0.6, -1.1]

    plt.subplot(2, 1, 1)
    plot_profile(positions, averages, [[6, 24]], [[8, 22]], 'Self-test')

    plt.subplot(2, 1, 2)
    plot_comparison(['test A', 'test B'], [0.4, -0.9], [1, 0])

    plt.tight_layout()
    plt.savefig('visualization_selftest.png')
    print('Self-test figure saved as visualization_selftest.png')

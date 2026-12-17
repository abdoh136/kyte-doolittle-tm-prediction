# Predicting Transmembrane Regions Using the Kyte–Doolittle Method

INF112 Programming II, Gebze Technical University, Bioengineering Department. Group 1.

This project predicts which parts of a protein cross the cell membrane, using only the amino-acid sequence. It follows the method of Kyte and Doolittle (1982): every amino acid gets a hydropathy score, the scores are averaged over a 19-residue sliding window, and any window with a mean above +1.6 is marked as a possible transmembrane (TM) region. The predictions are then compared with the known TM regions in UniProt.

## Group members and modules

| Module | File | Group member |
| --- | --- | --- |
| 1. Sequence reading and cleaning | `protein_sequence_reading_cleaning.py` | Duru Bircan Akgün |
| 2. Hydropathy scores | `hydropathy_scores.py` | Abdullah Adnan Saeed Radman Abdullah |
| 3. Sliding window | `sliding_window.py` | Salma Osama Mousa Al-Sharif |
| 4. TM region detection and evaluation | `tm_detection.py` | Gülcan Alpat |
| 5. Visualization | `visualization.py` | Başak Aksu |

`make_figure.py` connects the five modules and runs the whole analysis.

## Method

Module 2 maps a sequence of length N to the array of Kyte–Doolittle scores

h = [h1, h2, ..., hN], where each hj is between −4.5 (arginine) and +4.5 (isoleucine).

Module 3 computes the mean score in a window of w = 2k + 1 = 19 residues (k = 9), centred on residue i:

H_i = (1/19) · Σ h_j, for j = i − 9 ... i + 9

The window moves one residue at a time, so a protein of length N gives N − 18 values, centred on residues 10 to N − 9.

Module 4 keeps the windows with H_i > +1.6, extends each one to the residues it covers, [i − 9, i + 9], and merges windows that overlap into one predicted region. A known region counts as detected if a predicted region shares at least one residue with it.

Sensitivity = detected known TM regions / total known TM regions

False positives = predicted regions that overlap no known TM region

## Data

All data is in the `data` folder.

- `data/proteins.fasta`: the two protein sequences, from UniProt. Bacteriorhodopsin from Halobacterium salinarum (P02945, 262 residues) is the membrane protein. Human hemoglobin subunit beta (P68871, 147 residues) is the soluble negative control.
- `data/known_tm.csv`: the seven known TM regions of bacteriorhodopsin, from the transmembrane annotations of its UniProt entry (https://www.uniprot.org/uniprotkb/P02945).

## How to run

Install the packages (Python 3):

    pip install -r requirements.txt

Run the full analysis:

    python make_figure.py

This prints the predicted and known regions with the metrics for each protein and saves the figure as `hydropathy_figure.png`.

Each module can also be tested on its own:

    python hydropathy_scores.py
    python sliding_window.py
    python visualization.py
    python -m unittest test_protein_sequence_reading_cleaning
    python -m unittest test_module4

`threshold_test.py` repeats the detection for bacteriorhodopsin with thresholds of +1.6, +1.4 and +1.2 and saves the table as `threshold_test_results.csv`:

    python threshold_test.py

`run_real_data.py` runs Module 4 alone on the same data and writes `tm_results_generated.csv`. `tm_results.csv` is the expected output that `test_module4.py` compares against.

## Results

For bacteriorhodopsin, the method predicted five TM regions: 24–42, 57–79, 119–140, 148–171 and 218–238. All five overlap a known region, so there were no false positives, and five of the seven known regions were found (sensitivity 71%). The regions at 93–109 and 186–204 were missed, because their window means stayed below +1.6. For hemoglobin, the highest window mean was 0.995, so no region was predicted, which is the expected result for a soluble protein.

We also tested lower thresholds with `threshold_test.py` (written by Salma Osama Mousa Al Sharif). A lower threshold finds every known helix, but neighbouring helices merge into one predicted region:

| Threshold | Predicted regions | Known helices found | Sensitivity | False positives | Merged regions |
| --- | --- | --- | --- | --- | --- |
| +1.6 | 5 | 5 of 7 | 0.71 | 0 | 0 |
| +1.4 | 6 | 7 of 7 | 1.00 | 0 | 1 |
| +1.2 | 5 | 7 of 7 | 1.00 | 0 | 2 |

![Hydropathy profiles](hydropathy_figure.png)

## Requirements

NumPy, pandas and Matplotlib (listed in `requirements.txt`). Module 1 uses only the Python standard library.

## Reference

Kyte, J., & Doolittle, R. F. (1982). A simple method for displaying the hydropathic character of a protein. Journal of Molecular Biology, 157(1), 105–132. https://doi.org/10.1016/0022-2836(82)90515-0

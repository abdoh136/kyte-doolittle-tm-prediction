"""Reproduce the two supplied examples without installing a plotting package."""
from pathlib import Path
import pandas as pd
from tm_detection import analyze_protein, results_table, WINDOW

ROOT = Path(__file__).resolve().parent
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
      "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
      "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}


def read_fasta(path):
    seqs = {}
    pid = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        if line.startswith(">"):
            parts = line[1:].split("|")
            pid = parts[1] if len(parts)>1 else parts[0].strip().split(" ")[0]
            if not pid or pid in seqs:
                raise ValueError("Missing or duplicate protein ID")
            seqs[pid] = ""
        else:
            residues = "".join(line.upper().split())
            if pid is None or set(residues)-KD.keys():
                raise ValueError("Invalid FASTA sequence")
            seqs[pid] += residues
    if not seqs or not all(seqs.values()):
        raise ValueError("Empty input")
    return seqs

def calculate():
    seqs = read_fasta(ROOT / "data/proteins.fasta")
    refs = pd.read_csv(ROOT / "data/known_tm.csv")
    if set(seqs) != {"P02945", "P68871"} or set(refs.protein_id) != {"P02945"}:
        raise ValueError("Expected the supplied reference and negative control")
    rows = []
    for pid, seq in seqs.items():
        g = refs[refs.protein_id == pid]
        known = list(zip(g.start, g.end))
        h = [KD[a] for a in seq]
        # Scores have one decimal place. Sum in tenths to avoid threshold drift.
        scores = [round(x*10) for x in h]
        H = [sum(scores[i:i+WINDOW])/(10*WINDOW) for i in range(len(h)-WINDOW+1)]
        rows.append(analyze_protein(pid,h,H,known))
    return results_table(rows)

def main():
    table = calculate()
    print(table.to_string(index=False))
    output = ROOT / "tm_results_generated.csv"
    table.to_csv(output,index=False)
    print(output)

if __name__ == "__main__":
    main()

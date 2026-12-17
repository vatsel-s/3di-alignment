import csv
import time
from pathlib import Path

from alignment import score_matrix, align_sequences, get_alignment
from evaluation import chains_from_name, load_reference, aligned_pairs, qc
from matrix_3di import MATRIX_3DI
from matrix_blosum62 import MATRIX_BLOSUM62
from protein_conversion import convert_to_3di

BENCHMARK_DIR = Path(__file__).resolve().parent / "STRA_EVAL"
RESULTS_FILE = Path(__file__).resolve().parent / "results" / "tuning.csv"
SETS = ['SISY-pairwise', 'RIPC']

GAPS = [-2, -4, -6, -8, -10, -12, -16, -20]           # gap penalties tried for 3Di only and for amino acids only
WEIGHTS = [0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3]               # amino acid weight tried for 3Di + amino acids
COMBINED_GAPS = [-2, -4, -6, -8, -10, -14, -18, -22, -30]   # total gap penalty tried for 3Di + amino acids

# score tables, residue ids and reference for every pair in a set (these don't depend on the settings, so build them once)
def load_pairs(set_name):
    pairs = []
    for line in open(BENCHMARK_DIR / set_name / "pairs.lst"):
        name1, name2 = line.split()
        di1, aa1, ids1 = convert_to_3di(BENCHMARK_DIR / set_name / "PDB" / f"{name1}.pdb", chains_from_name(name1))
        di2, aa2, ids2 = convert_to_3di(BENCHMARK_DIR / set_name / "PDB" / f"{name2}.pdb", chains_from_name(name2))
        reference = load_reference(BENCHMARK_DIR / set_name / "REFAL" / f"{name1}-{name2}.xml")
        pairs.append((score_matrix(di1, di2, MATRIX_3DI), score_matrix(aa1, aa2, MATRIX_BLOSUM62), ids1, ids2, reference))
    return pairs

# mean Qc over all pairs when scoring with weight_3di * 3Di + weight_aa * BLOSUM62 and the given gap penalty
def mean_qc(pairs, weight_3di, weight_aa, gap):
    scores = []
    for table_3di, table_aa, ids1, ids2, reference in pairs:
        path = get_alignment(*align_sequences(weight_3di * table_3di + weight_aa * table_aa, gap))
        scores.append(qc(aligned_pairs(path, ids1, ids2), reference))
    return sum(scores) / len(scores)

# try every setting on both sets and save the mean Qc of each to results/tuning.csv
def main():
    RESULTS_FILE.parent.mkdir(exist_ok=True)
    rows = []
    for set_name in SETS:
        start = time.time()
        pairs = load_pairs(set_name)
        for gap in GAPS:
            rows.append([set_name, '3Di', 0, gap, mean_qc(pairs, 1, 0, gap)])
            rows.append([set_name, 'AA', 1, gap, mean_qc(pairs, 0, 1, gap)])
            print(f"{set_name} gap {gap}: 3Di {rows[-2][4]:.2f}  AA {rows[-1][4]:.2f}", flush=True)
        for weight in WEIGHTS:
            for gap in COMBINED_GAPS:
                rows.append([set_name, '3Di+AA', weight, gap, mean_qc(pairs, 1, weight, gap)])
                print(f"{set_name} weight {weight} gap {gap}: 3Di+AA {rows[-1][4]:.2f}", flush=True)
        print(f"{set_name} done in {time.time() - start:.0f}s", flush=True)

    with open(RESULTS_FILE, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['set', 'method', 'weight_aa', 'gap', 'mean_qc'])
        writer.writerows(rows)
    print(f"saved {RESULTS_FILE}")

if __name__ == "__main__":
    main()

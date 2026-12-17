import time
import urllib.request
from pathlib import Path

from alignment import align, alignment_strings
from evaluation import chains_from_name, load_reference, aligned_pairs, qc, best_possible_qc
from protein_conversion import convert_to_3di

STRUCTURE_DIR = Path(__file__).resolve().parent / "structures"
BENCHMARK_DIR = Path(__file__).resolve().parent / "STRA_EVAL"

# download a structure from RCSB into structures/ (only the first time) and return its path
def download_pdb(pdb_id):
    pdb_id = pdb_id.upper()
    path = STRUCTURE_DIR / f"{pdb_id}.cif"
    if(not path.exists()):
        STRUCTURE_DIR.mkdir(exist_ok=True)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif", path)
    return path

# read 'PDBID' or 'PDBID CHAIN' from the user
def ask_protein(prompt):
    parts = input(prompt).split()
    chain = None
    if(len(parts) > 1):
        chain = parts[1]
    return parts[0], chain

SETS = ['SISY-pairwise', 'RIPC']
METHODS = ['3Di', 'AA', '3Di+AA', '3Di circular', 'AA circular', '3Di+AA circular']

# ask for two PDB IDs and print their 3Di alignment (scored with 3Di + amino acids)
def align_two_proteins():
    pdb1, chain1 = ask_protein("First PDB ID (optionally followed by a chain, e.g. 4HHB A): ")
    pdb2, chain2 = ask_protein("Second PDB ID (optionally followed by a chain): ")
    di1, aa1, ids1 = convert_to_3di(download_pdb(pdb1), chain1)
    di2, aa2, ids2 = convert_to_3di(download_pdb(pdb2), chain2)

    path = align('3Di+AA', di1, aa1, di2, aa2)
    output1, output2 = alignment_strings(path, di1, di2)
    print(output1)
    print(output2)

# align every pair in a benchmark set with each method, print Qc and running time
def run_benchmark(set_name):
    scores = {}
    seconds = {}
    crosses = []
    best_linear = []
    best_circular = []
    for method in METHODS:
        scores[method] = []
        seconds[method] = 0
    for line in open(BENCHMARK_DIR / set_name / "pairs.lst"):
        name1, name2 = line.split()
        di1, aa1, ids1 = convert_to_3di(BENCHMARK_DIR / set_name / "PDB" / f"{name1}.pdb", chains_from_name(name1))
        di2, aa2, ids2 = convert_to_3di(BENCHMARK_DIR / set_name / "PDB" / f"{name2}.pdb", chains_from_name(name2))
        reference = load_reference(BENCHMARK_DIR / set_name / "REFAL" / f"{name1}-{name2}.xml")
        # the reference crosses if no order-keeping alignment can get all of it (e.g. a circular permutation)
        best_linear.append(best_possible_qc(reference, ids1, ids2, False))
        best_circular.append(best_possible_qc(reference, ids1, ids2, True))
        crosses.append(best_linear[-1] < 100)

        line_out = f"{name1}-{name2}".ljust(22)
        for method in METHODS:
            start = time.time()
            path = align(method, di1, aa1, di2, aa2)
            seconds[method] += time.time() - start

            score = qc(aligned_pairs(path, ids1, ids2), reference)
            scores[method].append(score)
            line_out += f"{method} {score:6.2f}   "
        print(line_out)

    print(f"\n{set_name}: {len(crosses)} pairs, {sum(crosses)} where the reference crosses (e.g. circular permutations)")
    print(f"  {'method':16} {'all':>6} {'crossing':>9} {'others':>7}   time per pair")
    for method in METHODS:
        crossing = []
        others = []
        for k in range(len(crosses)):
            if(crosses[k]):
                crossing.append(scores[method][k])
            else:
                others.append(scores[method][k])
        mean_all = sum(scores[method]) / len(scores[method])
        mean_crossing = sum(crossing) / max(len(crossing), 1)
        mean_others = sum(others) / max(len(others), 1)
        per_pair = seconds[method] / len(scores[method])
        print(f"  {method:16} {mean_all:6.2f} {mean_crossing:9.2f} {mean_others:7.2f}   {per_pair:.3f}s")
    linear_limit = []
    circular_limit = []
    for k in range(len(crosses)):
        if(crosses[k]):
            linear_limit.append(best_linear[k])
            circular_limit.append(best_circular[k])
    print(f"  best possible on crossing pairs: {sum(linear_limit) / max(len(linear_limit), 1):.2f} keeping order, "
          f"{sum(circular_limit) / max(len(circular_limit), 1):.2f} with one circular cut\n")

# cut every benchmark protein and rejoin it (an artificial circular permutation), align it to the original, linear vs circular
def run_permutation_benchmark():
    molecules = []
    for set_name in SETS:
        for line in open(BENCHMARK_DIR / set_name / "pairs.lst"):
            for name in line.split():
                if((set_name, name) not in molecules):
                    molecules.append((set_name, name))

    cuts = [0, 0.25, 0.5, 0.75]
    methods = ['3Di+AA', '3Di+AA circular']
    print(f"{len(molecules)} proteins, each cut at {cuts} of its length (0 = not permuted)")
    print(f"  {'cut':>5} " + ''.join(f"{method:>18} {'time':>7}" for method in methods))
    for cut in cuts:
        line_out = f"  {cut:5.2f} "
        for method in methods:
            scores = []
            seconds = 0
            for set_name, name in molecules:
                di, aa, ids = convert_to_3di(BENCHMARK_DIR / set_name / "PDB" / f"{name}.pdb", chains_from_name(name))
                k = int(cut * len(di))
                truth = [set()]
                for residue in ids:
                    truth[0].add((residue, residue))
                start = time.time()
                path = align(method, di, aa, di[k:] + di[:k], aa[k:] + aa[:k])
                seconds += time.time() - start
                scores.append(qc(aligned_pairs(path, ids, ids[k:] + ids[:k]), truth))
            line_out += f"{sum(scores) / len(scores):18.2f} {seconds / len(scores):6.3f}s"
        print(line_out)

# choose between the benchmarks and aligning two proteins
def main():
    choice = input("Type 'b' for the SISY/RIPC benchmark, 'c' for the circular permutation test, or press Enter to align two PDB IDs: ")
    if(choice.strip() == 'b'):
        for set_name in SETS:
            run_benchmark(set_name)
    elif(choice.strip() == 'c'):
        run_permutation_benchmark()
    else:
        align_two_proteins()

if __name__ == "__main__":
    main()

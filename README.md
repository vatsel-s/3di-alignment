# 3Di structural alignment

Align two protein structures by turning each one into a string of 3Di letters (Foldseek's structural alphabet, computed with `mini3di`) and running Smith-Waterman local alignment on those strings. Scores can come from 3Di alone, amino acids alone (BLOSUM62), or both combined. A circular mode lets the alignment wrap around, so it can find circular permutations. Accuracy is measured against the SISY and RIPC reference alignments.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Running

**Web app**

```bash
streamlit run app.py
```

Opens at http://localhost:8501. Pick an example pair, enter two PDB IDs (with optional chains), or upload `.pdb` / `.cif` files. Then choose a method and adjust the gap penalty and amino-acid weight. The app shows the alignment, a 3D superposition of the aligned residues, and the benchmark tuning plots. Structures are downloaded from RCSB into `structures/`, so you need internet access.

**Command line**

```bash
python run_alignment.py
```

- Press Enter to align two PDB IDs (e.g. `4HHB A` and `4HHB B`).
- Type `b` to run the SISY / RIPC benchmark with every method.
- Type `c` to run the circular-permutation test.

**Parameter tuning**

```bash
python tuning.py        # grid search, writes results/tuning.csv
python plot_tuning.py   # writes results/tuning_gaps.png and results/tuning_heatmap.png
```

## Benchmark data

The benchmark (`b`, `c`), `tuning.py`, and the app's circular-permutation example need the SISY and RIPC sets in `STRA_EVAL/`. That folder is gitignored, so you have to add it yourself:

```
STRA_EVAL/
  SISY-pairwise/  pairs.lst  PDB/  REFAL/
  RIPC/           pairs.lst  PDB/  REFAL/
```

## Files

| File | What it does |
|---|---|
| `protein_conversion.py` | Reads a chain from a PDB/mmCIF file. Returns its 3Di string, its amino-acid string, and the residue ID behind each letter. |
| `matrix_3di.py` | The 3Di substitution matrix. |
| `matrix_blosum62.py` | The BLOSUM62 amino-acid substitution matrix. |
| `alignment.py` | Smith-Waterman local alignment with a linear gap penalty. Methods: `3Di`, `AA`, `3Di+AA`, and a `circular` variant of each. |
| `evaluation.py` | Parses reference alignments. Computes Qc, the % of reference residue pairs that the alignment recovers. |
| `run_alignment.py` | The command-line entry point: align two proteins, run the benchmark, or run the permutation test. |
| `tuning.py` | Grid search over gap penalty and amino-acid weight. |
| `plot_tuning.py` | Plots the tuning results. |
| `app.py` | The Streamlit frontend. |
| `.streamlit/config.toml` | The app's theme. |
| `results/` | Saved tuning results and plots. |

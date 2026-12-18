# 3Di structural alignment

Align two protein structures by turning each one into a string of 3Di letters (Foldseek's structural alphabet, computed with `mini3di`) and running Smith-Waterman local alignment on those strings. Scores can come from 3Di alone, amino acids alone (BLOSUM62), or both combined. A circular mode lets the alignment wrap around, so it can find circular permutations. Accuracy is measured against the SISY and RIPC reference alignments.

## Goal

- Proteins with very different sequences can still have the same 3D shape. Sequence alignment often misses these relationships.
- Structural alignment finds them, but it is usually slower and more complex than sequence alignment.
- Foldseek [1] showed that a structure can be written as a sequence of 3Di letters, one per residue, which describe the local 3D environment. Two structures can then be compared with ordinary sequence-alignment methods.
- This project tests that idea with a simple setup: Smith–Waterman local alignment [2] on 3Di strings, amino-acid strings (BLOSUM62 [3]), or both combined.
- We measure how well each option recovers hand-curated reference alignments from the SISY and RIPC benchmarks [4], and tune the gap penalty and amino-acid weight.
- RIPC includes circular permutations, where the same parts of a protein appear in a different order. Standard alignment cannot handle these, so we also test a circular version of the alignment.

## References

1. van Kempen M, et al. Fast and accurate protein structure search with Foldseek. *Nat Biotechnol* 42, 243–246 (2024).
2. Smith TF, Waterman MS. Identification of common molecular subsequences. *J Mol Biol* 147, 195–197 (1981).
3. Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. *PNAS* 89, 10915–10919 (1992).
4. Mayr G, Domingues FS, Lackner P. Comparative analysis of protein structure alignments. *BMC Struct Biol* 7, 50 (2007).
5. mini3di: a NumPy port of the Foldseek 3Di encoder. https://github.com/althonos/mini3di
6. Cock PJA, et al. Biopython: freely available Python tools for computational molecular biology. *Bioinformatics* 25, 1422–1423 (2009).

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

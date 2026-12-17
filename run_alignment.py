import urllib.request
from pathlib import Path

from alignment import align_sequences, get_best_sequence, scoring_3di
from protein_conversion import convert_to_3di

STRUCTURE_DIR = Path(__file__).resolve().parent / "structures"

def download_pdb(pdb_id):
    pdb_id = pdb_id.upper()
    path = STRUCTURE_DIR / f"{pdb_id}.cif"
    if not path.exists():
        STRUCTURE_DIR.mkdir(exist_ok=True)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif", path)
    return path


def get_3di(pdb_id, chain_id=None):
    return convert_to_3di(download_pdb(pdb_id), chain_id)


def ask_protein(prompt):
    parts = input(prompt).split()
    return parts[0], (parts[1] if len(parts) > 1 else None)


def main():
    pdb1, chain1 = ask_protein("First PDB ID (optionally followed by a chain, e.g. 4HHB A): ")
    pdb2, chain2 = ask_protein("Second PDB ID (optionally followed by a chain): ")

    di1 = get_3di(pdb1, chain1)
    di2 = get_3di(pdb2, chain2)

    backpointer, best_pos = align_sequences(di1, di2, scoring_3di)
    out1, out2 = get_best_sequence(di1, di2, backpointer, best_pos)
    print(out1)
    print(out2)


if __name__ == "__main__":
    main()

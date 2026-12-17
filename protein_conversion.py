import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Data.PDBData import protein_letters_3to1_extended
import mini3di

from matrix_blosum62 import ALPHABET as ALPHABET_AA

ENCODER = mini3di.Encoder()

# 3Di string and amino acid string of one chain, plus the (chain, number, insertion code) of the residue behind each letter
def chain_to_3di(chain):
    residues = []
    for res in chain:
        # amino acids with a CA atom, incl. modified ones like selenomethionine (skips water, ligands, ions)
        if(is_aa(res, standard=False) and 'CA' in res):
            residues.append(res)

    ca = np.full((len(residues), 3), np.nan, dtype=np.float32)
    cb = np.full((len(residues), 3), np.nan, dtype=np.float32)
    n = np.full((len(residues), 3), np.nan, dtype=np.float32)
    c = np.full((len(residues), 3), np.nan, dtype=np.float32)
    seq_aa = ''
    residue_ids = []
    for i in range(len(residues)):
        res = residues[i]
        ca[i] = res['CA'].coord
        if('CB' in res):
            cb[i] = res['CB'].coord
        if('N' in res):
            n[i] = res['N'].coord
        if('C' in res):
            c[i] = res['C'].coord
        # modified residues map to their parent amino acid (selenomethionine MSE -> M), anything unknown is X
        aa = protein_letters_3to1_extended.get(res.get_resname(), 'X')
        if(aa not in ALPHABET_AA):
            aa = 'X'
        seq_aa += aa
        residue_ids.append((chain.id, res.id[1], res.id[2].strip()))

    states = ENCODER.encode_atoms(ca, cb, n, c)
    return ENCODER.build_sequence(states), seq_aa, residue_ids

# 3Di string, amino acid string and residue ids of a .pdb/.cif file, chains like "A" or "KL" are joined in file order (default: first chain)
def convert_to_3di(path, chains=None):
    if(str(path).endswith('.cif')):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    model = parser.get_structure('s', path)[0]
    if(chains is None):
        chains = next(iter(model)).id

    seq_3di = ''
    seq_aa = ''
    residue_ids = []
    for chain in model:
        if(chain.id not in chains):
            continue
        chain_3di, chain_aa, chain_ids = chain_to_3di(chain)
        seq_3di += chain_3di
        seq_aa += chain_aa
        residue_ids += chain_ids
    return seq_3di, seq_aa, residue_ids

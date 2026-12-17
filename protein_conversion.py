import numpy as np
from Bio.PDB import MMCIFParser
import mini3di

_ENCODER = mini3di.Encoder()


def convert_to_3di(path, chain_id=None):
    model = MMCIFParser(QUIET=True).get_structure("s", path)[0]
    chain = model[chain_id] if chain_id else next(iter(model))

    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    coords = {name: np.full((len(residues), 3), np.nan, dtype=np.float32)
              for name in ("CA", "CB", "N", "C")}
    for i, res in enumerate(residues):
        for name, arr in coords.items():
            if name in res:
                arr[i] = res[name].coord

    states = _ENCODER.encode_atoms(coords["CA"], coords["CB"], coords["N"], coords["C"])
    return _ENCODER.build_sequence(states)

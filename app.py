import tempfile
from pathlib import Path

import numpy as np
import py3Dmol
import streamlit as st
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Superimposer, Select

from alignment import score_matrix, align_sequences, get_alignment, unwrap_circular
from matrix_3di import MATRIX_3DI
from matrix_blosum62 import MATRIX_BLOSUM62
from protein_conversion import convert_to_3di
from run_alignment import download_pdb

RESULTS_DIR = Path(__file__).resolve().parent / "results"
COLOR_1 = '#257de0'
COLOR_2 = '#f47230'

# defaults from the SISY tuning: gap for each method, amino acid weight for the combined one
# (3Di + AA uses gap -10 rather than the Qc-best -4, which makes long gappy alignments on some pairs)
DEFAULTS = {'3Di + amino acids': (-10, 1.0), '3Di only': (-8, 0.0), 'Amino acids only': (-6, 1.0)}

st.set_page_config(page_title="3Di structural alignment", layout="wide")

# 3Di string, amino acid string and residue ids of a file (cached so sliders don't re-run mini3di)
@st.cache_data(show_spinner=False)
def convert(path, chain):
    return convert_to_3di(path, chain)

# residue id (chain, number, insertion code) -> Biopython residue, for the chains we aligned
def residue_lookup(path, chains):
    if(str(path).endswith('.cif')):
        model = MMCIFParser(QUIET=True).get_structure('s', path)[0]
    else:
        model = PDBParser(QUIET=True).get_structure('s', path)[0]
    lookup = {}
    for chain in model:
        if(chain.id in chains):
            for res in chain:
                lookup[(chain.id, res.id[1], res.id[2].strip())] = res
    return model, lookup

# save an uploaded file to a temp path, use a local file path as is, or download a PDB ID, and return the path
def get_path(source, pdb_id, upload):
    if(source == 'PDB ID'):
        if(Path(pdb_id.strip()).is_file()):
            return pdb_id.strip()
        return str(download_pdb(pdb_id.strip()))
    suffix = '.cif' if upload.name.endswith('.cif') else '.pdb'
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix)
    tmp.write(upload.getvalue())
    tmp.close()
    return tmp.name

# total alignment score along the path
def path_score(path, scores, gap):
    total = 0
    for i, j in path:
        if(i is None or j is None):
            total += gap
        else:
            total += scores[i][j]
    return total

# score of a protein against itself along the diagonal, used to normalise the alignment score to 0-1
def self_score(di, aa, weight_3di, weight_aa):
    total = 0
    for k in range(len(di)):
        total += weight_3di * MATRIX_3DI[di[k], di[k]] + weight_aa * MATRIX_BLOSUM62[aa[k], aa[k]]
    return total

# coloured, monospace alignment view in blocks of 60 columns
def alignment_html(path, di1, aa1, di2, aa2, ids1, ids2):
    cells = []
    for i, j in path:
        cells.append((i, j))
    rows = []
    for start in range(0, len(cells), 60):
        block = cells[start:start + 60]
        lines = {'3Di 1': '', 'match': '', '3Di 2': '', 'AA 1': '', 'AA 2': ''}
        for i, j in block:
            c1 = di1[i] if i is not None else '-'
            c2 = di2[j] if j is not None else '-'
            a1 = aa1[i] if i is not None else '-'
            a2 = aa2[j] if j is not None else '-'
            if(i is None or j is None):
                style, mark = 'color:#9c9c9c', ' '
            elif(c1 == c2):
                style, mark = f'background:{COLOR_1};color:white', '|'
            elif(MATRIX_3DI[c1, c2] > 0):
                style, mark = 'background:#cce3fd;color:#191919', ':'
            else:
                style, mark = 'color:#191919', ' '
            lines['3Di 1'] += f'<span style="{style}">{c1}</span>'
            lines['3Di 2'] += f'<span style="{style}">{c2}</span>'
            lines['match'] += mark
            aa_style = 'font-weight:700;color:#191919' if (a1 == a2 and a1 != '-') else 'color:#666666'
            lines['AA 1'] += f'<span style="{aa_style}">{a1}</span>'
            lines['AA 2'] += f'<span style="{aa_style}">{a2}</span>'
        first1 = next((ids1[i] for i, j in block if i is not None), None)
        first2 = next((ids2[j] for i, j in block if j is not None), None)
        label1 = f"{first1[0]}:{first1[1]}" if first1 else ''
        label2 = f"{first2[0]}:{first2[1]}" if first2 else ''
        rows.append(
            f"<div style='margin-bottom:14px'>"
            f"<div><span class='lab'>3Di  P1 {label1:>8}</span>{lines['3Di 1']}</div>"
            f"<div><span class='lab'></span>{lines['match']}</div>"
            f"<div><span class='lab'>3Di  P2 {label2:>8}</span>{lines['3Di 2']}</div>"
            f"<div><span class='lab'>AA   P1</span>{lines['AA 1']}</div>"
            f"<div><span class='lab'>AA   P2</span>{lines['AA 2']}</div></div>")
    return ("<style>.aln{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px;white-space:pre;line-height:1.45;"
            "overflow-x:auto;padding:4px 2px}.aln span{border-radius:2px}"
            ".lab{display:inline-block;width:150px;color:#8a8f98;font-size:12px}</style>"
            "<div class='aln'>" + ''.join(rows) + "</div>")

# superimpose protein 2 onto protein 1 using the aligned CA atoms, return RMSD and both structures as PDB text
def superimpose(path1, chains1, path2, chains2, pairs):
    model1, lookup1 = residue_lookup(path1, chains1)
    model2, lookup2 = residue_lookup(path2, chains2)
    fixed = []
    moving = []
    for r1, r2 in pairs:
        if(r1 in lookup1 and r2 in lookup2 and 'CA' in lookup1[r1] and 'CA' in lookup2[r2]):
            fixed.append(lookup1[r1]['CA'])
            moving.append(lookup2[r2]['CA'])
    if(len(fixed) < 3):
        return None, None, None
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    sup.apply(list(model2.get_atoms()))
    return sup.rms, to_pdb_text(model1, chains1), to_pdb_text(model2, chains2)

class ChainSelect(Select):
    def __init__(self, chains):
        self.chains = chains
    def accept_chain(self, chain):
        return chain.id in self.chains
    def accept_residue(self, residue):
        return residue.id[0] == ' ' or residue.id[0].startswith('H_') and 'CA' in residue

# write the chosen chains of a model as PDB text for the 3D viewer
def to_pdb_text(model, chains):
    io = PDBIO()
    io.set_structure(model)
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix='.pdb', mode='w')
    tmp.close()
    io.save(tmp.name, ChainSelect(chains))
    return open(tmp.name).read()

# py3Dmol view: protein 1 blue, protein 2 orange, aligned residues solid, the rest faded
def structure_view(pdb1, pdb2, aligned1, aligned2):
    view = py3Dmol.view(width=900, height=520)
    view.addModel(pdb1, 'pdb')
    view.addModel(pdb2, 'pdb')
    view.setStyle({'model': 0}, {'cartoon': {'color': '#cce3fd', 'opacity': 0.55}})
    view.setStyle({'model': 1}, {'cartoon': {'color': '#fbd0b8', 'opacity': 0.55}})
    for chain, nums in aligned1.items():
        view.addStyle({'model': 0, 'chain': chain, 'resi': nums}, {'cartoon': {'color': COLOR_1}})
    for chain, nums in aligned2.items():
        view.addStyle({'model': 1, 'chain': chain, 'resi': nums}, {'cartoon': {'color': COLOR_2}})
    view.zoomTo()
    view.setBackgroundColor('white')
    return view._make_html()


# ---------------------------------------------------------------- page

# name -> (protein 1, chains 1, protein 2, chains 2, circular on?)
EXAMPLES = {
    'Myoglobin vs phycocyanin (distant globin fold)': ('1MBN', '', '1CPC', 'A', False),
    'Hemoglobin α vs β': ('4HHB', 'A', '4HHB', 'B', False),
    'Tenascin FN3 vs titin Ig (β-sandwiches)': ('1TEN', 'A', '1TIT', 'A', False),
    'Ubiquitin vs NEDD8': ('1UBQ', 'A', '1NDD', 'A', False),
}
# the circular permutation is inside one domain of prophytepsin, so this example needs the benchmark's domain files
RIPC_PDB = Path(__file__).resolve().parent / "STRA_EVAL" / "RIPC" / "PDB"
if((RIPC_PDB / "d1nkla_.pdb").exists()):
    EXAMPLES['NK-lysin vs prophytepsin domain (circular permutation)'] = (
        f"STRA_EVAL/RIPC/PDB/d1nkla_.pdb", 'A', f"STRA_EVAL/RIPC/PDB/d1qdma1.pdb", 'A', True)
EXAMPLES['Custom'] = ('', '', '', '', False)

st.markdown("""
<style>
.block-container {padding-top: 2.2rem; max-width: 1300px;}
h1 {font-weight: 700; letter-spacing: -0.02em; margin-bottom: 0 !important;}
.subtitle {color: #5f6570; font-size: 1.02rem; margin: 0.2rem 0 0.9rem 0;}
.tag {display: inline-block; padding: 2px 10px; margin: 0 6px 6px 0; border-radius: 999px;
      background: #eef4fd; color: #1b64be; font-size: 0.8rem; font-weight: 600;}
.tag.orange {background: #fdf0e8; color: #b4501c;}
div[data-testid="stMetric"] {background: #f5f7fa; border: 1px solid #e3e7ee; border-radius: 10px; padding: 10px 14px;}
div[data-testid="stMetricLabel"] p {color: #5f6570; font-size: 0.8rem;}
.key {display: inline-flex; align-items: center; gap: 6px; margin-right: 16px; color: #5f6570; font-size: 0.82rem;}
.swatch {width: 14px; height: 14px; border-radius: 3px; display: inline-block;}
section[data-testid="stSidebar"] h3 {font-size: 0.85rem; text-transform: uppercase; letter-spacing: 0.06em; color: #5f6570;}
</style>
""", unsafe_allow_html=True)

with st.sidebar:
    st.markdown("### Proteins")
    source = st.segmented_control("Input", ['PDB ID', 'Upload files'], default='PDB ID', label_visibility='collapsed')
    if(source == 'Upload files'):
        upload1 = st.file_uploader("Protein 1 (.pdb / .cif)", type=['pdb', 'cif', 'ent'])
        upload2 = st.file_uploader("Protein 2 (.pdb / .cif)", type=['pdb', 'cif', 'ent'])
        pdb1 = pdb2 = ''
        defaults = ('', '', '', '', False)
    else:
        example = st.selectbox("Example pair", list(EXAMPLES.keys()))
        defaults = EXAMPLES[example]
        upload1 = upload2 = None
        col_a, col_b = st.columns(2)
        pdb1 = col_a.text_input("Protein 1", defaults[0], key=f"p1_{example}", placeholder="e.g. 1MBN")
        pdb2 = col_b.text_input("Protein 2", defaults[2], key=f"p2_{example}", placeholder="e.g. 1CPC")
    col_c, col_d = st.columns(2)
    chain1 = col_c.text_input("Chain(s) 1", defaults[1], key=f"c1_{defaults}", help="e.g. A or KL; empty = first chain")
    chain2 = col_d.text_input("Chain(s) 2", defaults[3], key=f"c2_{defaults}", help="e.g. A or KL; empty = first chain")

    st.markdown("### Scoring")
    method = st.selectbox("Method", list(DEFAULTS.keys()))
    default_gap, default_weight = DEFAULTS[method]
    gap = st.slider("Gap penalty", -30, -1, default_gap, key=f"gap_{method}")
    weight_aa = default_weight
    if(method == '3Di + amino acids'):
        weight_aa = st.slider("Amino acid weight w", 0.0, 3.0, default_weight, 0.25, key="weight",
                              help="score = 3Di + w × BLOSUM62")
    circular = st.toggle("Circular permutation", value=defaults[4], key=f"circ_{defaults}", help="Lets the alignment wrap from the end of protein 2 back to its start")
    st.caption("Defaults come from tuning on the SISY benchmark.")
    run = st.button("Align", type="primary", use_container_width=True, icon=":material/join_inner:")

st.title("3Di structural alignment")
st.markdown("<div class='subtitle'>Smith-Waterman on Foldseek's 3Di structural alphabet, optionally combined with BLOSUM62 amino acid scores.</div>",
            unsafe_allow_html=True)
tags = f"<span class='tag'>{method}</span><span class='tag'>gap {gap}</span>"
if(method == '3Di + amino acids'):
    tags += f"<span class='tag'>w = {weight_aa:g}</span>"
if(circular):
    tags += "<span class='tag orange'>circular</span>"
st.markdown(tags, unsafe_allow_html=True)

align_tab, benchmark_tab = st.tabs(["Align two proteins", "Benchmark results"])

with align_tab:
    ready = (source != 'Upload files' and pdb1 and pdb2) or (source == 'Upload files' and upload1 and upload2)
    if(not ready):
        st.info("Pick two proteins in the sidebar.", icon=":material/arrow_back:")
    elif(run or 'ran' in st.session_state):
        st.session_state['ran'] = True
        try:
            with st.spinner("Converting structures to 3Di..."):
                path1 = get_path(source, pdb1, upload1)
                path2 = get_path(source, pdb2, upload2)
                di1, aa1, ids1 = convert(path1, chain1.strip() or None)
                di2, aa2, ids2 = convert(path2, chain2.strip() or None)
        except Exception as error:
            st.error(f"Could not load the structures: {error}")
            st.stop()

        weight_3di = 0.0 if method == 'Amino acids only' else 1.0
        if(method == '3Di only'):
            weight_aa = 0.0
        with st.spinner("Aligning..."):
            scores = weight_3di * score_matrix(di1, di2, MATRIX_3DI) + weight_aa * score_matrix(aa1, aa2, MATRIX_BLOSUM62)
            table = scores
            if(circular):
                table = np.concatenate((scores, scores), axis=1)
            path = get_alignment(*align_sequences(table, gap))
            if(circular):
                path = unwrap_circular(path, len(di2))

        pairs = []
        same_3di = 0
        same_aa = 0
        for i, j in path:
            if(i is not None and j is not None):
                pairs.append((ids1[i], ids2[j]))
                same_3di += di1[i] == di2[j]
                same_aa += aa1[i] == aa2[j]
        score = path_score(path, scores, gap)
        similarity = score / max(min(self_score(di1, aa1, weight_3di, weight_aa), self_score(di2, aa2, weight_3di, weight_aa)), 1e-9)
        rmsd, pdb_text1, pdb_text2 = superimpose(path1, set(r[0] for r in ids1), path2, set(r[0] for r in ids2), pairs)

        m = st.columns(6)
        m[0].metric("Lengths", f"{len(di1)} / {len(di2)}")
        m[1].metric("Aligned pairs", len(pairs))
        m[2].metric("3Di identity", f"{100 * same_3di / max(len(pairs), 1):.0f}%")
        m[3].metric("AA identity", f"{100 * same_aa / max(len(pairs), 1):.0f}%")
        m[4].metric("Similarity", f"{similarity:.2f}", help="alignment score / self-score of the smaller protein (1 = as good as aligning to itself)")
        m[5].metric("CA RMSD", f"{rmsd:.2f} Å" if rmsd is not None else "n/a", help="after superimposing on the aligned residues")

        st.write("")
        with st.container(border=True):
            head, key = st.columns([1, 1.4])
            head.markdown("**Superimposed structures**")
            key.markdown(f"<div style='text-align:right'>"
                         f"<span class='key'><span class='swatch' style='background:{COLOR_1}'></span>{pdb1 or 'protein 1'} aligned</span>"
                         f"<span class='key'><span class='swatch' style='background:{COLOR_2}'></span>{pdb2 or 'protein 2'} aligned</span>"
                         f"<span class='key'><span class='swatch' style='background:#dfe3ea'></span>unaligned</span></div>",
                         unsafe_allow_html=True)
            if(pdb_text1):
                aligned1 = {}
                aligned2 = {}
                for r1, r2 in pairs:
                    aligned1.setdefault(r1[0], []).append(r1[1])
                    aligned2.setdefault(r2[0], []).append(r2[1])
                st.iframe(structure_view(pdb_text1, pdb_text2, aligned1, aligned2), height=540)
                st.caption("Drag to rotate · scroll to zoom · protein 2 is superimposed onto protein 1 using the aligned CA atoms")
            else:
                st.warning("Too few aligned residues to superimpose.")

        with st.container(border=True):
            head, key = st.columns([1, 1.4])
            head.markdown("**Alignment**")
            key.markdown(f"<div style='text-align:right'>"
                         f"<span class='key'><span class='swatch' style='background:{COLOR_1}'></span>same 3Di letter</span>"
                         f"<span class='key'><span class='swatch' style='background:#cce3fd'></span>similar 3Di</span>"
                         f"<span class='key'><b style='color:#191919'>A</b> same amino acid</span></div>",
                         unsafe_allow_html=True)
            st.markdown(alignment_html(path, di1, aa1, di2, aa2, ids1, ids2), unsafe_allow_html=True)
    else:
        st.info("Press **Align** in the sidebar.", icon=":material/arrow_back:")

with benchmark_tab:
    st.markdown("Mean Qc = % of the expert reference residue pairs (SISY / RIPC benchmark) that the alignment reproduces.")
    with st.container(border=True):
        st.markdown("**Gap penalty tuning**")
        if((RESULTS_DIR / "tuning_gaps.png").exists()):
            st.image(str(RESULTS_DIR / "tuning_gaps.png"))
    with st.container(border=True):
        st.markdown("**3Di + amino acid weight × gap**")
        if((RESULTS_DIR / "tuning_heatmap.png").exists()):
            st.image(str(RESULTS_DIR / "tuning_heatmap.png"))
    st.caption("Regenerate with `python tuning.py` then `python plot_tuning.py`.")

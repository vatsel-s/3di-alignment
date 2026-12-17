import numpy as np

from matrix_3di import MATRIX_3DI
from matrix_blosum62 import MATRIX_BLOSUM62

GAP_3DI = -10   # gap penalty for 3Di
GAP_AA = -8     # gap penalty for amino acids
WEIGHT_AA = 1   # combined score = 3Di score + WEIGHT_AA * BLOSUM62 score

# table of how well residue i of seq1 matches residue j of seq2, looked up in a substitution matrix
def score_matrix(seq1, seq2, matrix):
    scores = np.zeros((len(seq1), len(seq2)))
    for i in range(len(seq1)):
        for j in range(len(seq2)):
            scores[i][j] = matrix[seq1[i], seq2[j]]
    return scores

# score table and gap penalty for a method: '3Di', 'AA' (amino acids) or '3Di+AA' (both added together)
def method_scores(method, di1, aa1, di2, aa2):
    if(method == '3Di'):
        return score_matrix(di1, di2, MATRIX_3DI), GAP_3DI
    if(method == 'AA'):
        return score_matrix(aa1, aa2, MATRIX_BLOSUM62), GAP_AA
    scores = score_matrix(di1, di2, MATRIX_3DI) + WEIGHT_AA * score_matrix(aa1, aa2, MATRIX_BLOSUM62)
    return scores, GAP_3DI + WEIGHT_AA * GAP_AA

# align two proteins with a method, ' circular' on the end lets the alignment wrap from the end of protein 2 back to its start
def align(method, di1, aa1, di2, aa2):
    circular = method.endswith(' circular')
    scores, gap = method_scores(method.replace(' circular', ''), di1, aa1, di2, aa2)
    if(circular):
        scores = np.concatenate((scores, scores), axis=1)
    path = get_alignment(*align_sequences(scores, gap))
    if(circular):
        path = unwrap_circular(path, len(di2))
    return path

# map positions in the doubled protein 2 back to the real one, a residue already used becomes a gap
def unwrap_circular(path, len2):
    used = set()
    new_path = []
    for i, j in path:
        if(j is not None):
            j = j % len2
            if(j in used):
                j = None
            else:
                used.add(j)
        if(i is not None or j is not None):
            new_path.append((i, j))
    return new_path

# Smith-Waterman: fill the DP table, return the backpointers and where the best score is
def align_sequences(scores, gap):
    arr = np.zeros((len(scores) + 1, len(scores[0]) + 1))
    backpointer = np.zeros((len(scores) + 1, len(scores[0]) + 1))
    best_pos = (0, 0)
    best_score = 0
    for i in range(1, len(scores) + 1):
        for j in range(1, len(scores[0]) + 1):
            up = arr[i - 1][j] + gap
            diag = arr[i - 1][j - 1] + scores[i - 1][j - 1]
            left = arr[i][j - 1] + gap
            max_score = max(0, up, diag, left)

            arr[i][j] = max_score
            if(max_score > best_score):
                best_pos = (i, j)
                best_score = max_score
            if(max_score == 0):
                backpointer[i][j] = 0
            elif(max_score == up):
                backpointer[i][j] = 1
            elif(max_score == diag):
                backpointer[i][j] = 2
            else:
                backpointer[i][j] = 3
    return backpointer, best_pos

# follow the backpointers from best_pos, return the aligned positions (i, j), None on one side means a gap
def get_alignment(backpointer, best_pos):
    ind1 = best_pos[0]
    ind2 = best_pos[1]
    path = []
    while(backpointer[ind1][ind2] != 0):
        if(backpointer[ind1][ind2] == 1):
            ind1 -= 1
            path.append((ind1, None))
        elif(backpointer[ind1][ind2] == 2):
            ind1 -= 1
            ind2 -= 1
            path.append((ind1, ind2))
        else:
            ind2 -= 1
            path.append((None, ind2))
    return path[::-1]

# turn aligned positions back into two printable strings with '-' for gaps
def alignment_strings(path, seq1, seq2):
    output1 = ''
    output2 = ''
    for i, j in path:
        if(i is None):
            output1 += '-'
        else:
            output1 += seq1[i]
        if(j is None):
            output2 += '-'
        else:
            output2 += seq2[j]
    return output1, output2

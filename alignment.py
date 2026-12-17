import numpy as np

from matrix_3di import MATRIX_3DI

GAP = -10

def scoring_3di(a, b):
    if a == ' ' or b == ' ':
        return GAP
    return MATRIX_3DI[a, b]

def align_sequences(seq1, seq2, scoring):
    arr = np.zeros((len(seq1) + 1, len(seq2) + 1))
    backpointer = np.zeros((len(seq1) + 1, len(seq2) + 1))
    best_pos = (0, 0)
    best_score = 0
    for i in range(1, len(seq1) + 1):
        for j in range(1, len(seq2) + 1):
            a1 = seq1[i - 1]
            a2 = seq2[j - 1]
            max_score = max(arr[i - 1][j] + scoring(a1, ' '), arr[i][j])
            max_score = max(max_score, arr[i][j-1] + scoring(' ', a2))
            max_score = max(max_score, arr[i - 1][j - 1] + scoring(a1, a2))

            arr[i][j] = max_score
            if(max_score > best_score):
                best_pos = (i, j)
                best_score = max_score
            if(max_score == 0):
                backpointer[i][j] = 0
            elif(max_score == arr[i - 1][j] + scoring(' ', a2)):
                backpointer[i][j] = 1
            elif(max_score == arr[i-1][j-1] + scoring(a1, a2)):
                backpointer[i][j] = 2
            else:
                backpointer[i][j] = 3
    return backpointer, best_pos

def get_best_sequence(seq1, seq2, backpointer, best_pos):
    ind1 = best_pos[0]
    ind2 = best_pos[1]
    output1 = ' '
    output2 = ' '
    while(backpointer[ind1][ind2] != 0):
        if(backpointer[ind1][ind2] == 1):
            ind1 -= 1
            output1 += seq1[ind1]
            output2 += '-'
        elif(backpointer[ind1][ind2] == 2):
            ind1 -= 1
            ind2 -= 1
            output1 += seq1[ind1]
            output2 += seq2[ind2]
        else:
            ind2 -= 1
            output1 += '-'
            output2 += seq2[ind2]
    output1 = output1[::-1]
    output2 = output2[::-1]
    return output1, output2


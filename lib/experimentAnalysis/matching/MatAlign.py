'''
Beirnaert C, Meysman P, Vu TN, Hermans N, Apers S, et al. (2018) speaq 2.0:
A complete workflow for high-throughput 1D NMR spectra processing and quantification.
PLOS Computational Biology 14(3): e1006018. https://doi.org/10.1371/journal.pcbi.1006018

Python Code.
Credits: Christian Schleberger 2020
'''

import numpy as np

def calc_distance_matrix(peaks):
    d_matrix = np.zeros((len(peaks), len(peaks)), dtype=np.float64)
    for x in range(0, len(peaks)):
        for y in range(0, len(peaks)):
            d_matrix[x, y] = np.abs(peaks[x]-peaks[y])

    return d_matrix


def pointers(di, ho, ve):

    if di >= ho and di>=ve:
        return 'D'
    elif ho >= ve:
        return 'H'
    else:
        return 'V'


def align_row(row_a, row_b, alpha=0.75, t_match=1.6):
    gap_penalty = 0

    def match(d1, d2, alpha=0.75, t_match=1.6):
        if np.abs(d1-d2) <= t_match:
            m_score = alpha / (np.abs(d1-d2)+alpha)
        else:
            m_score = 0
        return m_score

    n = len(row_a) + 1
    m = len(row_b) + 1
    m_matrix = np.zeros((m, n), dtype=np.float64)
    p_matrix = np.zeros((m, n), dtype=str)

    for i in range(0, m):
        m_matrix[i, 0] = i * gap_penalty
        p_matrix[i, 0] = "V"
    for j in range(0, n):
        m_matrix[0, j] = j * gap_penalty
        p_matrix[0, j] = "H"

    p_matrix[0, 0] = 0

    for i in range(1, m):
        for j in range(1, n):
            di = m_matrix[i-1, j-1] + match(row_a[j-1], row_b[i-1], alpha=alpha, t_match=t_match)
            ho = m_matrix[i, j-1] + gap_penalty
            ve = m_matrix[i-1, j] + gap_penalty
            m_matrix[i, j] = max(di, ho, ve)
            p_matrix[i, j] = pointers(di, ho, ve)

    return np.max(m_matrix)


def get_init_alignment(peaks_a, peaks_b, alpha=0.75, t_match=1.6):
    d_matrix_a = calc_distance_matrix(peaks_a)
    d_matrix_b = calc_distance_matrix(peaks_b)
    s_matrix = np.zeros((len(d_matrix_a), len(d_matrix_b)), dtype=np.float64)
    for i in range(0, len(d_matrix_a)):
        for j in range(0, len(d_matrix_b)):
            s_matrix[i, j] = align_row(d_matrix_a[i], d_matrix_b[j], alpha=alpha, t_match=t_match)

    GS = 0
    p_matrix = np.zeros((len(d_matrix_a) + 1, len(d_matrix_b) + 1), dtype=str)
    f_matrix = np.zeros((len(d_matrix_a)+1, len(d_matrix_b)+1), dtype=np.float64)
    for i in range(0, len(d_matrix_a)+1):
        f_matrix[i, 0] = i*GS
        p_matrix[i, 0] = "H"
    for j in range(0, len(d_matrix_b)+1):
        f_matrix[0, j] = j*GS
        p_matrix[0, j] = "V"
    p_matrix[0, 0] = 0

    for i in range(1, len(d_matrix_a)+1):
        for j in range(1, len(d_matrix_b)+1):
            di = f_matrix[i-1, j-1] + s_matrix[i-1, j-1]
            ho = f_matrix[i-1, j] + GS
            ve = f_matrix[i, j-1] + GS
            f_matrix[i, j] = max(di, ho, ve)
            p_matrix[i, j] = pointers(di, ho, ve)

    i = len(d_matrix_a)
    j = len(d_matrix_b)

    peaks_a_new = list()
    peaks_b_new = list()

    while i > 0 or j > 0:
        if p_matrix[i, j] == "D":
            peaks_a_new.insert(0, peaks_a[i-1])
            peaks_b_new.insert(0, peaks_b[j-1])
            (i, j) = (i-1, j-1)
        elif p_matrix[i, j] == "H":
            peaks_a_new.insert(0, peaks_a[i - 1])
            peaks_b_new.insert(0, "-")
            i = i-1
        else:
            peaks_a_new.insert(0, "-")
            peaks_b_new.insert(0, peaks_b[j - 1])
            j = j-1

    return peaks_a_new, peaks_b_new

################################################################
########################### testing ############################
################################################################

def test1():
    peaks_a = [1.5, 1.7, 1.8, 3.5, 4.5, 3.7]
    peaks_b = [1.2, 2.1, 3.3, 4.3, 5.0]

    peaks_a_align, peaks_b_align = get_init_alignment(peaks_a, peaks_b, alpha=0.75, t_match=1.6)

    print (peaks_a_align)
    print (peaks_b_align)


if False:
    test1()

"""Inverse thinning (Section 5, Lemmas 5.5 and 5.6) on a small Gibbs-Markov example, by brute force.

A range-k potential u defines the stationary Markov source mu_u on k-bit states.
The signed matrices N_b = ((1-d) Id + d M)^(-1) M_b define input cylinder weights
pi N_w 1. The script checks that some N_b entries are negative, that all input
cylinder weights up to length 12 are positive, and that deleting each input bit
independently with probability d gives output cylinder probabilities equal to
pi M_y 1 for every output word y of length up to 6. The output side is computed
position by position over the input (each bit deleted or kept), not from the
geometric-series identity. Floating point, tolerance 1e-12.
"""
import random
from itertools import product

K, D = 3, 0.05
STATES = [''.join(s) for s in product('01', repeat=K)]
IDX = {s: i for i, s in enumerate(STATES)}
n = len(STATES)


def matmul(A, B):
    return [[sum(A[i][l] * B[l][j] for l in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def vecmat(v, A):
    return [sum(v[i] * A[i][j] for i in range(len(v))) for j in range(len(A[0]))]


def inverse(A):
    m = len(A)
    M = [row[:] + [float(i == j) for j in range(m)] for i, row in enumerate(A)]
    for c in range(m):
        p = max(range(c, m), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(m):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[m:] for row in M]


def main():
    rng = random.Random(7)
    u = {s: rng.uniform(-0.3, 0.3) for s in STATES}       # potential of range K
    A = [[0.0] * n for _ in range(n)]
    for s in STATES:
        for b in '01':
            t = s[1:] + b
            A[IDX[s]][IDX[t]] = 0.5 * 2.718281828459045 ** u[t]
    r = [1.0] * n
    for _ in range(2000):                                   # Perron vector
        r2 = [sum(A[i][j] * r[j] for j in range(n)) for i in range(n)]
        lam = max(r2)
        r = [x / lam for x in r2]
    Mb = {}
    for b in '01':
        Mb[b] = [[0.0] * n for _ in range(n)]
        for s in STATES:
            t = s[1:] + b
            Mb[b][IDX[s]][IDX[t]] = A[IDX[s]][IDX[t]] * r[IDX[t]] / (lam * r[IDX[s]])
    Mt = [[Mb['0'][i][j] + Mb['1'][i][j] for j in range(n)] for i in range(n)]
    pi = [1.0 / n] * n
    for _ in range(5000):
        pi = vecmat(pi, Mt)
    Ainv = inverse([[(1 - D) * (i == j) + D * Mt[i][j] for j in range(n)] for i in range(n)])
    Nb = {b: matmul(Ainv, Mb[b]) for b in '01'}
    neg = min(x for b in '01' for row in Nb[b] for x in row)
    if not neg < 0:
        raise ArithmeticError('expected a negative entry')
    Nt = [[Nb['0'][i][j] + Nb['1'][i][j] for j in range(n)] for i in range(n)]
    if max(abs(sum(row) - 1) for row in Nt) > 1e-12:
        raise ArithmeticError('N 1 = 1')
    if max(abs(x - y) for x, y in zip(vecmat(pi, Nt), pi)) > 1e-12:
        raise ArithmeticError('pi N = pi')
    rows, minw = [pi], 1.0
    for length in range(1, 13):
        rows = [vecmat(v, Nb[b]) for v in rows for b in '01']
        minw = min(minw, min(sum(v) * 2 ** length for v in rows))
    if not minw > 0:
        raise ArithmeticError('negative input cylinder weight')
    print(f'Most negative entry of N_b: {neg:.3e}; scaled input cylinder weights up to length 12 '
          f'are positive (min 2^n weight {minw:.4f}).')
    worst = 0.0
    for L in range(1, 7):
        for y in product('01', repeat=L):
            # brute force over input positions: each bit deleted (weight D) or kept (1-D)
            v = [pi] + [[0.0] * n for _ in range(L)]
            got = 0.0
            for _ in range(400):
                new = [[0.0] * n for _ in range(L + 1)]
                for j in range(L):
                    if max(abs(x) for x in v[j]) < 1e-300:
                        continue
                    dv = vecmat(v[j], Nt)
                    kv = vecmat(v[j], Nb[y[j]])
                    new[j] = [a + D * x for a, x in zip(new[j], dv)]
                    new[j + 1] = [a + (1 - D) * x for a, x in zip(new[j + 1], kv)]
                got += sum(new[L])
                new[L] = [0.0] * n
                v = new
            want = pi
            for b in y:
                want = vecmat(want, Mb[b])
            worst = max(worst, abs(got - sum(want)))
    if worst > 1e-12:
        raise ArithmeticError(('output law', worst))
    print(f'Thinning the signed input reproduces mu_u on all 126 output words of lengths 1-6 '
          f'(max deviation {worst:.1e}).')


if __name__ == '__main__':
    main()

"""Monte Carlo corroboration of the value of K (not an enclosure).

By (15) and (25), 2K = lim Var[J(x) - sum over runs of gamma(r)] / n for fair
random words x of length n, where J is the finite reward (20), evaluated here by
the run decomposition (21) (checked exhaustively by check_factorisation.py), and
gamma is (22). This route does not use (23), (24), (26) or the interval code.
Fixed seeds; double precision.
"""
import random
from math import comb, log, sqrt, fsum
from itertools import groupby


def phi(n):
    return n * log(n) if n > 1 else 0.0


A = fsum(2.0 ** -k * phi(k) for k in range(1, 400)) / 2


def z(j):
    return phi(j) - A * j


GAMMA = {}


def gamma(j):
    if j not in GAMMA:
        GAMMA[j] = ((j + 1) * z(j + 1) / 2 - j * z(j) + (j - 1) * z(1) / 2
                    + fsum(z(i) for i in range(1, j)) - z(j) ** 2 / 2)
    return GAMMA[j]


def Phi(r):
    return phi(comb(r, 2)) + phi(r) - r * phi(r - 1)


def H(L, t, M):
    if t < 2:
        return 0.0
    return phi(L + t + M - 1) - phi(L + 1) - phi(M + 1) - (t - 2) * phi(2)


def statistic(x):
    a = [len(list(g)) for _, g in groupby(x)]
    total = fsum(Phi(r) - gamma(r) for r in a)
    prev, t = 0, 0
    for r in a:
        if r == 1:
            t += 1
        else:
            total += H(prev, t, r)
            prev, t = r, 0
    return total + H(prev, t, 0)


def estimate(n, samples, seed):
    rng = random.Random(seed)
    vals = []
    for _ in range(samples):
        x = format(rng.getrandbits(n), f'0{n}b')
        vals.append(statistic(x))
    m = fsum(vals) / samples
    c = [v - m for v in vals]
    var = fsum(v * v for v in c) / (samples - 1)
    m4 = fsum(v ** 4 for v in c) / samples
    se = sqrt(max(m4 - var * var, 0.0) / samples)
    return var / (2 * n), se / (2 * n)


def main():
    for n, samples, seed in ((1000, 20000, 1), (4000, 8000, 2)):
        k, se = estimate(n, samples, seed)
        print(f'n = {n:5d}, {samples:6d} fair words: Var/(2n) = {k:.3f} +- {se:.3f} '
              f'(one standard error); interval value of K is 19.52515133...')


if __name__ == '__main__':
    main()

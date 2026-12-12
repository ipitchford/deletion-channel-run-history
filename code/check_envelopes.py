"""Numerical scan of the tail envelopes of Appendix A (floating point, standard library).

The appendix proves loose polynomial envelopes for the functions entering the coefficient
sums: |z_j| <= 4 j^2, |gamma(j)| <= 18 (j+1)^4, |Phi(r)| <= 2 (r+1)^4,
|sigma(j)| <= 64 (j+1)^4, |C(x)| <= 64 (x+1)^2, |Hbar(L,0)| <= 128 (L+1)^2 and
|rho_j(x)| <= 256 (x+j+1)^2. This scan evaluates the functions themselves for arguments
up to 300 and reports the largest ratio to each envelope. It is a sanity check of the
stated constants, not part of the proof.
"""
from math import log, comb

N = 400
G = {g: 2.0 ** -g for g in range(1, N)}            # Pr(G = g)
T = {t: 2.0 ** -(t + 1) for t in range(0, N)}      # law of G - 1
M = {m: 2.0 ** -(m - 1) for m in range(2, N)}      # law of G + 1


def phi(n):
    return n * log(n) if n > 1 else 0.0


a = 0.5 * sum(p * phi(g) for g, p in G.items())


def z(j):
    return phi(j) - a * j


def gamma(j):
    return ((j + 1) / 2 * z(j + 1) - j * z(j) + (j - 1) / 2 * z(1)
            + sum(z(i) for i in range(1, j)) - z(j) ** 2 / 2)


def Phi(r):
    return phi(comb(r, 2)) + phi(r) - r * phi(r - 1)


EM = sum(p * phi(m + 1) for m, p in M.items())


def C(x):
    return (sum(T[t] * M[m] * phi(x + t + m - 1) for t in range(0, 120) for m in range(2, 120))
            - EM - phi(2))


def H(L, t, m):
    return 0.0 if t < 2 else phi(L + t + m - 1) - phi(L + 1) - phi(m + 1) - (t - 2) * phi(2)


def Hbar0(L):
    return sum(T[t] * M[m] * H(L, t, m) for t in range(0, 120) for m in range(2, 120))


def rho(j, x):
    return C(x + 1) - C(x) - phi(2) if j == 1 else phi(x + j - 1) - phi(j + 1) - C(x)


def main():
    checks = [
        ('a <= 3', a / 3),
        ('|z_j| / (4 j^2)', max(abs(z(j)) / (4 * j * j) for j in range(1, 300))),
        ('|gamma(j)| / (18 (j+1)^4)', max(abs(gamma(j)) / (18 * (j + 1) ** 4) for j in range(1, 300))),
        ('|Phi(r)| / (2 (r+1)^4)', max(abs(Phi(r)) / (2 * (r + 1) ** 4) for r in range(1, 300))),
        ('|sigma(j)| / (64 (j+1)^4)', max(abs(Phi(j) - gamma(j)) / (64 * (j + 1) ** 4) for j in range(1, 300))),
        ('|C(x)| / (64 (x+1)^2)', max(abs(C(x)) / (64 * (x + 1) ** 2) for x in range(0, 300, 7))),
        ('|Hbar(L,0)| / (128 (L+1)^2)', max(abs(Hbar0(L)) / (128 * (L + 1) ** 2) for L in range(2, 300, 7))),
        ('|rho_j(x)| / (256 (x+j+1)^2)', max(abs(rho(j, x)) / (256 * (x + j + 1) ** 2)
                                            for j in range(1, 60, 3) for x in range(0, 300, 11))),
    ]
    for name, ratio in checks:
        print(f'{name:32s} largest ratio {ratio:.4f}')
        if not ratio < 1:
            raise ArithmeticError('envelope exceeded: ' + name)
    worst = max(r for name, r in checks[1:])
    print(f'All envelopes hold on the scanned range; the largest ratio is {worst:.4f}, '
          f'a margin factor of {1 / worst:.1f}.')
    print('E(G+1)^4 =', round(sum(p * (g + 1) ** 4 for g, p in G.items()), 6),
          ' E(G1+G2+1)^4 =', round(sum((n - 1) * 2.0 ** -n * (n + 1) ** 4 for n in range(2, N)), 6))


if __name__ == '__main__':
    main()

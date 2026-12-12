"""The order-sensitive witness of Theorem 4 and the alternating family of Section 8.

1. Exact value of J(U) - J(V) from the definition (20).
2. The same difference obtained by summing the second-order coefficient of the
   output potential g_R over every window start, computed from the definitions
   of f_R and the inverse thinning T_xi, inside random outside contexts (R = 36).
3. J(w(s)) for w(s) = B (10)^s 1 B against the closed form phi(2s+4) - (2s-1) phi(2) + const.
All comparisons are exact.
"""
import random
from fractions import Fraction
from math import comb
from words import LogLin, S, J_direct, run_lengths

B = '00100' * 3
U = B + '101101' + B
V = B + '101011' + B


def L1(y):
    """[d] L_d(y) = S_1(y)."""
    return S(y, 1)


def L2(y):
    """[d^2] L_d(y) = S_2(y) - (|y|-1) S_1(y)."""
    return S(y, 2) - S(y, 1).scale(len(y) - 1)


def f1(y):
    return L1(y) - L1(y[1:])


def f2(y):
    return L2(y) - L2(y[1:])


def g2(x, R):
    """[d^2] g_R on a word x with at least R+1 symbols, from (6):
    zero-skip weight (1-d)^(-R) and one skip with leading weight -d."""
    w = x[:R]
    out = f2(w) + f1(w).scale(R)
    y = x[:R + 1]
    for j in range(1, R):          # remove 0-based position j = 2..R in 1-based terms
        out = out - f1(y[:j] + y[j + 1:])
    return out


def windowed_difference(R, left, right):
    total = LogLin()
    words = [left + u + right for u in (U, V)]
    start = len(left) - R            # first window meeting the block
    stop = len(left) + len(U)        # last start inside the block
    for i in range(start, stop):
        total = total + g2(words[0][i:], R) - g2(words[1][i:], R)
    return total


def main():
    dJ = J_direct(U) - J_direct(V)
    r = dJ.exp_fraction()
    target = Fraction(156250000, 600362847)
    if r != target or not r < 1:
        raise ArithmeticError('witness value')
    if target != Fraction(2 ** 4 * 5 ** 10, 3 ** 6 * 7 ** 7):
        raise ArithmeticError('factorisation of the witness')
    if sorted(run_lengths(U)) != sorted(run_lengths(V)) or len(U) != 36:
        raise ArithmeticError('run multisets')
    print('exp(J(U)-J(V)) =', r, '= 2^4 5^10 / (3^6 7^7); Delta =', f'{dJ.value():.15f}')
    rng = random.Random(36)
    R = 36
    for trial in range(3):
        left = ''.join(rng.choice('01') for _ in range(R))
        right = ''.join(rng.choice('01') for _ in range(R + 1))
        if windowed_difference(R, left, right) != dJ:
            raise ArithmeticError('windowed sum')
        print(f'Windowed second-order sum equals J(U)-J(V) in random context {trial + 1} (R = {R}).')
    base = None
    for s in range(1, 21):
        w = B + '10' * s + '1' + B
        closed = LogLin.nlogn(2 * s + 4) - LogLin.nlogn(2, 2 * s - 1)
        const = J_direct(w) - closed
        if base is None:
            base = const
        elif const != base:
            raise ArithmeticError('alternating family')
    if base != LogLin.log(2, 64) - LogLin.log(3, 30):
        raise ArithmeticError('constant of the alternating family')
    print('J(B(10)^s 1 B) = phi(2s+4) - (2s-1) phi(2) + 64 log 2 - 30 log 3 for s = 1..20; '
          'constant =', f'{base.value():.12f}')


if __name__ == '__main__':
    main()

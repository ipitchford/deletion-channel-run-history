"""Exact asymptotic variance V(F, F) for F = 1_U - 1_V under fair bits (formula (cV))."""
from fractions import Fraction

W = '00100' * 3
U, V = W + '101101' + W, W + '101011' + W


def joint(a, b, i):
    """Pr(a at sites 0..35 and b at sites i..i+35) under fair bits, i >= 0."""
    n = len(a)
    if i >= n:
        return Fraction(1, 2 ** (2 * n))
    if a[i:] != b[:n - i]:
        return Fraction(0)
    return Fraction(1, 2 ** (n + i))


def main():
    n = len(U)
    total = Fraction(0)
    lagterms = []
    for i in range(-n + 1, n):
        j = abs(i)
        s = Fraction(0)
        for x, sx in ((U, 1), (V, -1)):
            for y, sy in ((U, 1), (V, -1)):
                p = joint(x, y, j) if i >= 0 else joint(y, x, j)
                s += sx * sy * p
        # covariance: E[F F o theta^i] - (E F)^2, and E F = 0
        total += s
        if i != 0 and s != 0:
            lagterms.append((i, s))
    print('V(F,F) =', total, '= 2^-35' if total == Fraction(1, 2 ** 35) else '')
    print('nonzero lag terms:', lagterms)
    if total != Fraction(1, 2 ** 35) or lagterms:
        raise ArithmeticError('V(F,F)')


if __name__ == '__main__':
    main()

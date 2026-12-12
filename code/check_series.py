"""High-precision cross-checks of the run-law expansion and of the loss coefficients.

1. Expands the output run law (13) of the Kanoria-Montanari input as a power
   series in d (bivariate truncated series arithmetic) and checks [d] log(2^j q_j) = z_j
   and [d^2] log(2^j q_j) = gamma(j) of (22) for j = 1..40.
2. Recomputes K, K - K_0 and K_k (k = 0..5, 8) directly from the full run
   increment D(s, j) of (23) by conditional variances over the state s = (L, t),
   following (26) and (28), with decimal arithmetic at 40 digits and truncation of
   every geometric sum at TRUNC terms. This path does not use the residual
   functions r_j or the interval code of the supplied coefficients.py.
3. Converts the first two coefficients of C(d) + b(d) implied by the pressure
   representation, a - log 2 and lambda - a (nats), into the constants A_1, A_2 of
   Kanoria and Montanari (bits) and compares them with their printed values.
"""
import sys
from decimal import Decimal as Dec, getcontext
from math import comb

getcontext().prec = 40
ONE, TWO, HALF = Dec(1), Dec(2), Dec(1) / Dec(2)
TRUNC = int(sys.argv[1]) if len(sys.argv) > 1 else 160
KLIST = (tuple(int(v) for v in sys.argv[2].split(',')) if len(sys.argv) > 2
         else (0, 1, 2, 3, 4, 5, 8))
LN = {}


def ln(n):
    if n not in LN:
        LN[n] = Dec(n).ln()
    return LN[n]


def phi(n):
    return Dec(n) * ln(n) if n > 1 else Dec(0)


W = [Dec(0)] + [Dec(2) ** (-k) for k in range(1, 4 * TRUNC + 10)]
a = sum(W[k] * phi(k) for k in range(1, 3 * TRUNC)) / 2


def z(j):
    return phi(j) - a * j


# ---------- 1. series expansion of (13) ----------
DMAX, SMAX = 2, 44


def mul(A, B):
    out = {}
    for (i, k), x in A.items():
        for (j, l), y in B.items():
            if i + j <= DMAX and k + l <= SMAX:
                out[(i + j, k + l)] = out.get((i + j, k + l), Dec(0)) + x * y
    return out


def add(A, B, c=ONE):
    out = dict(A)
    for key, y in B.items():
        out[key] = out.get(key, Dec(0)) + c * y
    return out


def series_check():
    x = {(0, 1): ONE, (1, 0): ONE, (1, 1): -ONE}          # d + (1-d) s
    P, power = {}, {(0, 0): ONE}
    for k in range(1, SMAX + DMAX + 1):
        power = mul(power, x)
        coef = {(0, 0): W[k], (1, 0): W[k] * z(k)}         # 2^-k (1 + d z_k)
        P = add(P, mul(coef, power))
    u = {(1, 0): HALF, (2, 0): HALF * z(1) + Dec(1) / 4}    # P_d(d) to order d^2
    num = add(P, u, -ONE)
    uP = mul(u, P)
    inv = add(add({(0, 0): ONE}, uP), mul(uP, uP))          # 1/(1-uP) to order d^2
    Q = mul(num, inv)
    worst = Dec(0)
    for j in range(1, 41):
        c0 = Q.get((0, j), Dec(0)) * 2 ** j
        c1 = Q.get((1, j), Dec(0)) * 2 ** j
        c2 = Q.get((2, j), Dec(0)) * 2 ** j
        g1 = c1 / c0
        g2 = c2 / c0 - g1 * g1 / 2
        gamma = ((j + 1) * z(j + 1) / 2 - j * z(j) + (j - 1) * z(1) / 2
                 + sum((z(i) for i in range(1, j)), Dec(0)) - z(j) ** 2 / 2)
        worst = max(worst, abs(c0 - 1), abs(g1 - z(j)), abs(g2 - gamma))
    if worst > Dec(10) ** -30:
        raise ArithmeticError(('run law expansion', worst))
    print(f'(13) expanded to order d^2: [d] = z_j and [d^2] = gamma(j) for j = 1..40 '
          f'(max deviation {float(worst):.1e}).')


# ---------- 2. loss coefficients from D(s, j) ----------
def gamma(j):
    return ((j + 1) * z(j + 1) / 2 - j * z(j) + (j - 1) * z(1) / 2
            + sum((z(i) for i in range(1, j)), Dec(0)) - z(j) ** 2 / 2)


def Phi(r):
    return phi(comb(r, 2)) + phi(r) - r * phi(r - 1)


def H(L, t, M):
    if t < 2:
        return Dec(0)
    return phi(L + t + M - 1) - phi(L + 1) - phi(M + 1) - (t - 2) * phi(2)


def coefficients():
    N = TRUNC
    pG = {g: W[g] for g in range(1, N + 1)}                  # law of G
    pT = {t: W[t + 1] for t in range(0, N)}                  # T = G - 1
    pM = {m: W[m - 1] for m in range(2, N + 2)}              # M = 1 + G
    u = {j: Phi(j) - gamma(j) for j in range(1, N + 2)}
    # E_M H(L, t, M) and b*(L, t) = E_{T,M} H(L, t+T, M)
    EMH = {}

    def emh(L, t):
        if (L, t) not in EMH:
            EMH[(L, t)] = sum((p * H(L, t, m) for m, p in pM.items()), Dec(0))
        return EMH[(L, t)]
    BS = {}

    def bstar(L, t):
        if (L, t) not in BS:
            BS[(L, t)] = sum((p * emh(L, t + T) for T, p in pT.items()), Dec(0))
        return BS[(L, t)]
    Hbar = sum((p * bstar(m, 0) for m, p in pM.items()), Dec(0))
    Eu = sum((p * u[g] for g, p in pG.items()), Dec(0))
    lam = (Eu + Hbar / 2) / 2

    def D(L, t, j):
        if j >= 2:
            return u[j] - lam * j + H(L, t, j) + bstar(j, 0) - bstar(L, t)
        return u[j] - lam * j + bstar(L, t + 1) - bstar(L, t)
    # centring check E_G D(s, G) = 0 at a few states
    for (L, t) in [(2, 0), (3, 1), (5, 4), (9, 2)]:
        m = sum((p * D(L, t, g) for g, p in pG.items()), Dec(0))
        if abs(m) > Dec(10) ** -20:
            raise ArithmeticError(('centring', L, t, m))
    LT = [(L, t, pM[L] * pT[t]) for L in pM for t in pT if L + t <= N]
    K = sum((p * pj * D(L, t, j) ** 2 for (L, t, p) in LT for j, pj in pG.items()),
            Dec(0)) / 4
    gain = Dec(0)
    for j, pj in pG.items():
        m = sum((p * D(L, t, j) for (L, t, p) in LT), Dec(0))
        gain += pj * m * m
    gain /= 4
    out = {'K': K, 'K-K0': gain, 'lambda': lam}
    for k in KLIST:
        # given that the last k lengths are singletons: t = k + T, L independent
        tot = Dec(0)
        for j, pj in pG.items():
            m1 = m2 = Dec(0)
            for L, pL in pM.items():
                for T, pTT in pT.items():
                    if L + T > N - k:
                        break
                    v = D(L, k + T, j)
                    m1 += pL * pTT * v
                    m2 += pL * pTT * v * v
            tot += pj * (m2 - m1 * m1)
        out[f'K_{k}'] = tot / 4 / Dec(2) ** k
    return out


def main():
    series_check()
    vals = coefficients()
    lam = vals.pop('lambda')
    for name, v in vals.items():
        print(f'{name:6s} {v:.20f}')
    l2 = ln(2)
    A1 = (1 + l2 - a) / l2
    A2 = (lam - a + HALF) / l2
    print(f'a = {a:.15f}, lambda = {lam:.15f}')
    print(f'A_1 = (1 + log 2 - a)/log 2 = {A1:.12f} (printed in [KM]: 1.15416377)')
    print(f'A_2 = (lambda - a + 1/2)/log 2 = {A2:.12f} (printed in [KM]: 1.67814594)')
    if abs(A1 - Dec('1.15416377')) > Dec('6e-9') or abs(A2 - Dec('1.67814594')) > Dec('6e-9'):
        raise ArithmeticError(('KM constants', A1, A2))
    if 'K_0' in vals and abs(vals['K'] - vals['K_0'] - vals['K-K0']) > Dec(10) ** -18:
        raise ArithmeticError('K = K_0 + gain')
    print('K = K_0 + (K - K_0) holds to 1e-18.')


if __name__ == '__main__':
    main()

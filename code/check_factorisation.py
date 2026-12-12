"""Exhaustive check of the run decomposition (21) of the finite reward J(x).

J(x) is computed directly from its definition (20) by grouping the traces of all
one- and two-position deletions; the decomposition is evaluated from the run
lengths alone. Both sides are compared exactly as integer combinations of
logarithms of primes. Usage: check_factorisation.py MAXLEN [RANDOM_LEN RANDOM_COUNT]
"""
import sys
import time
import random
from itertools import product
from words import J_direct, J_formula, embeddings, trace_multiplicities


def main():
    maxlen = int(sys.argv[1])
    t0 = time.time()
    total = 0
    for m in range(1, maxlen + 1):
        count = 0
        for w in product('01', repeat=m):
            x = ''.join(w)
            if J_direct(x) != J_formula(x):
                raise ArithmeticError('decomposition fails for ' + x)
            count += 1
        total += count
        print(f'length {m:2d}: {count:6d} words agree (cumulative {total})', flush=True)
    # Embedding counts by dynamic programming agree with the trace grouping.
    rng = random.Random(20261212)
    for _ in range(200):
        m = rng.randint(4, 30)
        x = ''.join(rng.choice('01') for _ in range(m))
        for k in (1, 2):
            for w, c in trace_multiplicities(x, k).items():
                if embeddings(x, w) != c:
                    raise ArithmeticError('embedding count')
    print('Embedding DP agrees with trace grouping on 200 random words (lengths 4-30).')
    if len(sys.argv) > 3:
        rl, rc = int(sys.argv[2]), int(sys.argv[3])
        for _ in range(rc):
            m = rng.randint(rl // 2, rl)
            x = ''.join(rng.choice('01') for _ in range(m))
            if J_direct(x) != J_formula(x):
                raise ArithmeticError('decomposition fails for ' + x)
        print(f'Decomposition agrees on {rc} random words of lengths {rl // 2}-{rl}.')
    print(f'All {total} words of lengths 1-{maxlen} agree with (21).')
    print(f'Elapsed {time.time() - t0:.1f} s.', file=sys.stderr)


if __name__ == '__main__':
    main()

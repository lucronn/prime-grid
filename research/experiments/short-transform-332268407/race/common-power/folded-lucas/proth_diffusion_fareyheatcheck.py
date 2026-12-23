"""Exact pooled comparison and arithmetic checks for the modular walk."""

from math import comb, gcd, prod
from time import process_time

from proth_diffusion_fareyheat import (
    FIRST, K, LIMIT, SIZE, SPLITS, candidate, ctx, eligible, fmpz, forms,
    np, prime_table, truth,
)
from proth_diffusion_fareypool import U


def pooled():
    table = prime_table(LIMIT)
    rows = [row for row in forms(LIMIT) if table[row[0]] == row[0]]
    primorial = fmpz.primorial_ui(LIMIT)
    probabilities = [1]
    denominator = 1
    for name, exponents, offset in SPLITS:
        for u in exponents:
            group = eligible(u, offset, rows, primorial)
            n = len(group)
            h = int(truth(u, group).sum())
            ways = [comb(h, k)*comb(n-h, K-k) for k in range(K+1)]
            updated = [0]*(len(probabilities)+K)
            for i, weight in enumerate(probabilities):
                for j, count in enumerate(ways):
                    updated[i+j] += weight*count
            probabilities = updated
            denominator *= comb(n, K)
    assert sum(probabilities) == denominator
    mean = sum(j*a for j, a in enumerate(probabilities))/denominator
    cumulative = 0
    bounds = []
    for j, a in enumerate(probabilities):
        cumulative += a
        if len(bounds) < 2 and 40*cumulative >= (1, 39)[len(bounds)]*denominator:
            bounds.append(j)
    print("Pooled mean, interval, upper tail at 52", mean, bounds,
          sum(probabilities[52:])/denominator)


def joint():
    table = prime_table(251)
    q = prod(p for p in range(5, 252, 2) if p != 29 and table[p] == p)
    assert q.bit_length() == 328
    for name, exponents, offset in SPLITS:
        exact = []
        for u in exponents:
            S = (FIRST+6*(offset+SIZE-1)) << u
            n = candidate(u, offset+SIZE-1)
            assert n == 1+58*S*S
            max_error = (1+58*(S//4-1))**2 + 58*(2*S-2)**2 - n
            if q > max(n, max_error):
                exact.append(u)
        print(name, "exponents with joint return exact throughout", exact)

    assert LIMIT == 2**17
    min_exp = U-2 + FIRST.bit_length()-1
    error_bits = 2*(min_exp-2*LIMIT)
    assert error_bits == 331_668_536
    assert 332_192_870//17 == 19_540_757
    assert error_bits-19_540_757-26-100 == 312_127_653


def uniform_torus():
    """Direct norm frequencies, gcd sums, and the product over prime powers."""
    for S in range(1, 26):
        n = 1+58*S*S
        squares = np.arange(n, dtype=np.int64)**2 % n
        freq = np.bincount(squares, minlength=n)
        count = int(freq[-58*squares % n].sum())
        assert count == sum(gcd(x, n) for x in range(n))
        expected = prod(int(p)**(int(e)-1)*(int(p)+int(e)*(int(p)-1))
                        for p, e in fmpz(n).factor())
        assert count == expected
        assert (count == 2*n-1) == bool(fmpz(n).is_prime())
    print("Full modulus checks", S)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    uniform_torus()
    joint()
    pooled()
    print("CPU seconds", process_time()-start)

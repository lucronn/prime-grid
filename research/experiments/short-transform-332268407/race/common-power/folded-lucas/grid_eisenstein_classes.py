"""Check first-hit cubic classes and one angle split on two small norm grids."""
from itertools import combinations
from math import gcd, lcm, prod, sqrt
from time import process_time

import numpy as np
from flint import ctx
from gmpy2 import mpz, powmod

from grid_eisenstein_monomial import four
from grid_eisenstein_rotation import power
from grid_eisenstein_slice import prime_range

B = 19
A = lcm(*(n for n in range(1, 2*B+1) if gcd(n, 6) == 1))
F = prod(p for p in prime_range(2*B+1, 75) if p % 3 == 1)
U = 3**175
SMALL_Q = (47, 59, 71)
FULL_Q = 131_111


def coordinates():
    split = [p for p in prime_range(2, B) if p % 3 == 1]
    return [(a, b if (a+b) % 4 == 0 else -b, d)
            for r, s in combinations(split, 2) for a, b, d in four(r, s)]


def match(q, values, positions):
    """Return the omega² indicator. Multiplication by rational 4d clears pi."""
    a, b, _ = np.array(positions, dtype=np.int64).T
    z = np.array([v % q for v in values], dtype=np.int64)[:, None]
    real = ((2*z+1)*a*a + 3*b*b) % q
    imag = -2*z*a*b % q
    x, y = power((real, imag), (q*q-1)//3, q)
    assert np.all(((x == 1) & (y == 0)) |
                  ((x == q//2) & ((y == q//2) | (y == q//2+1))))
    return (x == q//2) & (y == q//2)


def certify(values, positions, masks):
    """Use exact norm certificates on survivors and check each prime's symbols."""
    trial = mpz(prod(prime_range(2, 719)))
    clear = np.zeros((len(values), len(positions)), dtype=bool)
    prime = np.zeros_like(clear)
    labels = set()
    for row, z in enumerate(values):
        for col, (a, b, d) in enumerate(positions):
            assert z % d == 0 and (a+b) % 4 == 0 and a % 3
            n = 1 + mpz(z//d)*(z+1)*a*a
            labels.add(n)
            if gcd(n, trial) != 1:
                continue
            clear[row, col] = True
            exponent = (n-1)//3
            y = powmod(2, exponent, n)
            if (y*y+y+1) % n:
                # Here every failure also gives a direct Fermat witness.
                assert powmod(y, 3, n) != 1
                continue
            prime[row, col] = True
            assert (b*(2*y+1)+a*(2*z+1)) % n == 0
            # At these primes y represents omega. Verify orientation independently.
            for q, mask in masks.items():
                assert mask[row, col] == (powmod(q, exponent, n) == y*y % n)
    assert len(labels) == clear.size and min(labels) > 719
    print("Distinct labels, bit range", len(labels), min(labels).bit_length(),
          max(labels).bit_length())
    return clear, prime


def compare(mask, clear, prime):
    """Select as many survivors uniformly within each W, without replacement."""
    size = clear.sum(axis=1)
    picks = (mask & clear).sum(axis=1)
    hits = prime.sum(axis=1)
    observed = (mask & prime).sum()
    mean = (picks*hits/np.maximum(size, 1)).sum()
    variance = (picks*hits*(size-picks)*(size-hits)
                / np.maximum(size*size*(size-1), 1)).sum()
    return int(picks.sum()), int(observed), mean, (observed-mean)/sqrt(variance)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the class replay")
    ctx.threads = 1
    start = process_time()
    multipliers = prime_range(79, 8329)
    positions = coordinates()
    assert len(multipliers) == 1024 and len(positions) == 12
    assert U > 64*(A*A*F*multipliers[-1])**2
    assert tuple(q for q in prime_range(2*B+1, 4*B) if q % 12 == 11) == SMALL_Q
    assert all(A % ((q-1)//2) == 0 for q in SMALL_Q)
    print("A, F", A, F)
    values = [U*A*A*F*w for w in multipliers]
    masks = {q: match(q, values, positions) for q in (*SMALL_Q, FULL_Q)}
    group = np.select([masks[q] for q in SMALL_Q], SMALL_Q, default=0)
    angle = np.array([a*a > 2*d for a, _, d in positions])
    tests = [(f"First {q}", group == q) for q in SMALL_Q]
    tests.extend([("Unassigned", group == 0), ("131111", masks[FULL_Q]),
                  ("a² > 2d", np.broadcast_to(angle, group.shape))])
    clear, prime = certify(values, positions, masks)
    assert tuple(clear.reshape(2, -1).sum(axis=1)) == (4186, 4231)
    assert tuple(prime.reshape(2, -1).sum(axis=1)) == (74, 97)
    assert tuple((masks[FULL_Q] & prime).reshape(2, -1).sum(axis=1)) == (24, 28)
    for rows in (slice(0, 512), slice(512, 1024), slice(0, 1024)):
        print("W range, survivors, primes", multipliers[rows.start], multipliers[rows.stop-1],
              clear[rows].sum(), prime[rows].sum())
        print("Class, survivors, primes, conditional mean, residual in reference SD")
        for name, mask in tests:
            size, count, mean, residual = compare(mask[rows], clear[rows], prime[rows])
            print(f"{name:12} {size:5} {count:4} {mean:8.3f} {residual:+7.3f}")
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()

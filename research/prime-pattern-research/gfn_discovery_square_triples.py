"""Check the aligned carry coefficients for P = a^(2^22)+1, C = a².

An eleven-factor budget Q >= 5450 C² puts a lower bound on each
factor, even allowing repetitions. Search the resulting superset
of fields for three or more simultaneous divisibilities of C+1.
"""

from collections import Counter
from math import comb, isqrt

import numpy as np
from flint import fmpz

from gfn_aligned_octet_supply import HIGH, LIMIT, LOW, ORDER, fields
from gfn_discovery_parity_check import RATIO
from gfn_discovery_parity_grid import PRIMES


def inventory():
    low, high = isqrt(LOW), isqrt(HIGH)
    assert low**2 == LOW and high**2 == HIGH and RATIO == 5450
    # With H <= HIGH, a relation (C-J)h of height H at any signed
    # permutation of the root has ||h||_infinity <= H/(C-1) < 2.
    assert HIGH < 2*(LOW-1)
    pool = fields()
    assert ORDER == 1 << 19 and len(pool) == 255
    assert pool[::-1] == tuple(q for q in range(ORDER+1, LIMIT+1, ORDER)
                              if fmpz(q).is_prime())
    cap = max(pool)
    needed = RATIO*LOW**2
    useful = tuple(q for q in pool if q*cap**10 >= needed)
    assert len(useful) == 220 and set(PRIMES) <= set(useful)
    # Any three of five aligned factors exceed both a+1 and 2a.
    # Five dividing either a*a or (a-1)*(a+1) would put three in
    # one factor, since each occurrence can be assigned separately.
    assert needed > (2*high+2)*cap**8
    print("a interval, prime cap, useful fields, smallest field",
          low, high, cap, len(useful), min(useful))
    print("Floor of the required triple product", needed//cap**8)
    return useful, low, high


def lift(x, modulus, p):
    """Lift one simple square root of -1 from modulus p^k to p^(k+1)."""
    quotient, rem = divmod(x*x+1, modulus)
    assert rem == 0
    y = x+modulus*((-quotient*pow(2*x, -1, p)) % p)
    assert 0 <= y < modulus*p and (y*y+1) % (modulus*p) == 0
    return y


def repeated(pool, roots):
    """One sign pair per p³ and two per ordered p²q with p != q."""
    for p in pool:
        square = p*p
        x = lift(roots[p], p, p)
        yield lift(x, square, p), square*p
        for q in pool:
            if p != q:
                inverse = pow(square, -1, q)
                for y in (roots[q], -roots[q]):
                    yield x+square*((y-x)*inverse % q), square*q


def triples(pool, low, high):
    """Enumerate one root of each ± pair. Only its smaller member can fit."""
    assert min(pool)**3 > 2*high and len(set(pool)) == len(pool)
    roots = {p: int(fmpz(p-1).sqrtmod(p)) for p in pool}
    assert all(0 < x < p and (x*x+1) % p == 0 for p, x in roots.items())
    hits = set()

    def accept(x, modulus):
        a = min(x, modulus-x)
        assert 0 < a and (a*a+1) % modulus == 0
        if low <= a <= high:
            hits.add(a)

    count = 0
    for x, modulus in repeated(pool, roots):
        accept(x, modulus)
        count += 1
    size = len(pool)
    assert count == 2*size*(size-1)+size

    # For distinct p,q,r write the root as base + p*q*step. All
    # vectorized products, including signed differences times inverses,
    # have magnitude below 2*max(pool)^2. Form the full root in Python.
    assert 2*max(pool)**2 < 2**63
    moduli = np.array(pool, dtype=np.int64)
    root = np.array([roots[p] for p in pool], dtype=np.int64)
    inverse = np.array([[pow(q, -1, r) if q != r else 0 for r in pool]
                        for q in pool], dtype=np.int64)
    shift = min(30, (min(pool)**2).bit_length()-1)
    assert high >> shift < 2**63
    for i, p in enumerate(pool):
        j, k = np.triu_indices(size-i-1, 1)
        j += i+1
        k += i+1
        q, r = moduli[j], moduli[k]
        pair = p*q
        # If step*pair <= high, then step*(pair>>shift) <= high>>shift.
        # The opposite root has radix-pair digit r-1-step, since base > 0.
        bound = (high >> shift)//(pair >> shift)
        inv_pair = inverse[i, k]*inverse[j, k] % r
        for sign in (1, -1):
            base = root[i]+p*((sign*root[j]-root[i])*inverse[i, j] % q)
            reduced = base % r
            for last_sign in (1, -1):
                step = (last_sign*root[k]-reduced)*inv_pair % r
                count += len(step)
                candidates = (step <= bound) | (r-1-step <= bound)
                for idx in np.flatnonzero(candidates):
                    x = int(base[idx])+int(pair[idx])*int(step[idx])
                    accept(x, int(pair[idx])*int(r[idx]))
    assert count == 4*comb(size, 3)+2*size*(size-1)+size
    return hits, count


def multiplicity(a, pool):
    """Check each retained a directly, including repeated divisibility."""
    value = a*a+1
    total = 0
    for q in pool:
        while value % q == 0:
            total += 1
            value //= q
    return total


def main():
    if not __debug__:
        raise RuntimeError("Enable all triple and range checks")
    small = (5, 13, 17, 29, 37, 41)
    hits, _ = triples(small, 1, 62)
    assert hits == {a for a in range(1, 63) if multiplicity(a, small) >= 3}
    # 18²+1 = 5²·13, 47²+1 = 2·5·13·17, 57²+1 = 2·5³·13.
    assert {18, 47, 57} <= hits and multiplicity(57, small) == 4
    pool, low, high = inventory()
    hits, count = triples(pool, low, high)
    histogram = Counter(multiplicity(a, pool) for a in hits)
    current = sum(multiplicity(a, PRIMES) >= 3 for a in hits)
    eligible = sum(a % 2 == 0 and a % 3 != 0 for a in hits)
    assert histogram == {3: 11_656} and current == 43 and eligible == 3868
    print("Triple multisets, paired roots", comb(len(pool)+2, 3), count)
    print("Multiplicities, current-pool triples, even a coprime to three",
          histogram, current, eligible)


if __name__ == "__main__":
    main()

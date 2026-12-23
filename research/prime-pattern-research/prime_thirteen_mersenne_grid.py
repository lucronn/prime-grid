"""Exhaust literal 13-row placements of Mersenne numbers in the grid's exponent range."""

from collections import Counter
from itertools import product
from math import gcd, log10, prod

from flint import fmpz
import numpy as np

from prime_thirteen_compatibility import CENTER, GRID, original
from prime_thirteen_directions import STEP
from structure import primes_through


PERIOD = 27_720
FIRST, LAST = 332_192_807, 536_838_145
ROWS = range(1, 14)
CUTS = (43, 100, 1_000, 10_000, 100_000, 1_000_000)
OFFSETS = {i: [(j-i)*STEP for j in ROWS if j != i] for i in ROWS}


def picture():
    marks = {GRID[z] for z in GRID if fmpz(CENTER+z).is_prime()}
    assert marks == {GRID[z] for z in original()}
    for a, b in product((-1, 1), repeat=2):
        sites = [a*(i-7)*STEP + b*x for i, x in marks]
        for p in (1, 3, 5, 7):
            n = 2**p-1
            for z in sites:
                assert any(gcd(n-z+t, 510) != 1 for t in sites if t != z)
    print("35-mark placements rejected", len(marks)*4*4)


def classes(primes):
    mod = prod(q for q in primes if 2 < q <= CUTS[0])
    assert pow(2, PERIOD, mod) == 1
    extra = prod(q for q in primes if 43 < q <= 100_000 and pow(2, PERIOD, q) == 1)
    small = Counter()
    extended = {i: [] for i in ROWS}
    for u in range(1, PERIOD):
        if gcd(u, PERIOD) != 1:
            continue
        n = pow(2, u, mod)-1
        available = [i for i in ROWS if all(gcd(n+z, mod) == 1 for z in OFFSETS[i])]
        if available:
            small.update(available)
            m = pow(2, u, extra)-1
            for i in available:
                if all(gcd(m+z, extra) == 1 for z in OFFSETS[i]):
                    extended[i].append(u)
            yield u, available
    print("Classes by row through 43", small)
    print("Classes with period dividing 27,720 through 100,000", extended)


def population(primes):
    pairs = []
    for u, allowed in classes(primes):
        start = FIRST + (u-FIRST) % PERIOD
        for p in range(start, LAST+1, PERIOD):
            if fmpz(p).is_prime():
                pairs.extend((p, i) for i in allowed)
    return np.array(pairs, dtype=np.int64)


def report(cut, pairs):
    rows = np.bincount(pairs[:, 1], minlength=14)[1:]
    print(cut, "rows", rows.tolist(), "pairs", len(pairs), "exponents", len(np.unique(pairs[:, 0])))


def table_filter(pairs, q):
    # Periodic lookup by exponent, with 12 direct neighbor checks per row.
    powers = np.array([pow(2, u, q)-1 for u in range(q-1)])
    allowed = np.zeros((14, q-1), dtype=bool)
    for i in np.unique(pairs[:, 1]):
        allowed[i] = ((powers[:, None] + OFFSETS[i]) % q != 0).all(axis=1)
    return allowed[pairs[:, 1], pairs[:, 0] % (q-1)]


def screen():
    picture()
    primes = primes_through(CUTS[-1])
    pairs = population(primes)
    report(CUTS[0], pairs)
    latest = []
    for low, high in zip(CUTS, CUTS[1:]):
        for q in primes:
            if q <= low:
                continue
            if q > high or not len(pairs):
                break
            if len(pairs) > 256:
                keep = table_filter(pairs, q)
            else:
                keep = []
                for p, i in pairs.tolist():
                    n = pow(2, p, q)-1
                    keep.append(all((n+z) % q for z in OFFSETS[i]))
                keep = np.array(keep)
            if not keep.all():
                latest = [(p, i, q) for p, i in pairs[~keep].tolist()]
                pairs = pairs[keep]
        report(high, pairs)
        if not len(pairs):
            break
    assert latest
    for p, i, q in latest:
        n = pow(2, p, q)-1
        z, = (z for z in OFFSETS[i] if (n+z) % q == 0)
        assert (n+z+STEP) % q != 0
        print("Last p, row, prime, displacement", p, i, q, z//STEP)
    assert pairs.tolist() == [[524_378_347, 2]]
    p, row = pairs[0].tolist()
    print("Survivor, row, digits", p, row, int(p*log10(2))+1)
    return p, row


def check_hit(p, q, z):
    assert fmpz(q).is_prime() and 1 < q and q.bit_length()+1 < p
    assert (pow(2, p, q)-1+z) % q == 0
    assert (pow(fmpz(2), p, fmpz(q))-1+z) % q == 0
    assert (pow(2, p, q)-1+z+STEP) % q != 0


def follow_up(p, row):
    from prime_thirteen_exponents import segment

    for q in (33_560_214_209, 2_207_632_840_871):
        check_hit(p, q, 0)
        k, rem = divmod(q-1, 2*p)
        assert rem == 0 and pow(2, p, q+2) != 1
        print("PrimeNet divisor, k", q, k)

    known = 136_279_841
    hits = [(17, 2*STEP), (19, -5*STEP)]
    for q, z in hits:
        check_hit(known, q, z)
    assert all(any(z in OFFSETS[i] for q, z in hits) for i in ROWS)
    for lo in range(CUTS[-1]+1, 100_000_001, 1_000_000):
        for q in (lo+np.flatnonzero(segment(lo, lo+1_000_000))).tolist():
            n = pow(2, p, q)-1
            for z in OFFSETS[row]:
                if (n+z) % q == 0:
                    check_hit(p, q, z)
                    print("First later hit at prime, offset, row", q, z, row+z//STEP)
                    return
    print("No neighbor hit through 100,000,000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable witness verification")
    follow_up(*screen())

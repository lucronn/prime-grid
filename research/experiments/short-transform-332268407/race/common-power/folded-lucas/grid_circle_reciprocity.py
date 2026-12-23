"""Pairwise Proth reciprocity, shared residue classes and exact small witnesses."""
from collections import Counter
from math import gcd, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_circle_overlay import BEST, EXPONENT, STEPS, remaining_mask

NEAR, FAR = BEST//3, STEPS//3
OFFSETS = (0, NEAR, FAR)
EDGES = ((0, NEAR, (5, 7, 11)), (0, FAR, (2731,)), (NEAR, FAR, (37, 53)))
PRIMES = tuple(p for _, _, primes in EDGES for p in primes)
MODULUS = prod(PRIMES)


def number(t, m):
    return 1 + ((2+3*t) << m)


def proth(n):
    """Exact for these odd exponents and multipliers smaller than 2^m."""
    return pow(fmpz(3), (n-1) >> 1, n) == n-1


def residue_row(t, m):
    return tuple((1+(2+3*(t+a))*pow(2, m, p)) % p
                 for a, _, primes in EDGES for p in primes)


def signature(row):
    assert all(row)
    return tuple(pow(x, (p-1)//2, p) == p-1 for x, p in zip(row, PRIMES))


def checked(t, m):
    """Verify an entire witness using both Proth and direct Jacobi symbols."""
    assert m % 2 and m >= 3 and 0 <= t and 2+3*(t+FAR) < 1 << m
    values = {a: fmpz(number(t+a, m)) for a in OFFSETS}
    for a, b, primes in EDGES:
        odd = prod(primes)
        expected = -int(values[a].jacobi(odd))
        assert values[b].jacobi(values[a]) == values[a].jacobi(values[b]) == expected
    return sum(int(proth(n)) << i for i, n in enumerate(values.values()))


def pair_checks(live):
    for gap in (NEAR, FAR, FAR-NEAR):
        starts = np.flatnonzero(live[:-gap] & live[gap:])
        period = gap // (gap & -gap)
        codes = np.array([-int(fmpz(1+(2+3*t)*pow(2, EXPONENT, period)).jacobi(period))
                          for t in range(period)])
        totals = np.bincount(1+codes[starts % period], minlength=3)
        assert totals[1] == 0
        print("Gap, pairs, negative, positive", gap, len(starts), totals[0], totals[2])
        if gap == NEAR:
            pair_witnesses(starts)


def pair_witnesses(starts):
    """Keep both original indices and use a common smaller exponent."""
    assert (EXPONENT-47) % 60 == 0
    classes = set(starts % 385)
    assert len(classes) == 240
    found = {}
    for t in starts.tolist():
        a, b = fmpz(number(t, 47)), fmpz(number(t+NEAR, 47))
        code = int(a.is_probable_prime()) + 2*int(b.is_probable_prime())
        key = (t % 385, code)
        if key in found:
            continue
        assert code == int(proth(a)) + 2*int(proth(b))
        assert t+NEAR < 1 << 26 and 2+3*(t+NEAR) < 1 << 47
        assert a % 385 == b % 385 == (1+(2+3*t)*pow(2, EXPONENT, 385)) % 385
        assert b.jacobi(a) == a.jacobi(b) == -a.jacobi(385)
        found[key] = t
        if len(found) == 4*len(classes):
            break
    assert len(found) == 960
    print("Pair classes and outcomes checked", len(classes), len(found))
    print("Examples at exponent 47 for t mod 385 =", int(starts[0]) % 385,
          [found[int(starts[0]) % 385, code] for code in range(4)])


def affine_lift(m):
    """Match both endpoint residues at every prime of the corresponding edge."""
    scale = pow(2, EXPONENT-m, MODULUS)
    shift = 2*(scale-1)*pow(3, -1, MODULUS)
    first = 385*2731
    correction = (scale-1)*NEAR*pow(first, -1, 1961) % 1961
    return m, scale, (shift+first*correction) % MODULUS


def choose(t, lifts):
    for m, scale, shift in lifts:
        y = (scale*t+shift) % MODULUS
        if all(gcd(number(y+u, m), MODULUS) == 1 for u in OFFSETS):
            return m, y
    raise AssertionError(t)


def triangles(live):
    starts = np.flatnonzero(live[:-FAR] & live[NEAR:NEAR-FAR] & live[FAR:])
    assert len(starts) == 34_420
    lifts = [affine_lift(m) for m in (47, 107, 167)]
    exponents = Counter()
    observed = Counter()
    examples = {}
    largest = 0
    tried = 0
    for t in starts.tolist():
        row = residue_row(t, EXPONENT)
        signs = signature(row)
        observed[signs] += 1
        m, y = choose(t, lifts)
        exponents[m] += 1
        assert residue_row(y, m) == row
        needed = {0, 1, 2, 4}
        for j in range(256):
            start = y+j*MODULUS
            tried += 1
            # Probable-prime flags only schedule the exact checks.
            code = sum(int(fmpz(number(start+u, m)).is_probable_prime()) << i
                       for i, u in enumerate(OFFSETS))
            key = (signs, code)
            if code in needed or key not in examples:
                assert residue_row(start, m) == row
                assert checked(start, m) == code
                examples.setdefault(key, (t, m, start))
                needed.discard(code)
            if not needed:
                break
        assert not needed
        largest = max(largest, j)
    assert len(observed) == 64 and len(examples) == 64*8
    print("Triangle starts, sign patterns, min/max frequencies", len(starts),
          len(observed), min(observed.values()), max(observed.values()))
    print("Exponents", sorted(exponents.items()), "trials", tried, "max j", largest)
    print("Exact residue cases, all sign and status combinations",
          4*len(starts), len(examples))
    print("First all-prime example (original t, exponent, start)",
          next(item for (_, code), item in examples.items() if code == 7))


def main():
    ctx.threads = 1
    start = process_time()
    assert (NEAR, FAR) == (770, 2731) and MODULUS == 2_061_864_035
    for a, b, primes in EDGES:
        gap = b-a
        assert gap//(gap & -gap) == prod(primes)
        assert all(fmpz(p).is_prime() for p in primes)
    live = np.unpackbits(np.frombuffer(remaining_mask(), np.uint8), bitorder="little")
    assert int(live.sum()) == 4_792_240
    pair_checks(live)
    triangles(live)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

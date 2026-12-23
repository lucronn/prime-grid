"""Construct aligned GFN radices, measure 32-bit survival and sample to 36 bits."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, log, prod, sqrt
from random import Random
from struct import pack

from flint import fmpz
from gmpy2 import mpz, powmod_base_list

from gfn_aligned_supply import HIGH, LOW, N, fields
from structure import primes_through, progression_primes


SIZE = 2560
SHIFT = 4096
PRIMES = tuple(fields()[:11])
SURVIVOR_SHA = "6523fe0b34ff0dfab13d566317bb4178664884b984342ef4e35a12b009d4f7b5"
SAMPLE_SHA = "5a39c4a63ea4b8c9a32b058996a25ee4a646c7ad028c09b8d2b1b4935bc2999a"


def axes():
    primes = set(primes_through(20000))

    def side(positions, numerator, denominator, prime):
        values = []
        for i, j in combinations(positions, 2):
            pair = PRIMES[i]*PRIMES[j]
            scale = 64*denominator*pair
            lo = -(-(isqrt(LOW)*numerator)//scale)
            hi = isqrt(HIGH)*numerator//scale
            assert 3 < lo <= hi <= 20000
            for z in range(lo, hi+1):
                if gcd(z, 6) == 1 and (z in primes) == prime:
                    values.append((pair*z, (i, j), z))
        assert len(values) == (2706 if prime else 2885)
        return sorted(values)[:SIZE]

    left = side(range(6, 11), 4, 5, False)
    right = side(range(6), 5, 4, True)
    assert max(z for _, _, z in left) < min(z for _, _, z in right)
    for axis in (left, right):
        assert len({v for v, _, _ in axis}) == SIZE
    assert LOW <= SHIFT*left[0][0]*right[0][0] < SHIFT*left[-1][0]*right[-1][0] <= HIGH
    return left, right


def screen(left, right, moduli):
    """Invert left powers in the modulus, matching zero-free right powers."""
    live = bytearray([1])*(SIZE*SIZE)
    rows = [x for x, _, _ in left]
    cols = [SHIFT*y for y, _, _ in right]
    zeros = hits = 0
    for q in moduli:
        lookup = defaultdict(list)
        for i, x in enumerate(rows):
            z = pow(x, N, q)
            if z:
                lookup[-pow(z, -1, q) % q].append(i*SIZE)
            else:
                zeros += 1
        first = True
        for j, y in enumerate(cols):
            r = pow(y, N, q)
            if not r:
                zeros += 1
                continue
            for offset in lookup.get(r, ()):
                if first:
                    assert pow(rows[offset//SIZE]*y, N, q) == q-1
                    first = False
                live[offset+j] = 0
                hits += 1
    fingerprint = sha256(live).hexdigest()
    print("Progression primes, nonunits, pair hits, live, SHA", len(moduli), zeros, hits,
          live.count(1), fingerprint)
    assert fingerprint == SURVIVOR_SHA and (zeros, hits) == (3582, 1366055)
    return live


def holdout(left, right, live, moduli):
    rng = Random(20261221548)
    ranks = sorted(rng.sample(range(live.count(1)), 2048))
    # Step through the bitmap once, without constructing millions of Python integers.
    offset = 0
    bases, selected = [], []
    for start in range(0, len(live), SIZE):
        row = live[start:start+SIZE]
        end = offset+row.count(1)
        if len(bases) < len(ranks) and ranks[len(bases)] < end:
            indices = [j for j, flag in enumerate(row) if flag]
            while len(bases) < len(ranks) and ranks[len(bases)] < end:
                j = indices[ranks[len(bases)]-offset]
                selected.append(start+j)
                bases.append(mpz(SHIFT*left[start//SIZE][0]*right[j][0]))
        offset = end
    assert len(set(bases)) == 2048
    values = bases.copy()
    struck = {}
    for p in moduli:
        residues = powmod_base_list(values, N, p)
        survivors = []
        for b, r in zip(values, residues, strict=True):
            if r == p-1:
                assert pow(int(b), N, p) == p-1
                struck[b] = p
            else:
                survivors.append(b)
        values = survivors
    trace = b"".join(pack("<IQ", index, struck.get(b, 0))
                     for index, b in zip(selected, bases, strict=True))
    assert sha256(trace).hexdigest() == SAMPLE_SHA
    prob = len(values)/len(bases)
    lower = prob-sqrt(log(20)/(2*len(bases)))
    depth = 81+log(1.25, 2)
    projected = live.count(1)*lower*36/depth
    print("Sample, further primes, survivors, trace SHA", len(bases), len(moduli),
          len(values), sha256(trace).hexdigest())
    print("Survival, one-sided lower, projected survivors, gate",
          prob, lower, projected, lower > .80 and projected > 1_700_000)


def study():
    left, right = axes()
    for axis in (left, right):
        print("Endpoints, distinct small factors", axis[0], axis[-1], len({z for _, _, z in axis}))
    for a, b in ((left[0], right[0]), (left[-1], right[-1])):
        base = SHIFT*a[0]*b[0]
        assert base == SHIFT*a[2]*b[2]*prod(PRIMES[j] for j in a[1]+b[1])
        print("B", base, "bits via log", int(N*log(base, 2))+1)
    primes = progression_primes(2*N, (1 << 36)-1)
    assert primes == [q for q in range(2*N+1, 1 << 36, 2*N) if fmpz(q).is_prime()]
    first = [q for q in primes if q < 1 << 32]
    live = screen(left, right, first)
    holdout(left, right, live, primes[len(first):])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with exact checks enabled")
    study()

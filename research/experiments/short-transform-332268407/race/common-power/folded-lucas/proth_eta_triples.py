"""Recover three eligible prime candidates from the existing 32-byte format."""

import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import comb, factorial, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx, fmpz

from mixed_suffix import check, generate
from proth_eta import COUNT, HERE, LIMIT, MASK, replay_sieve, two_hit_comparison
from proth_eta_band import selected
from proth_eta_band31 import LIVE, OTHER, current_mask
from proth_eta_histogram import (MODULI, decode, direct, eligible_triples, fold,
                                 pack, recover, unpack)
from proth_eta_products import (BAND, BAND31, BAND31_SHA, LE, RECORD_DIGEST,
                               extra_labels)


SHORT = 55 << 20
CLEAN = 4_521_892
OUTSIDE = 483_810
PREFIX_ROWS = bytes.fromhex("fe8410c8d42dc81fa7dc03c5e4d85a4ef206b52fcbdc130b84cee30358892fe0")
FULL_ROWS = bytes.fromhex("d47b8fba73713e86184a9e3be8cbc882c9ba697e66b14b63ccb34933097ad278")
WIDTH = prod(MODULI)


def subsets(rows):
    for k in range(len(rows)+1):
        yield from combinations(rows, k)


def partitions(rows):
    """Assign each row to one of three edges and return their products."""
    if not rows:
        yield 1, 1, 1
        return
    last = rows[-1]
    for a, b, c in partitions(rows[:-1]):
        yield last*a, b, c
        yield a, last*b, c
        yield a, b, last*c


def cap_table(size, clean):
    @lru_cache(None)
    def cap(d):
        if d == 1:
            return clean
        if d > 65536:
            return 1+(size-1)//d
        # Upper bounds on the actual measured maximum, rounded upwards by band.
        for stop, percent in ((100, 101), (2000, 106), (12000, 118), (65536, 148)):
            if d <= stop:
                count = prod(q if q == 9 else q-1 for q in MODULI if d % q == 0)
                return clean*percent//(100*count)
    return cap


def check_caps(exe, mask, size, clean):
    data = bytearray(mask)
    data[size//8:] = bytes((COUNT-size)//8)
    assert int.from_bytes(data, "little").bit_count() == clean
    result = run([exe, *map(str, MODULI)], input=data, capture_output=True, check=True)
    maxima = dict(tuple(map(int, row.split())) for row in result.stdout.splitlines())
    assert maxima.keys() == {prod(s) for s in subsets(MODULI) if prod(s) <= 65536}
    cap = cap_table(size, clean)
    assert len(maxima) == 475 and all(n <= cap(d) for d, n in maxima.items())
    print("Length, eligible, maximum occupancies checked", size, clean, len(maxima))


def bad_triples(size, clean):
    """Upper bounds on ordered triples. All three error events may overlap."""
    cap = cap_table(size, clean)
    unresolved = 0
    for rows in subsets(MODULI):
        # Minimal sets of collisions leaving insufficient product for the sum.
        remaining = WIDTH//prod(rows)
        if remaining > 3*(size-1) or remaining*min(rows) <= 3*(size-1):
            continue
        for a, b, c in partitions(rows):
            unresolved += min((cap(a)-1)*cap(b*c), (cap(b)-1)*cap(a*c),
                              (cap(c)-1)*cap(a*b))
    unresolved *= clean

    # Assign a repeated residue to its later endpoint in the order -1,x,y,z.
    largest = MODULI[-6:]
    lengths = {prod(s): len(s) for s in subsets(largest)}
    hidden = sum(2**lengths[b]*3**lengths[c]*cap(a)*cap(b)*cap(c)
                 for a, b, c in partitions(largest) if a <= size)
    # An ordered true triple still has 6 orderings of a disjoint false triple.
    # See the separate rank and lattice calculation in proth_eta_alias.py.
    alias = 600*6**len(MODULI)*clean//6
    return unresolved, hidden, alias


@ctx.workprec(120)
def forecast(size, clean, other):
    errors = bad_triples(size, clean)
    ordered = clean*(clean-1)*(clean-2)
    good = (ordered-sum(errors))//6
    assert good > 0
    low, high = arb(165)/10**9, arb(167)/10**9
    total = clean+other
    independent, cost = two_hit_comparison(clean, other, low, high)
    # For three specified hits, stop at k=9 extra hits, so j+k <= 12.
    triple = good*low**3*(1-high)**(total-3)
    cost += (total*high)**13/(6*factorial(10))
    for k in range(0, 10, 2):
        cost += ((total*high)**(3+k)*comb(3+k, 2) /
                 (6*factorial(k)*(LIMIT-4-k)))
    squares = arb(clean)/(7*2**31) + arb(other)/(7*LIMIT)
    floor = independent+triple-cost-squares
    assert floor > arb("0.50")
    print("Length, ordered triple losses, good unordered triples", size, errors, good)
    print("Relative upper bounds", [float(arb(n)/ordered) for n in errors])
    print("One/two and triple terms, joint loss, square risk, modeled floor",
          *map(float, (independent, triple, cost, squares, floor)))


def rebuild(mask):
    possible = replay_sieve(int.from_bytes(MASK.read_bytes(), "little"))
    remaining = bytearray(possible.to_bytes(COUNT//8, "little"))
    for path, digest in ((BAND, RECORD_DIGEST), (BAND31, BAND31_SHA)):
        data = path.read_bytes()
        assert sha256(data).hexdigest() == digest
        for t, _ in LE.iter_unpack(data):
            remaining[t//8] &= ~(1 << (t % 8))
    for t in extra_labels():
        remaining[t//8] &= ~(1 << (t % 8))
    assert sha256(remaining[:SHORT//8]).hexdigest() == (
        "5364f246ec0e97e3be1f1c3d2153e14f10e45ac11bd07533acb63c1de0662e0d")
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"classes"
        run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             str(HERE/"proth_eta_classes.cpp"), "-o", exe], check=True)
        for size, clean, outside, expected in (
                (SHORT, CLEAN, OUTSIDE, PREFIX_ROWS), (COUNT, LIVE, OTHER, FULL_ROWS)):
            check_caps(exe, mask, size, clean)
            bits = int.from_bytes(remaining[:size//8], "little")
            live = int.from_bytes(mask[:size//8], "little")
            assert bits & live == live and bits.bit_count() == clean+outside
            assert pack(tuple(fold(bits, q) for q in MODULI)) == expected
            print("Length and verified endpoint bytes", size, expected.hex())


def controls(mask, size, known):
    rng = Random(592021)
    successes = 0
    first = None
    start = perf_counter()
    for _ in range(1000):
        labels = set()
        while len(labels) < 3:
            x = rng.randrange(size)
            if selected(mask, x):
                labels.add(x)
        expected = tuple(sorted(labels))
        rows = direct(expected)
        enough = prod(q for q, row in zip(MODULI, rows, strict=True)
                      if row.bit_count() == 3) > 3*(size-1)
        residual = bytes(a ^ b for a, b in zip(pack(rows), known, strict=True))
        restored = unpack(bytes(a ^ b for a, b in zip(residual, known, strict=True)))
        answers = eligible_triples(restored, mask, size)
        if not enough or max(r.bit_count() for r in restored) < 4:
            assert not answers
            continue
        assert expected in answers and decode(restored) is None
        for answer in answers:
            assert pack(direct(answer)) == pack(rows)
        if len(answers) == 1:
            successes += 1
            if first is None:
                first = expected, residual.hex()
    assert successes > 900
    print("Length, unique planted triples per 1000, elapsed", size, successes,
          round(perf_counter()-start, 3))
    print("First synthetic triple and residual", first)


def complete_examples():
    """Compute the actual residual on short progressions, then prove the decoded primes."""
    cases = [(19, 13), (21, 21), (59, 55), (61, 55), (63, 55), (75, 55), (85, 55)]
    verified = 0
    for m, size in cases:
        known, residual, expected = [], [], []
        mask = bytearray((size+7)//8)
        for t in range(size):
            n = 1+((2+3*t) << m)
            if fmpz(n).is_prime():
                expected.append(t)
            rough = n
            for p in (5, 7, 11, 13):
                while rough % p == 0:
                    rough //= p
            if rough == n:
                mask[t//8] |= 1 << (t % 8)
            if isqrt(n//rough)**2 != n//rough:
                continue
            known.append(t)
            if m <= 21:
                residual.extend(t for d in range(2, isqrt(rough)+1) if rough % d == 0)
            else:
                divisors = [1]
                for p, e in fmpz(rough).factor():
                    divisors = [d*int(p)**i for d in divisors for i in range(e+1)]
                residual.extend(t for d in divisors if 1 < d < rough//d)
        endpoints = pack(direct(known))
        tail = pack(direct(residual))
        rows = unpack(bytes(a ^ b for a, b in zip(endpoints, tail, strict=True)))
        found = eligible_triples(rows, mask, size)
        assert len(expected) == 3 and found == [tuple(expected)]
        for t in found[0]:
            multiplier = 2+3*t
            shift = (multiplier & -multiplier).bit_length()-1
            h = multiplier >> shift
            cert = generate(h, m+shift, 1)
            assert cert and check(h, m+shift, 1, cert)
            verified += 1
    print("Complete short progressions and independently confirmed primes", len(cases), verified)


def boundaries():
    # Directly enumerate triples on a short interval, without assuming uniqueness.
    mask = bytes([255])*(COUNT//8)
    table = {}
    for triple in combinations(range(20), 3):
        key = pack(direct(triple))
        table.setdefault(key, []).append(triple)
    for key, expected in table.items():
        assert eligible_triples(unpack(key), mask, 20) == expected
    left = (0, 5_195_899, 5_412_237)
    right = (1_492_309, 2_056_560, 7_059_267)
    assert sum(left) == sum(right) and direct(left) == direct(right)
    assert eligible_triples(unpack(pack(direct(left))), mask, SHORT) == [left, right]
    # Exercise both upper endpoints, then a collision in the first six rows.
    for triple in ((0, 1, SHORT-1), (0, 1, COUNT-1), (0, 1, prod(MODULI[:6]))):
        assert triple in eligible_triples(unpack(pack(direct(triple))), mask)
    # Each row has a repeated residue, so none can determine the sum.
    weak = (0, prod(MODULI[:7]), prod(MODULI[-5:]))
    assert not eligible_triples(unpack(pack(direct(weak))), mask)
    print("Exhaustive short triples, ambiguous pair and interval endpoints", len(table))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Recompute masks and maxima")
    parser.add_argument("--residual", type=Path, help="32 bytes for the 55/64 prefix only")
    args = parser.parse_args()
    forecast(SHORT, CLEAN, OUTSIDE)
    forecast(COUNT, LIVE, OTHER)
    boundaries()
    complete_examples()
    active = current_mask()
    if args.rebuild:
        rebuild(active)
    controls(active, SHORT, PREFIX_ROWS)
    controls(active, COUNT, FULL_ROWS)
    if args.residual:
        recover(unpack(args.residual.read_bytes()), unpack(PREFIX_ROWS), SHORT)

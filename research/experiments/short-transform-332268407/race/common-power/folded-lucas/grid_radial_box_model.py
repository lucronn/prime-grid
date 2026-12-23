"""Exact-period controls for using nearby prime flags to predict a missing corner."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from math import isqrt, prod
from pathlib import Path
from struct import iter_unpack, pack

from flint import arb, ctx, fmpz
import numpy as np

from grid_radial_box_transfer import (COUNT, ELIGIBLE as BEFORE, END, EXPONENT, FIRST, LENGTH,
                                      STOP, STRIDES, TARGET, confirm_row, line, remaining_mask as previous)
from grid_strip_holdout import Score, small_primes
from proth_eta_artin import clear

OTHERS = tuple(a for a in STRIDES if a != TARGET)
LINES = (*OTHERS, TARGET)
TOP = 1 << len(OTHERS)
LIMITS = [isqrt(1+(END-1)*a) for a in LINES]
START = FIRST+3*LENGTH
PAIR_FILE = Path(__file__).with_suffix(".pairs")
PAIR_HASH = "e4f263bf21585bca1d54fbd16f37b57135c18e81bd9ec2c358f5418eb83d1793"
MASK_HASH = "47785b9f812a3105a1f447a53d1c3f62466c9f5711bb2833afad6fb9df861ca3"
ELIGIBLE = 4_788_540


def rates(primes):
    """For primes with no collisions the only input is the number of tests."""
    denominator = fmpz(1)
    numerators = [fmpz(1) for _ in range(9)]
    for start in range(0, len(primes), 1024):
        group = primes[start:start+1024]
        denominator *= prod(group)
        for k in range(1, 9):
            numerators[k] *= prod(p-k for p in group)
    return [arb(1)] + [arb(n)/arb(denominator) for n in numerators[1:]]


def table(condition):
    """Subset pass probabilities, then invert to obtain all exact bit patterns."""
    cut = max(491, max(condition))
    primes = list(small_primes(max(LIMITS)))
    prefix = [p for p in primes if p <= cut]
    intervals = []
    for bound in sorted(LIMITS):
        active = sum(1 << i for i, end in enumerate(LIMITS) if end >= bound)
        intervals.append((active, rates([p for p in primes if cut < p <= bound])))
        cut = bound
    roots = {p: [None if a % p == 0 else -pow(a, -1, p) % p for a in LINES] for p in prefix}
    probs = []
    for mask in range(2*TOP):
        digits = [i for i in range(8) if mask & (1 << i)]
        numerator = denominator = 1
        for p, row in roots.items():
            avoid = {row[i] for i in digits}
            fixed = p in condition and row[-1] is not None
            if fixed:
                avoid.add(row[-1])
            avoid.discard(None)
            numerator *= p-len(avoid)
            denominator *= p-int(fixed)
        value = arb(numerator)/arb(denominator)
        for active, ratio in intervals:
            value *= ratio[(active & mask).bit_count()]
        probs.append(value)
    for i in range(8):
        bit = 1 << i
        for mask in range(2*TOP):
            if not mask & bit:
                probs[mask] -= probs[mask | bit]
    assert all(p > 0 for p in probs) and 1 in sum(probs)
    return probs


def predictors():
    aligned = {int(p) for a in OTHERS for p, _ in fmpz(abs(TARGET-a)).factor() if TARGET % int(p)}
    assert aligned == {7, 13}
    assert max(int(p) for a, b in combinations(STRIDES, 2)
               for p, _ in fmpz(b-a).factor() if b % int(p)) == 491
    for name, condition in (("raw", {2}), ("shared", aligned), ("251", set(small_primes(251))),
                            ("4096", set(small_primes(4096)))):
        mass = table(condition)
        target = sum(mass[TOP:])

        def ratio(masks):
            hit = sum(mass[TOP+m] for m in masks)
            return hit / ((hit+sum(mass[m] for m in masks))*target)

        gains = [ratio([m]) for m in range(TOP)]
        best = max(range(TOP), key=lambda m: float(gains[m]))
        assert all(gains[best] > v for m, v in enumerate(gains) if m != best)
        assert best == (33 if name == "raw" else 0)
        print(name, "baseline", float(target), "best mask", [a for i, a in enumerate(OTHERS) if best >> i & 1],
              "best lift", gains[best].str(13))
        print("At least 1, 4, 7", [ratio([m for m in range(TOP) if m.bit_count() >= j]).str(10)
                                   for j in (1, 4, 7)])
        if name == "4096":
            assert gains[best] < (arb(7)/4096).exp()
    gain = (arb(ELIGIBLE-1)/STOP).exp()-1
    print("Upper relative percent gain from every other first strike", (100*gain).str(11))


def independent_range():
    """Fix the two predicted masks before revealing the fourth range's target row."""
    first = START
    end = first+LENGTH
    assert first % 2 == 0 and (end-1) < 3*FIRST
    # For old scale u, new scale v and a*u=b*v, a/b must equal 2.
    assert {a/b for a in STRIDES for b in STRIDES
            if 1 < a/b <= (end-1)/FIRST} == {2}
    mask = np.zeros(LENGTH//2, np.uint8)
    for i, a in enumerate(OTHERS):
        mask |= line(a, first)[1::2].astype(np.uint8) << i
    two = mask == 33
    dark = mask == 0
    r = np.arange(first+1, end, 2)
    direct = (r % 7 != 3) & (r % 13 != 9)
    assert not (two & ~direct).any()
    actual = line(TARGET, first)[1::2]
    assert not (actual & ~direct).any()
    through = direct.copy()
    for p in small_primes(4096):
        if TARGET % p:
            through[(-pow(TARGET*2, -1, p)*(1+TARGET*(first+1))) % p::p] = False
    assert not (actual & ~through).any()
    all_positions = np.ones_like(actual)
    blocks = np.arange(0, len(actual), 4096)
    for name, eligible in (("raw", all_positions), ("7 and 13", direct), ("4096", through)):
        for rule, selected in (("two", two), ("all dark", dark), ("direct", direct)):
            if rule == "direct" and name != "raw":
                continue
            score = Score()
            score.add(*(np.add.reduceat(bits, blocks, dtype=np.int64)
                        for bits in (eligible, eligible & selected, actual, actual & selected)))
            score.report((name, rule))
    assert (int(actual.sum()), int(two.sum()), int((actual & two).sum())) == (711605, 47672, 10188)
    confirm_row(actual, START+1, 2)
    return mask, actual


def verify(before, data):
    if sha256(data).hexdigest() != PAIR_HASH:
        raise ValueError("Odd progression divisor list changed")
    last = 1+TARGET*START
    pairs = list(iter_unpack("<IQ", data))
    for t, q in pairs:
        assert last < q < 1+TARGET*(START+LENGTH)
        assert (q-1) % (2*TARGET) == TARGET
        assert t < COUNT and before[t//8] & (1 << (t % 8))
        assert fmpz(q).is_prime() and (1+(2+3*t)*pow(2, EXPONENT, q)) % q == 0
        last = q
    after = clear(before, pairs)
    if sha256(after).hexdigest() != MASK_HASH:
        raise ValueError("Final eligibility mask changed")
    assert int.from_bytes(after, "little").bit_count() == BEFORE-len(pairs) == ELIGIBLE
    print("Verified new exclusions, final survivors", len(pairs), ELIGIBLE)
    return after


def remaining_mask():
    return verify(previous(), PAIR_FILE.read_bytes())


def check_divisors(mask, actual):
    before = previous()
    counts = Counter()
    data = bytearray()
    for i in np.flatnonzero(actual).tolist():
        q = 1+TARGET*(START+1+2*i)
        h = q-pow(2, q-1-EXPONENT, q)
        if h >= 3*COUNT or h % 3 != 2:
            continue
        t = h//3
        if before[t//8] & (1 << (t % 8)):
            data.extend(pack("<IQ", t, q))
            counts[int(mask[i])] += 1
    verify(before, data)
    assert counts[33] == 2 and counts[0] == 33
    t, q = 5_553_359, 37_666_260_061
    assert (t, q) in list(iter_unpack("<IQ", data))
    assert mask[((q-1)//TARGET-START-1)//2] == 33
    label = 1+(fmpz(2+3*t) << EXPONENT)
    assert label % q == 0 and pow(2, EXPONENT, q) == 12_147_507_964
    if PAIR_FILE.exists():
        assert PAIR_FILE.read_bytes() == data
    else:
        PAIR_FILE.write_bytes(data)


def exchangeability():
    """Enumerate actual translates over a small complete period, keeping first factors."""
    primes = (5, 7, 11, 13, 17)
    rows = np.arange(prod(primes))
    labels = 1+((2+3*(rows[:, None]+np.arange(4))) << 13)
    factors = np.zeros(labels.shape, np.int8)
    for p in reversed(primes):
        factors[labels % p == 0] = p
    events = Counter(tuple(row) for row in factors.tolist())
    for order in permutations(range(4)):
        assert all(events[tuple(outcome[i] for i in order)] == count
                   for outcome, count in events.items())
    adaptive = Counter()
    for result, weight in events.items():
        known = []
        remaining = [0, 1, 2, 3]
        while remaining:
            i = remaining.pop((2+sum(known)) % len(remaining))
            known.append(result[i])
        adaptive[tuple(known)] += weight
    assert adaptive == events
    print("Period, first-factor states, orders and adaptive policy", len(rows), len(events), 24, "passed")


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    exchangeability()
    predictors()
    check_divisors(*independent_range())

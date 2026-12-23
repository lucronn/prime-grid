"""Whole-key sign constraints for uniquely presented shift-four products."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from time import process_time

import gmpy2 as mp
import numpy as np

from gfn_discovery_star_rectangles import POOL, matrix
from gfn_shift_four import ENDS, axis, census
from structure import primes_through


STOP = 13 << 56
SCALE = 1 << 30
BINS = 32
SHARED = [5, 7, 11, 13, 17, 19, 29, 31, 37, 41, 43, 47, 61, 67, 107, 127, 191]


def bits(mask):
    while mask:
        place = mask & -mask
        yield place.bit_length()-1
        mask ^= place


def columns(rows, width):
    """Transpose augmented mask rows with an all-one constant column."""
    result = [(1 << len(rows))-1]+[0]*width
    for i, row in enumerate(rows):
        for p in bits(row):
            result[1+p] |= 1 << i
    return result


def basis(packed, active, target):
    """Solve all homogeneous equations via relations among the columns."""
    pivots = {}
    chosen = 0
    excluded = 0
    representable = True
    for j, column in enumerate(packed):
        value = active & column
        relation = 1 << j
        while value:
            position = value.bit_length()-1
            if position not in pivots:
                pivots[position] = value, relation
                chosen |= 1 << position
                break
            other, witness = pivots[position]
            value ^= other
            relation ^= witness
        if not value:
            excluded |= relation
            if (target & relation).bit_count() % 2:
                representable = False
    pinned = ((1 << len(packed))-1) ^ excluded
    return chosen, pinned >> 1, representable


def direct(rows, target, width):
    """Independent sparse row elimination at sampled stars."""
    pivots = {}
    for row in rows:
        x = (row << 1) | 1
        while x:
            j = x & -x
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]

    def belongs(value):
        while value:
            j = value & -value
            if j not in pivots:
                return False
            value ^= pivots[j]
        return True

    known = sum(1 << i for i in range(width) if belongs(2 << i))
    return len(pivots), known, belongs(target)


def toy():
    checked = 0
    for mask in range(1, 256):
        rows = list(bits(mask))
        packed = columns(rows, 3)
        for own in range(8):
            target = 1+2*own
            chosen, known, affine = basis(packed, packed[0], target)
            size = chosen.bit_count()
            assert direct(rows, target, 3) == (size, known, affine)
            r = size-int(affine)
            assert direct([rows[i] for i in bits(chosen)], target, 3)[0] == size
            same = [s for s in range(8) if all(((v ^ rows[0]) & s).bit_count() % 2 == 0
                                               for v in rows)]
            assert known == sum(1 << j for j in range(3) if all((s >> j) % 2 == 0 for s in same))
            for parity in (0, 1):
                isolated = sum(all(((own ^ v) & s).bit_count() % 2 != parity for v in rows)
                               for s in range(8))
                assert isolated == (0 if affine and not parity else 2**(3-r))
                checked += 1
    # Rank one can leave even a very long list entirely monochromatic.
    assert basis(columns([7]*100, 3), (1 << 100)-1, 1)[0].bit_count() == 1
    print("Exact small stars and parities", checked)


def composite_controls():
    totals = Counter()
    for d in (4, 8, 16, 32):
        for k in range(1, 151):
            q = 1+2*d*k
            if mp.is_prime(q):
                continue
            for value in range(1, min(q, 512)):
                if pow(16*value, d, q) == q-1:
                    assert mp.jacobi(value, q) == (-1)**k
                    totals[d, k % 2] += 1
    assert sum(totals.values()) > 0
    print("Composite positive controls by degree and parity", dict(totals))


def large_sieve(primes, powers=44):
    """Round product sizes up and sieve weights down. Return best integer cap."""
    sums = [0]*(powers*BINS+1)
    sums[0] = SCALE
    for p in primes:
        cost = (p**BINS-1).bit_length()
        for i in range(len(sums)-1, cost-1, -1):
            sums[i] += sums[i-cost]*(p+1)//(p-1)
    cap = min(((STOP-2+4**b)*SCALE//sum(sums[:b*BINS+1]), b,
                sum(sums[:b*BINS+1])) for b in range(powers+1))
    return cap


def crt_prefix(primes):
    modulus = classes = 1
    best = STOP, 0
    for i, p in enumerate(primes):
        modulus *= p
        classes *= (p-1)//2
        best = min(best, ((STOP-2+modulus)//modulus*classes, i+1))
    return best


def exact_weight(primes, power):
    """Common-denominator polynomial product, truncated at the specified cutoff."""
    result = [1]+[0]*(power*BINS)
    denominator = 1
    for p in reversed(primes):
        degree = (p**BINS).bit_length()
        first = [w*(p-1) for w in result]
        for i, weight in enumerate(result[:-degree]):
            first[i+degree] += weight*(p+1)
        result = first
        denominator *= p-1
    return Fraction(sum(result), denominator)


def per_key_prices():
    """Use only the frozen minimum pinned counts, support ranges and intersection."""
    bounds = []
    for greatest, count in ((2017, 260), (1619, 223)):
        candidates = [p for p in primes_through(greatest)[2:] if p not in SHARED]
        worst = sorted(SHARED+candidates[-(count-len(SHARED)):])
        assert len(worst) == count
        cap, power, weight = large_sieve(worst)
        exact = exact_weight(worst, power)
        assert Fraction(weight, SCALE) <= exact
        other = (STOP-2+4**power)//exact
        assert other <= cap
        bounds.append(cap)
        print("Max p, count, power, scaled weight, cap, exact alternative",
              greatest, count, power, weight, cap, other)
    share = Fraction(sum(bounds), 2*(STOP-1))
    price = share*Fraction("1955.374023634318")
    print("Fraction, linear years, hours, allowed seconds per raw k",
          float(share), float(price), float(price*8766), float(price*31557600/(STOP-1)))
    for total in ("112524.691365", "113642.000729"):
        fraction = price/Fraction(total)
        print("Linear percent and speedup ceiling", float(100*fraction), float(1/(1-fraction)))


def sieve_controls():
    primes = [5, 7, 11, 13, 17]
    size = prod(primes)
    legal = [k for k in range(size) if all(mp.jacobi(1+(k << 24), p) == 1 for p in primes)]
    assert len(legal) == prod((p-1)//2 for p in primes)
    for b in range(1, 18):
        _, best, weight = large_sieve(primes, powers=b)
        subsets = (s for r in range(6) for s in combinations(primes, r))
        full = sum(SCALE*prod(p+1 for p in s)//prod(p-1 for p in s)
                   for s in subsets if prod(s) <= 2**best)
        assert weight <= full
    print("Full-period degrees, length and valid positions", primes, size, len(legal))


def axis_masks(factors, index):
    rows = []
    for row in factors:
        mask = 0
        for p in row:
            if p != 2:
                mask ^= 1 << index[p]
        rows.append(mask)
    return rows


def absolute_gram(rows):
    """Each dot product of signed rows is width less twice their Hamming distance."""
    count, width = rows.shape
    packed = [int.from_bytes(row, "little") for row in np.packbits(rows, axis=1)]
    sums = [width]*count
    for i, row in enumerate(packed):
        for j in range(i):
            entry = abs(width-2*(row ^ packed[j]).bit_count())
            sums[i] += entry
            sums[j] += entry
    worst = int(np.argmax(sums))
    signed = rows.astype(np.int16)*2-1
    assert np.abs(signed @ signed[worst]).sum() == max(sums)
    return max(sums)


def degree_checks(multiplicity):
    for name, board in (("left", multiplicity), ("right", multiplicity.T)):
        private = board == 1
        degrees = private.sum(axis=1)
        repeated = (board > 1).sum(axis=1)
        assert degrees.sum() == 3_343_618 and repeated.sum() == 531_601
        print(name, "private min, max, sum, squared sum, max absolute Gram row sum",
              degrees.min(), degrees.max(), degrees.sum(), degrees @ degrees, absolute_gram(private))
        print(name, "repeated min, max, sum, squared sum", repeated.min(), repeated.max(),
              repeated.sum(), repeated @ repeated)
        print(name, "private degree SHA256 by ascending key", sha256(degrees.astype("<u2")).hexdigest())
        sizes = np.array([50, 100, 200, 300, 400, 500, 600, 800, 1000, 1200])
        print(name, "sums of lowest degrees at", sizes.tolist(),
              np.sort(degrees).cumsum()[sizes-1].tolist())


def summary(name, keys, own, opposite, adjacency, primes):
    width = len(primes)
    packed = columns(opposite, width)
    records = []
    common = [(1 << width)-1]*4
    for i, row in enumerate(np.packbits(adjacency, axis=1, bitorder="little")):
        active = int.from_bytes(row, "little")
        count = active.bit_count()
        target = 1+2*own[i]
        assert count
        for repeat in range(4):
            chosen, known, affine = basis(packed, active, target)
            size = chosen.bit_count()
            if i % 97 == 0:
                expected = size, known, affine
                assert direct([opposite[j] for j in bits(active)], target, width) == expected
                assert direct([opposite[j] for j in bits(chosen)], target, width) == expected
            common[repeat] &= known
            if not repeat:
                records.append((count, size-1, size-int(affine), int(affine), known.bit_count()))
            active ^= chosen
    print(name, "degree, difference rank, product rank, affine, pinned ranges",
          [(min(seq), max(seq)) for seq in zip(*records)])
    print(name, "key at minimum difference rank", keys[min(range(len(keys)), key=lambda i: records[i][1])])
    print(name, "rank records <u2 SHA256", sha256(np.array(records, dtype="<u2")).hexdigest())
    print(name, "uniform isolation sums at even/odd k",
          [sum(2**(-r) for _, _, r, affine, _ in records if parity or not affine) for parity in (0, 1)])
    print(name, "cumulative anchors at 0,1,2,3 losses",
          [int.bit_count(intersection(common[:j])) for j in range(1, 5)])
    return records, common


def intersection(masks):
    mask = masks[0]
    for other in masks[1:]:
        mask &= other
    return mask


def main():
    parser = ArgumentParser()
    parser.add_argument("--bounds", action="store_true", help="only reprice the archived star statistics")
    parser.add_argument("--degrees", action="store_true", help="only rebuild the degree and Gram statistics")
    args = parser.parse_args()
    if args.bounds:
        per_key_prices()
        return
    if not args.degrees:
        toy()
        composite_controls()
        sieve_controls()
    x, left = axis(237377, 247389)
    y, right = axis(219468, 228725)
    primes = sorted({p for row in left+right for p in row if p != 2})
    index = {p: i for i, p in enumerate(primes)}
    u = axis_masks(left, index)
    v = axis_masks(right, index)
    live = census(x, y)[:POOL]
    assert int(live[-1]) == ENDS[-1]
    multiplicity = matrix(x, y, live)
    if args.degrees:
        degree_checks(multiplicity)
        return
    unique = multiplicity == 1
    assert int(unique.sum()) == 3_343_618
    print("Unique degree totals and all incidence counts",
          int(unique.sum()), int((multiplicity > 0).sum()), len(primes))
    start = process_time()
    first, anchors = summary("left", x, u, v, unique, primes)
    second, reverse = summary("right", y, v, u, unique.T, primes)
    assert min(r[-1] for r in first) == 260 and min(r[-1] for r in second) == 223
    assert [primes[i] for i in bits(anchors[0] & reverse[0])] == SHARED
    assert max(map(max, left)) == 1619 and max(map(max, right)) == 2017
    print("Rank and selected replays CPU", process_time()-start)
    records = first+second
    print("Scaled union over all k for fair signs, by loss count",
          [(b, STOP*sum(sum(comb(r, j) for j in range(b+1))/2**r for _, _, r, _, _ in records))
           for b in (0, 4, 8, 16, 32)])
    for j in range(1, 5):
        mask = intersection(anchors[:j]+reverse[:j])
        common = [primes[i] for i in bits(mask)]
        prefix = next((i for i, p in enumerate(primes) if p not in common), len(primes))
        limit, power, weight = large_sieve(common)
        print("Losses, shared count, prefix length, highest pinned prime", j-1, len(common),
              prefix, max(common, default=0))
        print("Sieve limit, Q exponent, denominator, raw fraction, linear years, CRT",
              limit, power, weight, limit/(STOP-1), 1955.374023634318*limit/(STOP-1),
              crt_prefix(common))
        print("Pinned set", common)
    per_key_prices()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    main()

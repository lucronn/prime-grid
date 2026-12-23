"""Share seed powers without dropping any clipped or rectangular GFN key."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from ctypes import POINTER, c_uint32, c_uint64
from decimal import Decimal as D, localcontext
from heapq import heappop, heappush
from itertools import combinations
from math import gcd, isqrt, prod
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

import gfn_clipped as clipped
import gfn_rectangle as rectangle
import gfn_scaled_join as reference
from gfn_bases import L, YEAR
from gfn_joint_quota import BAND, Terms
from structure import primes_through


def parity_rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            j = v.bit_length()-1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def connected(left, right):
    # The clipped intervals decrease with x. Check coverage and consecutive overlap.
    previous = len(right)
    for x in left:
        first = bisect_left(right, (clipped.LOW+x-1)//x)
        stop = bisect_right(right, clipped.HIGH//x)
        assert first < stop and (stop == len(right) if x == left[0] else stop > previous)
        previous = first
    assert previous == 0


def decompose(axes, split):
    primes = primes_through(isqrt(max(axes)))
    factors = []
    for value in axes:
        row = []
        for p in primes:
            if p*p > value:
                break
            while value % p == 0:
                value //= p
                row.append(p)
        if value > 1:
            row.append(value)
        factors.append(row)
    assert [prod(row) for row in factors] == axes
    counts = Counter(p for row in factors for p in set(row))
    cols = {p:i for i, p in enumerate(sorted(counts))}
    vectors = []
    for row in factors:
        v = 0
        for p in row:
            v ^= 1 << cols[p]
        vectors.append(v)
    rank = parity_rank(vectors)
    differences = parity_rank(v ^ vectors[0 if i < split else split] for i, v in enumerate(vectors))
    unique = 0
    for i, row in enumerate(factors):
        if any(counts[p] == 1 for p in row):
            factors[i] = [axes[i]]
            unique += 1
    print("Distinct primes, parity rank, within-side difference rank, single-axis seeds",
          len(counts), rank, differences, unique)
    return factors, rank


def frequent_pairs(rows, add):
    members = defaultdict(set)
    for i, row in enumerate(rows):
        for pair in combinations(row, 2):
            members[pair].add(i)
    heap = []
    for pair, ids in members.items():
        if len(ids) >= 2:
            heappush(heap, (-len(ids), pair))
    rounds = 0
    while heap:
        negative, pair = heappop(heap)
        if -negative != len(members[pair]):
            continue
        add(*pair)
        rounds += 1
        changed = set()
        for i in sorted(members[pair]):
            row = rows[i]
            old = set(combinations(row, 2))
            row.remove(pair[0])
            row.remove(pair[1])
            row.append(prod(pair))
            row.sort()
            new = set(combinations(row, 2))
            for item in old-new:
                members[item].remove(i)
            for item in new-old:
                members[item].add(i)
            changed.update(old | new)
        for item in changed:
            if len(members[item]) >= 2:
                heappush(heap, (-len(members[item]), item))
    return rounds


def plan(axes, factors, greedy):
    rows = [row.copy() for row in factors]
    seeds = sorted({value for row in rows for value in row})
    values = seeds.copy()
    indices = {v:i for i, v in enumerate(values)}
    products = []
    depths = [0]*len(seeds)

    def add(a, b):
        if a*b in indices:
            return
        i, j = indices[a], indices[b]
        indices[a*b] = len(values)
        values.append(values[i]*values[j])
        products.append((i, j))
        depths.append(max(depths[i], depths[j])+1)

    rounds = frequent_pairs(rows, add) if greedy else 0
    for row in rows:
        x = row[0]
        for y in row[1:]:
            add(x, y)
            x *= y
    outputs = [indices[x] for x in axes]
    assert [values[i] for i in outputs] == axes
    uses = Counter(outputs)
    for i, j in products:
        uses.update((i, j))
    assert len(uses) == len(values)
    words = [*seeds, *(v for pair in products for v in pair), *outputs]
    program = (c_uint32*len(words))(*words)
    print("Greedy, seeds, rounds, products, depth, max uses, cache bytes, program bytes",
          greedy, len(seeds), rounds, len(products), max(depths), max(uses.values()),
          12*len(values), 4*len(words))
    return len(seeds), len(products), program


def replay(lib, k, shift, left, right, plans):
    m, n = len(left), len(right)
    q = (k << 23)+1
    count = 1+2*(m+n)
    data = reference.run(lib.keys, (k, shift, m, n), [*left, *right], count)
    xs = [pow(x, L, q) for x in left]
    ys = [pow(y, L, q) for y in right]
    factor = pow(1 << shift, L, q)
    prefix = [1]
    for y in ys:
        prefix.append(prefix[-1]*y % q)
    total = prefix[-1]
    expected = [total*reference.RADIX % q]
    for x in xs:
        expected.extend((x*reference.RADIX % q, x*factor*total*reference.RADIX % q))
    suffix = 1
    for j in reversed(range(n)):
        expected.extend((ys[j]*reference.RADIX % q, -prefix[j]*suffix*reference.RADIX % q))
        suffix = suffix*ys[j] % q
    # The original power routine emits shifted X. Every final key is identical.
    for i, x in enumerate(xs):
        assert data[1+2*i] == expected[1+2*i]*factor % q
        data[1+2*i] = x*reference.RADIX % q
    assert data == expected
    for seeds, nodes, program in plans:
        result = (c_uint64*(2*count))()
        lib.seed_keys(k, shift, m, n, seeds, nodes, program, result)
        actual = [result[j]+(result[j+1] << 64) for j in range(0, 2*count, 2)]
        assert actual == expected
    hits = reference.join(data[2:1+2*m:2], data[-1:2*m+1:-2])
    confirmed = sum(pow(left[i]*right[j] << shift, L, q) == q-1 for i, j in hits)
    print("Shift, k, nonunit, provisional, confirmed", shift, k, gcd(total, q) != 1,
          len(hits), confirmed)
    return len(hits)


def price(family, axes, ratio):
    fast, fixed = rectangle.prices(family.SHIFT)
    premium = 1 if family is clipped else 2
    unit = D(str(BAND))/(1 << 38)
    target = rectangle.POOLED*D(".95")
    records = []
    for bits in range(70, 83):
        jobs, previous, score = rectangle.quota(bits, Terms(), family.LIVE)
        base = (fast*jobs*(100+premium)/100+fixed)/YEAR
        screen = 4*unit*axes*((1 << (bits-23))-512)/YEAR
        records.append((base, screen, bits))
        if bits == 77:
            print("At 77 bits, tests, adjacent scores, base, original screen",
                  jobs, round(previous, 14), round(score, 14), round(base, 6), round(screen, 6))
    print("Original grid minimum", min((base+screen, b) for base, screen, b in records))
    for percent in (0, 5, 10):
        overhead = D(percent)/100
        threshold = min(((1+overhead+(base-target)/screen)/ratio, b) for base, screen, b in records)
        projected = min((base+screen*(1+overhead-D(".8")*ratio), b) for base, screen, b in records)
        print("Extra %, required scalable share, depth, years at .8, depth",
              percent, round(threshold[0], 8), threshold[1], round(projected[0], 4), projected[1])
    if family is clipped:
        stress = Terms(2, .80, 1.10, 200, .99)
        jobs, previous, score = rectangle.quota(77, stress, family.LIVE)
        screen = 4*unit*axes*((1 << 54)-512)*(D("1.05")-D(".8")*ratio)
        total = (fast*jobs*D("1.01")+fixed+screen)/YEAR
        print("Stress 77, jobs, adjacent scores, years", jobs, round(previous, 14),
              round(score, 14), round(total, 4))


def study(family, lib):
    left, right = family.axes()
    axes = left+right
    m, n = len(left), len(right)
    assert len(set(axes)) == m+n
    start = process_time()
    if family is clipped:
        connected(left, right)
    factors, rank = decompose(axes, m)
    plans = [plan(axes, factors, greedy) for greedy in (False, True)]
    print("Setup CPU", process_time()-start)
    bits = 76 if family is clipped else 77
    k, _ = reference.prime_control(lib, bits, family.SHIFT)
    middle = 3 << (bits-25)
    while not fmpz((middle << 23)+1).is_prime():
        middle += 1
    bad = middle+(3-middle) % 5
    assert ((bad << 23)+1) % 5 == 0 and any(y % 5 == 0 for y in right)
    positions = [k, middle, bad]
    if family is clipped:
        positions.append(reference.prime_control(lib, 77, family.SHIFT)[0])
    confirmations = sum(replay(lib, pos, family.SHIFT, left, right, plans) for pos in positions)
    overhead = 3*n-5+m
    original = 23*(m+n)+overhead
    totals = [23*(seeds+1)+nodes+overhead+1 for seeds, nodes, _ in plans]
    assert rank <= plans[0][0] == plans[1][0]
    # One encoded direct power per provisional match in both arms.
    ratio = 1-D(len(positions)*min(totals)+23*confirmations)/(len(positions)*original+23*confirmations)
    print("Reference, prefix, frequent, arithmetic reduction", original, *totals, float(ratio))
    if family is clipped:
        assert ratio >= D(".40")
    price(family, m+n, ratio)


def main():
    with TemporaryDirectory() as folder, localcontext() as ctx:
        ctx.prec = 55
        lib = reference.build(folder)
        lib.seed_keys.argtypes = [c_uint64]+[c_uint32]*5+[POINTER(c_uint32), POINTER(c_uint64)]
        lib.seed_keys.restype = None
        for family in (clipped, rectangle):
            study(family, lib)


if __name__ == "__main__":
    main()

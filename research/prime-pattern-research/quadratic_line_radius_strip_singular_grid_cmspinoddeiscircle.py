"""A constant term for all wheel positions using one norm-one field word."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import ceil
from operator import xor
from random import Random

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle import small_grids
from quadratic_line_radius_strip_singular_grid_cmspinoddeisstop import centered_slots
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel import (
    D_BITS, K, SLICES, TINY, WIDTHS, fractions, moments, primes_through, split,
)
from theta_decode import powers

ORDER = (1 << 24)+1
SCALE = 1 << 96
LOSS = F(1, 1 << 99)+F(1, 1 << 128)+F(1, 1 << 220)
GOAL = F(505, 1000)
PARTS = 32


def lower_terms(mean, upper, pair, parts):
    """Return (empty, one or two, singleton) probability lower triples."""
    if not parts:
        single = max(0, mean-pair)
        return [(1-upper, single, single)]
    both = max(0, mean-pair/2)
    width = pair/(2*parts)
    return [(1-upper+i*width, both, max(0, mean-2*(i+1)*width))
            for i in range(parts)]


def crossing(terms, debit, cap):
    # Update all n-2 powers together, rounding each operation down at 96 places.
    base = [int(x*SCALE) for x, _, _ in terms]
    one = [int(x*z*SCALE) for x, z, _ in terms]
    two = [int(y*y*SCALE) for _, _, y in terms]
    tail = [SCALE]*len(base)
    target = ceil(GOAL*SCALE*SCALE)
    charge = ceil(debit*SCALE*SCALE)
    for n in range(2, cap+1):
        pairs = n*(n-1)//2
        need = target+n*charge
        if (n*one[0]+pairs*two[0])*tail[0] >= need:
            total = min((n*a+pairs*b)*p for a, b, p in zip(one, two, tail))
            if total >= need:
                return n, F(total-n*charge, SCALE*SCALE)-F(2, 1000)
        tail = [(p*x)//SCALE for p, x in zip(tail, base)]
    return None


@dataclass(frozen=True)
class Plan:
    s: int
    b: int
    n: int
    slots: int
    floor: F

    @property
    def endpoints(self):
        return 8*self.n*(1 << self.b)

    @property
    def tags(self):
        return self.slots*self.n


def compare():
    primes = [p for p in primes_through(65536) if p >= 5 and (split(p) or p <= 1024)]
    density = fractions(primes)
    split_density = fractions([p for p in primes if split(p)])
    plans = {0: [], PARTS: []}
    details = {}
    for s, b in WIDTHS:
        main = F(7*(1 << (s+b)), 4)
        upper = (1+TINY)*main/(density[0]*(2*K-5)*F(693147180, 10**9))
        if upper*4096 < GOAL:
            continue
        mean, pair, false, _, _ = moments(s, b, density, split_density)
        assert mean <= upper
        if pair >= 2*mean:
            continue
        slots = max(sum(centered_slots(s, b, j, z) for j in range(1 << b))
                    for z in range(SLICES))
        cap = min(4096, ORDER//slots)
        if cap*mean < GOAL:
            continue
        details[s, b] = list(map(float, (mean, upper, pair, false)))
        if (s, b) == (14, 1):
            refined(mean, upper, pair, false)
        for parts in plans:
            row = crossing(lower_terms(mean, upper, pair, parts), false+LOSS, cap)
            if row:
                n, floor = row
                plans[parts].append(Plan(s, b, n, slots, floor))

    def endpoints(p):
        return p.endpoints, p.n, p.tags

    for parts, options in plans.items():
        print("Partitions, successful shapes", parts, len(options))
        for label, metric in (("endpoints", endpoints), ("starts", lambda p: (p.n, endpoints(p))),
                              ("tags", lambda p: (p.tags, endpoints(p)))):
            p = min(options, key=metric)
            coins = p.n*(2*(K-47_693)-D_BITS-p.s-p.b-2+95_511)
            print(label, "s,b,n,slots,tags,terms,floor,coins", p.s, p.b, p.n, p.slots,
                  p.tags, p.endpoints, float(p.floor), coins)
            print("Moments", details[p.s, p.b])
            assert p.tags <= ORDER and p.floor >= F(503, 1000)
    return min(plans[PARTS], key=endpoints)


def validate_moments():
    count = 0
    for cuts in combinations_with_replacement(range(9), 4):
        points = (0, *cuts, 8)
        freq = [v-u for u, v in zip(points, points[1:])]
        mean = F(sum(j*f for j, f in enumerate(freq)), 8)
        pair = F(sum(j*(j-1)*f for j, f in enumerate(freq)), 8)
        if not 0 < mean < 1 or pair >= 2*mean:
            continue
        t = mean-1+F(freq[0], 8)
        i = min(PARTS-1, int(2*PARTS*t/pair)) if pair else 0
        terms = lower_terms(mean, mean, pair, PARTS)
        x, z, y = terms[i]
        assert x <= F(freq[0], 8) and z <= F(freq[1]+freq[2], 8) and y <= F(freq[1], 8)
        poly = [1, 0, 0]
        for n in range(1, 10):
            poly = [sum(poly[j]*freq[k-j] for j in range(k+1)) for k in range(3)]
            if n >= 2:
                lower = n*z*x**(n-1)+n*(n-1)//2*y*y*x**(n-2)
                assert lower <= F(sum(poly[1:]), 8**n)
                count += 1
    print("Convolution comparisons", count)


def shifted_word(grids, data, reflected, field, power, mode, k, s):
    top, q = 7 << k, 1 << s
    stride, height_step = top//q, 3*top//16
    address_step = stride//4
    tag = 0
    terms = Counter()
    direct = set()
    for g in grids:
        (height, address), rows, marks = data(g)
        for j, row in enumerate(rows):
            for lo, hi in row:
                allowed = [i for i in range(lo, hi) if (4*address+1+stride*i) % 3]
                for offset, i in enumerate(allowed):
                    if j+2*(i % (2*q)) in marks:
                        direct.add(tag+offset)
                for lane in range(2):
                    segment = allowed[lane::2]
                    if not segment or (mode == "drop" and lane):
                        continue
                    assert all(y-x == 3 for x, y in zip(segment, segment[1:]))
                    first = segment[0]
                    step = 1 if mode == "short" else 2
                    for length in (0, len(segment)):
                        terms[height+height_step*j, address+address_step*(first+3*length)] ^= power[tag+lane+step*length]
                tag += len(allowed)
    word = 0
    # Expanded common binomial product, in address strides of three.
    for (height, address), term in terms.items():
        for gap in range(q):
            if (height, address+3*address_step*gap) in reflected:
                word ^= field.mul(term, power[(1 if mode == "short" else 2)*gap])
    return word, direct


def raw_word(grids, data, reflected, field, power, k, s, close_gap):
    top, q = 7 << k, 1 << s
    stride = top//q
    cursor = 0
    endpoints = Counter()
    expected = 0
    for grid in grids:
        (height, address), rows, marks = data(grid)
        for j, row in enumerate(rows):
            pieces = sorted(row)
            if len(pieces) == 2:
                left, right = pieces
                if left[1] == right[0] or close_gap:
                    pieces = [(left[0], right[1])]
            assert len(pieces) <= j+1
            for lo, hi in pieces:
                for i in range(lo, hi):
                    if j+2*(i % (2*q)) in marks:
                        expected ^= power[cursor+i-lo]
                for i in (lo, hi):
                    endpoints[height+3*top//16*j, address+stride//4*i] ^= power[cursor+i-lo]
                cursor += hi-lo
    total = 0
    for (height, address), word in endpoints.items():
        for gap in range(4*q):
            if (height, address+stride//4*gap) in reflected:
                total ^= field.mul(word, power[gap])
    if not close_gap:
        assert total == expected
    return total


def rounding_power(value, exponent, up):
    bias = SCALE-1 if up else 0
    result = SCALE
    while exponent:
        if exponent % 2:
            result = (result*value+bias)//SCALE
        exponent //= 2
        if exponent:
            value = (value*value+bias)//SCALE
    return result


def overflow(raw, n):
    # Markov on the slice bounds, normalizing before raising to the n-th power.
    best = (SCALE, None)
    for j in range(11, 19):
        base = SCALE+(SCALE >> j)
        denominator = rounding_power(base, ORDER//n, False)
        numerator = sum(rounding_power(base, size, True) for size in raw)
        ratio = ceil(F(numerator*SCALE, len(raw)*denominator))
        if ratio < SCALE:
            bound = rounding_power(ratio, n, True)
            if bound < best[0]:
                best = bound, j
    return F(best[0], SCALE), best[1]


def raw_counts():
    from math import isqrt

    q, den = 1 << 14, 2048
    raw = [0]*256
    for h in range(512):
        lo, hi = q*(512+3*h), q*(515+3*h)
        inner = isqrt(max(0, 2*lo**2-(den*q)**2))//den
        outer = min(hi**2, 2*hi**2-(den*q)**2//8)
        raw[h % 256] += 2*((isqrt(outer-1)+den)//den-inner)
    return raw


def refined(mean, upper, pair, false):
    raw = raw_counts()
    print("Raw slice range and mean", min(raw), max(raw), sum(raw)/256)
    chance = upper-pair/2
    for n in range(680, 685):
        assert (mean-3*pair/2)*(1-upper) > (n-2)*mean**2/2
        x = int((1-chance)*SCALE)
        single = F(rounding_power(x, n-1, False), SCALE)
        double = F(rounding_power(x, n-2, False), SCALE)
        floor = n*(mean-pair/2)*single+n*(n-1)//2*(mean-pair)**2*double
        floor -= n*(false+LOSS)+F(2, 1000)
        loss, j = overflow(raw, n)
        assert (floor-loss >= F(503, 1000)) == (n >= 681)
        print("Draws, compressed, j, overflow, raw", n, float(floor), j, float(loss), float(floor-loss))


def replay_size(k, s, field, alpha, basis):
    power = powers(field, alpha, 20 << s)
    reflected, data = small_grids(k, s)
    stats = Counter()
    rng = Random(35243+k)
    for j in range(128):
        grids = [rng.randrange(576) for _ in range(1+j % 4)]
        if j % 3 == 0:
            grids[-1] = grids[0]
        word, marks = shifted_word(grids, data, reflected, field, power, "full", k, s)
        assert word == reduce(xor, (power[i] for i in marks), 0)
        stats["full"] += 1
        raw = raw_word(grids, data, reflected, field, power, k, s, False)
        stats["closed gap"] += raw != raw_word(grids, data, reflected, field, power, k, s, True)
        for mode in ("drop", "short"):
            stats[mode] += shifted_word(grids, data, reflected, field, power, mode, k, s)[0] != word
        if len(marks) <= 2:
            assert decode(field, basis, word) == {power[k] for k in marks}
            stats[len(marks)] += 1
        else:
            stats["over capacity"] += 1
    assert stats["closed gap"] and stats["drop"]
    assert bool(stats["short"]) == (s == 4)
    print("Shifted words", k, s, dict(stats))


def replay(plan):
    field = Circle48()
    alpha = field.generator(ORDER)
    basis = artin_schreier_basis(field)
    replay_size(6, 2, field, alpha, basis)
    replay_size(7, 4, field, alpha, basis)
    positions = (0, 1, plan.slots-1, plan.slots, plan.tags//2, plan.tags-1, ORDER-1)
    labels = {field.power(alpha, v) for v in positions}
    assert len(labels) == len(positions)
    counts = 0
    for k in range(3):
        for selected in combinations(labels, k):
            assert decode(field, basis, reduce(xor, selected, 0)) == set(selected)
            counts += 1
    print("Boundary decodes, modulus, alpha", counts, hex(field.modulus), hex(alpha))


if __name__ == "__main__":
    validate_moments()
    replay(compare())

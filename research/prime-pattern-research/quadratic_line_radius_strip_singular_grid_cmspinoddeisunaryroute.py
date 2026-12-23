"""Route one small circle read by an integer product of positive counts."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd, prod
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive import FORMS, pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint import SMALL, extra_bits
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from structure import primes_through
from theta_decode import Field, powers, short_decode

SCALE = 10**30
PARAMS = (
    (1024, 1396, ".000101876214", ".000101876216", ".000001001210", ".000170438", ".000000006873"),
    (16384, 22298, ".001630019424", ".001630019452", ".000255482111", ".002727002", ".00000010996"),
)


def chance(r, blocks, inputs, protect, high):
    a, u, pair, m, false = inputs
    def power(base, n, upper=high):
        value = base*SCALE
        assert value.denominator == 1
        return F(power_bound(value.numerator, n, SCALE, upper), SCALE)
    x = 1-u+pair/2
    one = r*(a-pair/2)*power(x, r-1)
    two = r*(r-1)//2*(a-pair)**2*power(x, max(0, r-2))
    weight = 1
    if blocks > 1:
        prior = 1-u if protect else 1-m
        tail = 1-power(1-m, (blocks-1)*r, not high)
        weight += power(prior, r)*tail/(1-power(1-m, r))
    return (one+two)*weight-F(2, 1000)-r*blocks*false


def choose(blocks, slots, inputs, protect):
    a, u, pair, m, false = map(float, inputs)
    x = 1-u+pair/2
    for r in range(1, min(20000//blocks, (2**24+1)//slots)+1):
        first = r*(a-pair/2)*x**(r-1)+r*(r-1)/2*(a-pair)**2*x**(r-2)
        prev = 1-u if protect else 1-m
        weight = 1+prev**r*(1-(1-m)**((blocks-1)*r))/(1-(1-m)**r)
        if first*weight-.002-r*blocks*false >= .5:
            break
    else:
        raise ValueError("No crossing")
    a, u, pair, _, _ = inputs
    assert (r-2)*a*a < (2*a-3*pair)*(1-u)
    floor = chance(r, blocks, inputs, protect, False)
    assert floor >= F(1, 2)
    if r > 1:
        assert chance(r-1, blocks, inputs, protect, True) < F(1, 2)
    return r, floor


def prices():
    for width, slots, *values in PARAMS:
        inputs = list(map(F, values))
        for logblocks in range(11):
            blocks = 1 << logblocks
            length, floor = choose(blocks, slots, inputs, True)
            old, _ = choose(blocks, slots, inputs, False)
            n = length*blocks
            assert length <= old
            print("q, blocks, old and new length, starts, slots, tags, floor down 1e-10",
                  width, blocks, old, length, n, n*slots, length*slots, int(floor*10**10))


def route(values, bits):
    word = sum(v << (2*i) for i, v in enumerate(values)) % (1 << bits)
    if not word:
        return None
    index = ((word & -word).bit_length()-1)//2
    return index, (word >> (2*index)) % 4


def controls():
    stats = Counter()
    for count in range(1, 9):
        for pattern in product((0, 1), repeat=count):
            got = F(pattern[0]+pattern[-1], 2)
            assert got >= int(any(pattern))-F(count-1, 2)
            stats["reversals"] += 1
    for data in product((0, 1, 32, 243), repeat=6):
        chunks = [data[i:i+2] for i in (0, 2, 4)]
        sums = list(map(sum, chunks))
        found = route(sums, 6)
        for i, block in enumerate(chunks):
            true = block.count(1)
            if not true or 243 in data[:2*i+2] or 1 in data[:2*i]:
                continue
            expected = (i, true)
            if any(sums[:max(i-1, 0)]):
                stats["two prior wrong"] += found != expected
                continue
            assert found == expected
            stats["eligible"] += 1
            stats["protected"] += i > 0 and sums[i-1] > 0
            stats["short"] += route(sums, 5) != expected
            stats["later false"] += 243 in data[2*i+2:]
    assert len(stats) == 6 and min(stats.values()) > 0
    print("Controls", dict(stats))


def miniature():
    size, q = 320, 4
    bound = size*size
    primes = set(primes_through(bound))
    tables = [pairs(a, b, h, bound) for _, a, b, h, _ in FORMS]
    data = []
    stats = Counter()
    for x0, y0 in grids(size, q, 3, 5):
        rows = []
        squares = raw = 0
        for y in (y0, y0+3*size//8):
            for j in range(-q, q):
                x = x0+size//q*j
                n = 2*y*y-x*x
                if not (x % 3 and abs(x) < y and bound//8 <= n < bound and gcd(n, SMALL) == 1):
                    continue
                mask = extra_bits(n)
                ids = [0]+[1+2*i+((mask >> i) & 1) for i in range(4)]
                weight = prod(tables[i][n] for i in ids)
                mark = tables[0][n] % 2
                squares += tables[0][n]**2
                raw += tables[0][n]
                assert (weight % 2 == mark) and (mark or weight % 32 == 0)
                assert n not in primes or weight == 1
                rows.append((weight, mark, n in primes))
        assert squares % 4 == sum(mark for _, mark, _ in rows) % 4
        stats["raw wrong"] += raw % 4 != squares % 4
        data.append(rows)
        stats["positions"] += len(rows)
    field = Field(8)
    tags = powers(field, field.generator(17), 17)
    indices = {tag: i for i, tag in enumerate(tags)}
    for i in range(len(data)):
        batch = [data[(i+29*j) % len(data)] for j in range(4)]
        sums = [sum(w for w, _, _ in group) for group in batch]
        for row in batch:
            assert sum(w for w, _, _ in row) % 2 == sum(mark for _, mark, _ in row) % 2
        for reverse in (False, True):
            entries = [item for row in batch for item in (row[::-1] if reverse else row)]
            word = sum(w << j for j, (w, _, _) in enumerate(entries))
            hit = next((j for j, (w, _, _) in enumerate(entries) if w), None)
            if hit is not None and entries[hit][2]:
                assert (word & -word).bit_length()-1 == hit
                stats["valuations"] += 1
        if any(mark and not prime for row in batch for _, mark, prime in row):
            continue
        chosen = next((i for i, row in enumerate(batch) if any(z for _, _, z in row)), None)
        if chosen is None or any(sums[:max(0, chosen-1)]):
            continue
        row = batch[chosen]
        target = tuple(i for i, (_, _, z) in enumerate(row) if z)
        if len(target) > 2:
            continue
        assert route(sums, 8) == (chosen, len(target))
        word = reduce(xor, (tags[i] for i, (_, mark, _) in enumerate(row) if mark), 0)
        assert short_decode(indices, word) == target
        stats["decoded "+str(len(target))] += 1
        stats["later block"] += chosen > 0
    assert len(stats) == 6 and min(stats.values()) > 0
    print("Miniature", dict(stats))


if __name__ == "__main__":
    controls()
    miniature()
    prices()

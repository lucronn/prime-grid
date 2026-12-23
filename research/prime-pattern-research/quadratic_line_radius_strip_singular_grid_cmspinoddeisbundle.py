"""One common field twist for a sum of shifted physical wheel windows."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, log1p, prod
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import SCALE, miss_upper
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel import (
    D_BITS, K, TARGET, WIDTHS, Field, certified_rows, coefficients, factor, fractions,
    moments, multiplicities, primes_through, split, starts,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow import binomials, powers


def small_grids(k=6, s=2):
    top, q = 7 << k, 1 << s
    stride, step = top//q, 3*top//8
    grids = list(starts(k, 3, s, 1, (7,)))
    assert len(grids) == 576
    series = factor(top//2-1)
    reflected = {}
    for y in range(top//4, top, 2):
        if y % 3:
            for v, count in coefficients(series, y)[0].items():
                if count % 2:
                    reflected[y//2-1, v] = 1

    @lru_cache(None)
    def data(index):
        base, start = grids[index]
        rows = certified_rows(top, stride, 2, base, start, 256)
        assert rows is not None
        tags = []
        for j in range(2):
            y = base + j*step
            for i in range(-q, q):
                x = start + i*stride
                norm = 2*y*y-x*x
                if x % 3 and abs(x) < y and top*top//8 <= norm < top*top:
                    if multiplicities(x, y, norm)[0]:
                        tags.append(j + 2*(i % (2*q)))
        return (base//2-1, (start-1)//4), rows, tags

    return reflected, data


def check_batches():
    field = Field(8)
    rng = Random(35191)
    reflected, data = small_grids()
    stats = Counter()
    for trial in range(80):
        count = (2, 3, 5, 8, 13)[trial % 5]
        grids = [rng.randrange(576) for _ in range(count)]
        grids[-1] = grids[0]
        point = (0, 1, rng.randrange(256), rng.randrange(256))[trial % 4]
        weights = [rng.randrange(256) for _ in grids]
        power = powers(field, point, 33)

        def query(indices, level=0, prefix=0, broken=False):
            height_bits = min(level, 1)
            address_bits = level-height_bits
            advance = 1 << address_bits
            endpoints = Counter()
            direct = 0
            for g in indices:
                center, rows, tags = data(grids[g])
                for tag in tags:
                    if tag % (1 << level) == prefix:
                        direct ^= field.mul(weights[g], power[tag])
                high, low = data(grids[0])[0] if broken else center
                for j, row in enumerate(rows):
                    if j % (1 << height_bits) != prefix % (1 << height_bits):
                        continue
                    for lo, hi in row:
                        first = lo + ((prefix >> height_bits)-lo) % advance
                        if first >= hi:
                            continue
                        end = first + ((hi-first+advance-1)//advance)*advance
                        shift = 8 if first < 0 else 0
                        for i in (first, end):
                            word = field.mul(weights[g], power[j+2*(i+shift)])
                            endpoints[high+84*j, low+28*i] ^= word
            # Exponents stored with signs reversed for constant-term lookup.
            product = binomials(field, power, 2, 2, address_bits, False)
            value = 0
            for (row, col), word in endpoints.items():
                for jump, scalar in product.items():
                    if (row, col+28*jump) in reflected:
                        value ^= field.mul(word, scalar)
            if broken:
                stats["translation failures"] += value != direct
            else:
                assert value == direct
                stats["coefficient checks"] += 1
            return value

        active = list(range(count))
        query(active, broken=True)
        saved = weights[-1]
        weights[-1] = weights[0]
        assert query([0, count-1]) == 0
        weights[-1] = saved
        stats["different copies detected"] += query([0, count-1]) != 0
        answer = query(active)
        if not answer:
            stats["zero"] += 1
            continue
        for k in range(8):
            bit = 1 << k
            if not answer & bit:
                continue
            group = active
            work = 0
            while len(group) > 1:
                mid = len(group)//2
                work += mid
                group = group[:mid] if query(group[:mid]) & bit else group[mid:]
                assert query(group) & bit
            assert work <= count-1
            prefix = 0
            for level in range(1, 5):
                if not query(group, level, prefix) & bit:
                    prefix += 1 << (level-1)
                assert query(group, level, prefix) & bit
            g = group[0]
            assert prefix in data(grids[g])[2] and field.mul(weights[g], power[prefix]) & bit
            stats["descents"] += 1
    assert stats["translation failures"] and stats["different copies detected"]
    print("Batch replay", dict(stats))


@dataclass(frozen=True)
class Plan:
    s: int
    b: int
    n: int
    floor: F

    @property
    def calls(self):
        return 1+(self.n-1).bit_length()+self.s+self.b+1

    @property
    def endpoints(self):
        return 4*((2*self.n << self.b)+self.s)


def price(s, b, bounds, bits):
    _, _, false, _, hit = bounds
    bad = false+F(1, 1 << 220)
    missed = F(1, 1 << 99)+F(1, 1 << 128)
    rho = (1-F(1, 1 << bits))*(1-F((1 << (s+b+1))-1, 1 << 50))
    if rho <= TARGET:
        return None
    # An optimistic continuous crossing skips only certified losing sizes.
    n = min(4097, ceil(log1p(-float(TARGET/rho))/log1p(-float(hit))))
    assert rho*(1-miss_upper(hit, n-1)+F(2*n, SCALE)) < TARGET
    while n <= 4096:
        success = rho*(1-miss_upper(hit, n)-n*bad)
        if success >= TARGET:
            floor = success-F(2, 1000)-n*missed
            assert floor >= F(503, 1000)
            return Plan(s, b, n, floor)
        assert success+F(2*n, SCALE) < TARGET
        n += 1
    return None


def compare():
    primes = [p for p in primes_through(65536) if p >= 5 and (split(p) or p <= 1024)]
    density = fractions(primes)
    split_density = fractions([p for p in primes if split(p)])
    assert prod(primes).bit_length() == 47_693
    bounds = {(s, b): moments(s, b, density, split_density) for s, b in WIDTHS}

    def order(plan):
        return plan.calls, plan.n, plan.endpoints, -plan.floor

    def show(label, plan):
        s, b, n = plan.s, plan.b, plan.n
        coins = n*(2*(K-47_693)-D_BITS-s-b-2+95_511+50)+50
        seconds = [int(days*86400/plan.calls) for days in (F(18070372, 100000), F(20384772, 100000))]
        print(label, "s,b,n,calls,peak,total,floor,coins,seconds", s, b, n, plan.calls,
              4*n*(1 << b), plan.endpoints, float(plan.floor), coins, seconds)

    for bits in (1, 2, 4, 8, 16, 50):
        plans = [p for (s, b), view in bounds.items() if (p := price(s, b, view, bits))]
        if bits == 1:
            assert not plans
            continue
        for cap in (59, 256, 4096):
            feasible = [p for p in plans if p.n <= cap]
            if feasible:
                show((bits, cap), min(feasible, key=order))
        if bits == 8:
            show("Fewest endpoints", min(plans, key=lambda p: (p.endpoints, order(p))))
            show("Original shape", next(p for p in plans if (p.s, p.b) == (16, 8)))
            best = min(plans, key=order)
            print("Best moments", list(map(float, bounds[best.s, best.b])))


if __name__ == "__main__":
    check_batches()
    compare()

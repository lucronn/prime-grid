"""One small field projection at each root, followed by scalar descent."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask import (
    DAYS, FIELD_BITS, SMALL_PRIMES, Field, coefficients, descend, factor,
    powers, strike_seconds,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisstop import (
    D_BITS, K, TARGET, WIDTHS, bounds, crossing, prime,
)


@lru_cache(None)
def inputs(centered, s, b):
    data = bounds(centered, s, b)
    r = 1+int(data.pair/data.first)
    hit = (2*r*data.first-data.pair)/(r*(r+1))
    return data, hit, r


def schedules(centered, bits, retries):
    for s, b in WIDTHS:
        if not (3 <= b <= 6 and s+b >= 18):
            continue
        data, hit, r = inputs(centered, s, b)
        depth = s+b+2-int(centered)
        upper = 1-F(1, 1 << bits)
        lower = upper*(1-F((1 << depth)-1, 1 << FIELD_BITS))
        wrong = upper*(data.late+data.error)
        # Exceptional grids may terminate incorrectly on their first response.
        rejects = upper*(data.false+data.error) if retries else F(0)
        good = lower*hit-wrong
        if retries:
            good -= rejects*(1-lower)**retries
        for cap in range(1, 17 if retries else 2):
            penalty = rejects/cap
            crossing_result = crossing(good-penalty, wrong+penalty, TARGET)
            if crossing_result:
                draws, floor = crossing_result
                roots = draws+(cap-1)*retries
                children = cap*depth
                yield roots+children, -floor, s, b, draws, roots, children, cap, retries, r


def prices(centered):
    print("Centered", centered)
    for bits in (1, 2, 4, 8, 16, 50):
        for attempts in ((0,), (1, 2, 6) if bits <= 4 else (1,)):
            plan = min(row for k in attempts for row in schedules(centered, bits, k))
            calls, negative, s, b, draws, roots, children, cap, retries, r = plan
            cost = cap*len(SMALL_PRIMES)*F(52, 10**6)
            if not retries:
                cost += draws*strike_seconds(s, b)
            coins = draws*(2*K-D_BITS-s-b-2)+100*roots
            seconds = [int((days*86400-cost)/calls) for days in DAYS]
            print(bits, "late" if retries else "strike", calls, float(-negative),
                  s, b, draws, roots, children, cap, retries, r, roots*bits+children,
                  coins, float(cost), seconds)


def projection_control():
    field = Field(4)
    tested = 0
    for bits in range(1, 5):
        for value in range(16):
            counts = Counter(field.mul(value, c) % (1 << bits) for c in range(16))
            if value:
                assert len(counts) == 1 << bits and set(counts.values()) == {16 >> bits}
            else:
                assert counts == {0: 16}
            tested += 1
    print("Complete projection histograms", tested)


def tiny(k, d, s, b, rng):
    field = Field(8)
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    step, stride = 3*t//(4*bands), t//q
    series = factor(t//2-1)
    rows = {y: coefficients(series, y)[0] for y in range(t//4, t, 2) if y % 3}
    table = [[field.mul(a, c) for c in range(256)] for a in range(256)]
    stats = Counter()

    def check(live, depth, bits, mode):
        removed = set()
        while True:
            a, c = rng.randrange(256), rng.randrange(256)
            series = powers(field, a, 1 << depth)
            total = 0
            for tag in live:
                total ^= series[tag]
            for tag in removed:
                total ^= series[tag]
            response = field.mul(c, total) % (1 << bits)
            active = live.keys()-removed
            independent = 0
            for tag in active:
                independent ^= table[c][field.power(a, tag)]
            assert response == independent % (1 << bits)
            if not response:
                stats["zero"] += 1
                return
            bit = response & -response
            stats["bit zero misses"] += int(bit != 1)
            weights = {tag: int(bool(table[c][series[tag]] & bit)) for tag in active}
            tag = descend(weights, depth)
            assert tag in active and field.mul(c, field.power(a, tag)) & bit
            stats["descents", mode] += 1
            if not live[tag]:
                return
            removed.add(tag)
            stats["deletions"] += 1

    for base in range(t//4, t//4+step, 2):
        if base % 3 == 0:
            continue
        for start in range(1, stride, 4):
            if (2*base*base-start*start+1) % (2*modulus) != modulus:
                continue
            stats["grids"] += 1
            for centered in (False, True):
                live = {}
                depth = s+b+2-int(centered)
                for j in range(bands):
                    y = base+step*j
                    for i in range(-2*q, 2*q):
                        x = start+stride*i
                        n = 2*y*y-x*x
                        if n <= 0 or x % 3 == 0 or not rows[y][(x-1)//4] % 2:
                            continue
                        if centered and not (abs(x) < y and t*t//8 <= n < t*t):
                            continue
                        tag = j+bands*(i % ((2 if centered else 4)*q))
                        assert tag not in live
                        live[tag] = not prime(n) and any(n % p == 0 for p in (5, 7, 17, 23))
                for bits in range(1, 9):
                    check(live, depth, bits, centered)
    assert stats["bit zero misses"] and stats["zero"] and stats["deletions"]
    print("Tiny", k, dict(stats))


if __name__ == "__main__":
    projection_control()
    rng = Random(34121)
    tiny(7, 4, 3, 1, rng)
    tiny(8, 3, 4, 2, rng)
    prices(False)
    prices(True)

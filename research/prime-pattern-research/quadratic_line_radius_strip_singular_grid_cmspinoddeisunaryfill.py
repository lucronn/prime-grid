"""Localize an odd mark using only contiguous binary reads and whole iid grids."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import ceil

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive import pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import (
    K, SCALE, Moments, ceiling, slice_limits, up, wheel_moments,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from structure import primes_through

READ = ceiling(F(2, 1000))
LIMIT = (1 << 23)-1


def tilt(rho, mean, largest):
    return 1+2*rho/(mean+2*rho*largest)


@lru_cache(None)
def lengths(s):
    bounds = slice_limits(s)
    return tuple(map(max, zip(bounds[::2], bounds[1::2])))


@dataclass(frozen=True)
class Plan:
    law: Moments
    starts: int
    floor: int
    fixed: int
    upper22: int
    roots: int


def compare(law):
    sizes = lengths(law.s)
    low, high = min(sizes), max(sizes)
    assert high == law.maximum and 256*law.top < SCALE
    rho = F(law.first-law.pair, SCALE)
    assert 0 < rho < F(1, 2)
    inverse = ceiling(1/tilt(rho, F(sum(sizes), len(sizes)), high))
    fixed_bias = ceiling(1-2*rho)
    draws = fixed_draws = roots = 0
    miss = fixed_miss = SCALE
    for depth in range(22, -1, -1):
        h = 1 << depth
        if h < high:
            break
        threshold = h-high+1
        draws += up(threshold, low)
        fixed_draws += h//high
        roots += 1
        signed = power_bound(inverse, threshold, SCALE, True)
        miss = up(miss*(SCALE+signed), 2*SCALE)
        fixed = power_bound(fixed_bias, h//high, SCALE, True)
        fixed_miss = up(fixed_miss*(SCALE+fixed), 2*SCALE)
    assert draws*low <= LIMIT
    q = 1 << law.s
    # Even assigning every real grid its minimum length and allowing
    # perfect recovery, 22 reads cannot cover enough complete draws.
    maximum22 = ((1 << 22)-1)*24//(19*q)
    upper22 = SCALE-power_bound(SCALE-law.top, maximum22, SCALE, False)
    assert upper22 < SCALE//2
    return Plan(law, draws, SCALE-miss-READ-draws*law.false,
                SCALE-fixed_miss-READ-fixed_draws*law.false, upper22, roots)


def sweep():
    plans = [compare(law) for law, _, _ in wheel_moments(range(7, 15))]
    good = [p for p in plans if 2*p.floor >= SCALE]
    print("Plans, stopped and fixed passes", len(plans), len(good),
          sum(2*p.fixed >= SCALE for p in plans))
    print("Upper22, fixed maximum", max(p.upper22 for p in plans)/SCALE,
          max(p.fixed for p in plans)/SCALE)
    def digits(p):
        return p.starts*p.law.wheel_count

    def report(label, p):
        law = p.law
        sizes = lengths(law.s)
        print(label, law.cuts, law.s, law.wheel_count, law.wheel_bits_upper,
              min(sizes), sum(sizes)/128, max(sizes), p.roots, p.starts,
              p.floor/SCALE, p.fixed/SCALE, digits(p), p.starts*(2*K-111490646-law.s-3+128),
              6*p.starts+22, 6*(LIMIT//min(sizes)+46))

    report("fewest starts", min(good, key=lambda p: (p.starts, digits(p), -p.floor)))
    report("fewest digits", min(good, key=lambda p: (digits(p), -p.floor)))
    report("highest floor", max(plans, key=lambda p: p.floor))
    for s in range(7, 15):
        group = [p for p in plans if p.law.s == s]
        old = next(p for p in group if p.law.cuts == (23, 16))
        report("A-only", old)
        print("passes", s, sum(2*p.floor >= SCALE for p in group))


def finite():
    checks = failures = 0
    for size in ((2, 5), (1, 2, 6), (2, 3, 4, 7)):
        mean = F(sum(size), len(size))
        for numerators in prod_laws(size):
            rho = F(sum(numerators), 8*len(size))
            b = tilt(rho, mean, max(size))
            bias = [F(1)]
            for t in range(1, 33):
                value = sum(F(4-p, 4)*bias[max(t-m, 0)]
                            for p, m in zip(numerators, size))/len(size)
                bias.append(value)
                assert 0 <= value <= b**(-t)
                failures += value > (1-2*rho)**ceil(t/mean)
                checks += 1
    assert failures
    print("Stopped law checks, invalid mean replacements", checks, failures)


def prod_laws(size):
    return (tuple(range(1, len(size)+1)), tuple(range(len(size), 0, -1)),
            (0,)*(len(size)-1)+(4,), (4,)+(0,)*(len(size)-1))


@dataclass(frozen=True)
class Slot:
    index: int
    prime: bool
    ordinary: int
    reflected: int
    tails: dict


def miniature(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    series = factor(size//2-1)
    table = pairs(4, 3, 1, size**2)
    prime = set(primes_through(size**2))
    stats = Counter()

    @lru_cache(None)
    def row(y):
        return coefficients(series, y)[0]

    def draw(x0, y0):
        cells = []
        for y in (y0, y0+3*size//8):
            base = (x0-1)//4
            line = row(y)
            tails = {i: sum(line[base+j*(stride//4)] for j in range(i, i+4*q)) % 2
                     for i in range(-q, q+1)}
            inside = False
            for i in range(-q, q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if not (abs(x) < y and size**2//8 <= n < size**2):
                    inside = False
                    continue
                if not inside:
                    run = {}
                    inside = True
                mark = tails[i] ^ tails[i+1]
                if x % 3 == 0:
                    assert mark == table[n] == 0
                    stats["holes"] += 1
                    continue
                run[i], run[i+1] = tails[i], tails[i+1]
                reflected, ordinary, _ = multiplicities(x, y, n)
                assert (reflected, ordinary) == (mark, table[n] % 2)
                assert n not in prime or reflected == ordinary == 1
                cells.append(Slot(i, n in prime, ordinary, reflected, run))
                stats["slots"] += 1
                stats["primes"] += n in prime
        z = 128*(y0-size//4)//(3*size//8)
        count = lengths(s)[z]
        assert len(cells) <= count
        return cells+[None]*(count-len(cells))

    pool = [draw(x, y) for x, y in grids(size, q, d, wheel)]
    high = max(lengths(s))

    def query(segment, mode):
        used = [v for v in segment if v is not None]
        total = sum(getattr(v, mode) for v in used)
        if mode == "reflected":
            value = 0
            i = 0
            while i < len(used):
                start = end = used[i]
                i += 1
                while i < len(used) and used[i].tails is start.tails and used[i].index > end.index:
                    end = used[i]
                    i += 1
                value ^= start.tails[start.index] ^ end.tails[end.index+1]
                stats["left omissions"] += start.tails[start.index]
                stats["right omissions"] += end.tails[end.index+1]
            assert value == total % 2
        stats["queries"] += 1
        return total % 2

    def route(offset, mode):
        # Consecutive starts with a repeated first draw for each new root.
        h = 64
        budget = 127
        while h >= high:
            segment = []
            count = 0
            while len(segment) <= h-high:
                grid = pool[(offset+max(0, count-1)) % len(pool)]
                segment.extend(grid)
                count += 1
            assert len(segment) <= h
            stats["repetitions"] += count > 1
            stats["incomplete roots"] += len(segment) < h
            segment.extend([None]*(h-len(segment)))
            budget -= h
            if not query(segment, mode):
                stats["restarts"] += 1
                h //= 2
                offset += count
                continue
            total = sum(getattr(slot, mode) for slot in segment if slot)
            stats["odd triples or more"] += total >= 3
            while h > 1:
                h //= 2
                budget -= h
                if query(segment[:h], mode):
                    segment = segment[:h]
                else:
                    segment = segment[h:]
            slot = segment[0]
            assert budget >= 0 and slot and getattr(slot, mode)
            stats["decodes"] += 1
            stats["decoded primes"] += slot.prime
            stats["singleton prime losses"] += slot.prime and total == 1
            return
        assert budget >= 0

    for offset in range(len(pool)):
        for mode in ("ordinary", "reflected"):
            route(offset, mode)
    print("Toy shape, draws", (wheel, k, d, s), len(pool), dict(stats))
    return stats


if __name__ == "__main__":
    finite()
    stats = Counter()
    for args in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        stats.update(miniature(*args))
    assert all(stats[x] for x in ("left omissions", "right omissions", "repetitions",
                                  "incomplete roots", "odd triples or more",
                                  "singleton prime losses", "restarts"))
    sweep()

"""Cross moments and scalar queries for a whole positive row on a shared wheel."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import D_BITS, multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import (
    K, SCALE, Moments, ceiling, slice_counts, up, wheel_moments,
)
from structure import primes_through

R = F(175, 1024)
SLICES = 4096
READ = ceiling(F(2, 1000))


def credit(x, y, size):
    h = abs(x)
    n = 2*y*y-h*h
    if not 0 < n < size*size:
        return 0
    if h < y:
        return 1
    if 3*h < 4*y and 9*n < 2*size*size:
        return 2
    if 3*h > 4*y and 2*h*1024 > 3*y*1024-175*size:
        return 3
    return 0


@lru_cache(None)
def ratios(s):
    """Outward covers of the three credited pieces and the complete cone."""
    q = 1 << s
    unit = 1024*SLICES
    radius = q*unit
    cross = full = 0
    for i in range(SLICES):
        lo = 175*q*SLICES+849*q*i
        hi = lo+849*q
        edge = 1+isqrt(2*hi*hi-1)//unit
        first = isqrt(max(0, 2*lo*lo-radius**2))//unit
        second = max(lo//unit, isqrt(max(0, 18*lo*lo-2*radius**2))//(3*unit))
        third = max(4*lo//(3*unit), (3*lo-175*q*SLICES)//(2*unit))
        widths = (up(hi, unit)-first, up(4*hi, 3*unit)-second, max(0, edge-third))
        assert min(widths) >= 0
        active = sum(2*up(2*m, 3) for m in widths)
        whole = 2*up(2*edge, 3)
        cross += active*(whole-1)
        full += whole*(whole-1)
    old = slice_counts(s)[1]
    assert 0 < cross < full
    return F(cross, SLICES)/old, F(full, SLICES)/old


@dataclass(frozen=True)
class Plan:
    law: Moments
    first: int
    pair: int
    false: int
    starts: int
    floor: int
    preceding: int

    @property
    def queries(self):
        return self.starts+self.law.s+2


def schedule(law, use_cross):
    cross, full = ratios(law.s)
    mass = F(11, 9)-F(2, 1 << 128)
    first = int(law.first*3*mass/(7*(1-R))*F(2*K, 2*K+1))
    pair = ceiling(F(law.pair, SCALE)*(cross if use_cross else full))+1
    false = ceiling(F(law.top, SCALE)*24/(7*(1-R))*F(2*K-5, 2*K-450)
                    *F(354, 10**8)+F(1, 1 << 80))
    if first <= pair:
        return None
    base = SCALE-first+pair

    def chance(n):
        return SCALE-power_bound(base, n, SCALE, True)-READ-n*false

    low, high = 0, 16384
    if chance(high) < SCALE//2:
        return None
    while low+1 < high:
        n = (low+high)//2
        if chance(n) >= SCALE//2:
            high = n
        else:
            low = n
    assert chance(low) < SCALE//2 <= chance(high)
    assert (first-pair)*power_bound(base, low, SCALE, False) > SCALE*false
    return Plan(law, first, pair, false, high, chance(high), chance(low))


def sweep():
    plans = [[], []]
    for law, _, _ in wheel_moments(range(12, 19)):
        for version in (0, 1):
            plan = schedule(law, version)
            if plan:
                plans[version].append(plan)

    def report(label, p):
        law = p.law
        print(label, law.cuts, law.s, law.wheel_count, law.wheel_bits_upper,
              p.starts, p.queries, p.floor/SCALE, p.preceding/SCALE,
              p.first/SCALE, p.pair/SCALE, p.false/SCALE,
              p.starts*law.wheel_count, p.starts*(2*K-D_BITS-law.s-1+128))

    for label, group in zip(("all pairs", "cross"), plans):
        print(label, len(group))
        report(label, min(group, key=lambda p: (p.queries, p.law.wheel_count, -p.floor)))
        report("digits", min(group, key=lambda p: p.starts*p.law.wheel_count))
        for s in range(12, 19):
            choices = [p for p in group if p.law.s == s]
            if choices:
                p = min(choices, key=lambda p: (p.queries, p.law.wheel_count))
                print(s, p.law.cuts, p.queries, float(ratios(s)[0]/ratios(s)[1]))


def translated():
    checks = failed = 0
    for h in range(1, 7):
        degree = (1 << h)-1
        for shift in (-1, 1):
            values = [1]+[0]*degree
            for power in range(1, 129):
                if shift < 0:
                    for i in range(1, degree+1):
                        values[i] ^= values[i-1]
                else:
                    for i in range(degree, 0, -1):
                        values[i] ^= values[i-1]
                gap = shift*power+1
                assert values[-1] == (gap % (degree+1) == 0)
                failed += values[-1] != ((gap-1) % (degree+1) == 0)
                checks += 1
    assert failed
    print("Translated monomials, missing shift failures", checks, failed)


def miniature(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride, limit = size//q, size*size
    series = factor(size//2-1)
    primes = set(primes_through(2*limit))
    expected = {p: 1+int(9*p < 2*limit) for p in primes
                if p < limit and (p+1) % (2 << d) == 1 << d
                and p % 3 == 1 and gcd(p, wheel) == 1}
    copies = Counter()
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if not y % 3:
            continue
        line = coefficients(series, y)[0]
        for x0 in range(1, stride, 4):
            n0 = 2*y*y-x0*x0
            if (n0+1) % (2 << d) != 1 << d or gcd(n0, wheel) > 1:
                continue
            stats["starts"] += 1
            marks = set()
            paid = total = 0
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                bit = line[(x-1)//4] % 2
                if n <= 0 or not x % 3:
                    assert bit == 0
                    continue
                stats["selected"] += 1
                assert bit == multiplicities(x, y, n)[0]
                if bit:
                    marks.add(i)
                if n in primes:
                    assert bit
                    total += 1
                    part = credit(x, y, size)
                    if part:
                        copies[n] += 1
                        paid += 1
                    stats["no third"] += part == 3
                    stats["unpaid primes"] += int(not part)
            assert total % 2 >= paid-paid*(total-1)
            stats["full pairs"] += total*(total-1)
            stats["cross pairs"] += paid*(total-1)
            parity = sum(line[v] for v in line if (4*v+1-x0) % stride == 0) % 2
            assert parity == len(marks) % 2
            stats["lost signs"] += parity != sum(i >= 0 for i in marks) % 2
            if parity:
                residue = 0
                for level in range(s+2):
                    period = stride << (level+1)
                    child = sum(line[v] for v in line
                                if (4*v+1-x0-residue*stride) % period == 0) % 2
                    if not child:
                        residue += 1 << level
                i = (residue+2*q) % (4*q)-2*q
                assert i in marks
                stats["odd descents"] += 1
                stats["more than one"] += len(marks) > 1
    assert copies == expected
    assert all(stats[x] for x in ("no third", "unpaid primes", "lost signs", "more than one"))
    print("Toy", (wheel, k, d, s), len(copies), sum(copies.values()), dict(stats))


if __name__ == "__main__":
    translated()
    for args in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        miniature(*args)
    sweep()

"""Clip a short progression to thin circular arcs in each affine lift."""
from collections import Counter
from math import isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_arcs import intervals
from grid_parallel_sqjointgoldhold import POWER, ROWS
from grid_parallel_sqjointgoldlift import core
from grid_parallel_sqjointgoldtheta import direct, sweep
from grid_parallel_sqjointpath import lift_square


def reduce_pair(x, y, u, v):
    """Gauss reduction, carrying the unimodular row operations."""
    a, b, c, d = 1, 0, 0, 1
    length = x*x+y*y
    while True:
        other = u*u+v*v
        if other < length:
            x, y, u, v = u, v, x, y
            a, b, c, d = c, d, a, b
            length = other
        dot = x*u+y*v
        if 2*abs(dot) <= length:
            break
        q = (2*dot+length)//(2*length)
        u, v = u-q*x, v-q*y
        c, d = c-q*a, d-q*b
    sign = a*d-b*c
    assert abs(sign) == 1
    return a, b, sign*d, -sign*c


def families(power, block):
    """Share each projected lattice between six physical translates."""
    period = power//block
    assert block == 3*period
    for residue in range(0, period, 3):
        origins = []
        for first in range(residue, block, period):
            root = lift_square(1-first*first, power)
            origins.extend(((first, root), (-first, -root)))
        slope = -block*residue*pow(origins[0][1], -1, period) % power
        assert all((block*x+slope*y) % power == 0 for x, y in origins)
        yield slope, origins


def segments(high, low, determinant, power):
    """Midpoint tangent and exact integer error for each first-octant arc."""
    end = isqrt(high//2)+1
    half = int(fmpz(determinant*power).root(3))//3
    assert half >= 1
    for first in range(1, end+1, 2*half):
        # Include the real arc over [first-1, last] and assign first..last.
        last = min(end, first+2*half-1)
        mid = (first-1+last)//2
        radius = last-mid
        top = isqrt(high-mid*mid)
        below = (high-low+2*radius*radius+top-1)//top
        yield first, last, mid, top, radius, below


def clip(x, y, hx, hy, first, last, low, high):
    """Return runs on one lattice line, after imposing the binary norm."""
    dx, dy = hy, -hx
    if dx < 0 or (dx == 0 and dy < 0):
        dx, dy = -dx, -dy
    if dx:
        steps = (x-first)//dx
        x, y = x-steps*dx, y-steps*dy
        stop = (last-x)//dx
    else:
        if not first <= x <= last:
            return
        y = (y-1) % dy+1
        stop = (isqrt(high)-y)//dy
    for left, right in intervals(1, 1, x, y, dx, -dy, stop, low, high):
        # A square modulo eight has period four.
        for j in range(left, min(right+1, left+4)):
            u, v = x+j*dx, y+j*dy
            if (u*u+v*v-low) % 8 == 0:
                yield u, v, 4*dx, 4*dy, 1+(right-j)//4


def runs(power, block, start, length, stats):
    """Yield arithmetic runs of solutions in sorted physical coordinates."""
    low = 1+power*start
    high = low+8*power*(length-1)
    determinant = block*power
    assert low % 8 == 5 and power*power > 4*high and length >= 1
    for slope, origins in families(power, block):
        for swap in (False, True):
            if swap:
                origins = [(y, x) for x, y in origins]
                p, q, r, s = 0, power, block, -slope
            else:
                p, q, r, s = power, 0, -slope, block
            for first, last, mid, top, radius, below in segments(high, low, determinant, power):
                width = below+2
                a, b, t, k = reduce_pair(
                    radius*(top*p-mid*q), width*top*q,
                    radius*(top*r-mid*s), width*top*s)
                hx, hy = a*p+b*r, a*q+b*s
                # A primal lattice step raising the projected level by one.
                sx, sy = t*block, t*slope+k*power
                if swap:
                    sx, sy = sy, sx
                assert hx*sx+hy*sy == determinant
                error = radius*abs(top*hx-mid*hy)
                lower = -error+top*min(-below*hy, 2*hy)
                upper = error+top*max(-below*hy, 2*hy)
                unit = top*determinant
                if radius*width <= determinant:
                    assert upper-lower < 3*unit
                stats["reductions"] += 1
                for x, y in origins:
                    center = top*((mid-x)*hx+(top-y)*hy)
                    begin = -((-center-lower)//unit)
                    end = (center+upper)//unit
                    stats["arcs"] += 1
                    stats["lines"] += end-begin+1
                    for level in range(begin, end+1):
                        yield from clip(x+level*sx, y+level*sy, hx, hy, first, last, low, high)


def points(power, block, start, length, stats):
    low = 1+power*start
    for u, v, dx, dy, count in runs(power, block, start, length, stats):
        stats["runs"] += 1
        stats["longest"] = max(stats["longest"], count)
        for j in range(count):
            x, z = u+j*dx, v+j*dy
            if not x % 2:
                x, z = z, x
            index, rem = divmod(x*x+z*z-low, 8*power)
            assert rem == 0 and 0 <= index < length and z % 4 == 2
            yield index, x, z


def slope_check():
    for exponent in (7, 9, 11, 13, 15, 17):
        period = 3**(exponent//2)
        block = 3*period
        slopes = set()
        bad = 0
        for slope, origins in families(period*block, block):
            r = slope//block
            slopes.add(r)
            a, b, _, _ = reduce_pair(period, 0, -r, 1)
            bad += 64*((a*period-b*r)**2+b*b) < period
        assert slopes == set(range(0, period, 3))
        assert bad*64 <= 3*period
        print("Exponent, slopes, short exceptions", exponent, len(slopes), bad)


def run_check():
    # A thicker window on the vertical branch x=1 contains one long run.
    power, block = 3**9, 3**5
    low = 1+4*power
    high = power**2//4
    actual = list(clip(1, 0, block, 0, 1, block, low, high))
    assert actual == [(1, 2*block, 0, 4*block, 10)]
    begin, step = actual[0][1], actual[0][3]
    expected = [y for y in range(1, isqrt(high)+1)
                if low <= 1+y*y <= high and (1+y*y-low) % (8*power) == 0]
    assert expected == [begin+j*step for j in range(10)]


def window_check():
    """Include off-center windows, single labels and the last complete label."""
    rng = Random(649)
    cases = longest = 0
    for exponent in (5, 7, 9, 11):
        power = 3**exponent
        block = 3**((exponent+1)//2)
        limit = (power//4-4)//8
        for _ in range(32):
            index = rng.randrange(limit+1)
            start = 4+8*index
            length = rng.choice((1, limit+1-index, rng.randint(1, limit+1-index)))
            stats = Counter()
            actual = sorted(points(power, block, start, length, stats))
            assert actual == sorted(sweep(power, block, start, length))
            cases += 1
            longest = max(longest, stats["longest"])
    print("Additional windows, longest run", cases, longest)


def check(exponent, length):
    power = 3**exponent
    block = 3**((exponent+1)//2)
    start = 4*(24*(1 << (power.bit_length()-10))+1)
    stats = Counter()
    begin = process_time()
    result = sorted(points(power, block, start, length, stats))
    elapsed = process_time()-begin
    begin = process_time()
    reference = sorted(sweep(power, block, start, length))
    scan = process_time()-begin
    assert result == reference and len(result) == len(set(result))
    counts = Counter(i for i, x, z in result)
    labels = [1+power*(start+8*i) for i in range(length)]
    begin = process_time()
    primality = [fmpz(n).is_prime() for n in labels]
    prime_time = process_time()-begin
    for i, n in enumerate(labels):
        factor = core(n)
        assert bool(counts[i] % 2) == bool(factor)
        assert bool(primality[i]) == (factor == n)
        if exponent <= 11:
            assert counts[i] == direct(n)
    limit = isqrt(1+power*(start+8*(length-1)))
    print("Exponent, length, points, steps, arcs, lines, runs, longest, skip ms, sweep ms, prime ms",
          exponent, length, len(result), limit//3-limit//12, stats["arcs"], stats["lines"],
          stats["runs"], stats["longest"], round(1000*elapsed, 3), round(1000*scan, 3),
          round(1000*prime_time, 3))


def scale():
    log3 = arb(3).log()/arb(2).log()
    assert POWER % 2 == 1
    log_p = POWER*log3
    log_s = (POWER//2)*log3
    ratio = arb(2)**(log_p-ROWS)
    assert arb(1)/16 < 96/ratio and 104/ratio < arb(1)/4
    # H >= (B P^2)^(1/3) / 4, and the squared thickness is less than H^2.
    log_h_lower = log_p-log_s/3-2
    assert log_p+3+22 < 2*log_h_lower
    assert 3*log_h_lower > 100 and log_p > 100
    lower, upper = 4*log_s/3-13, 4*log_s/3+3
    print("Convex cover lower and explicit arc upper, log2", lower, upper)
    assert 111_848_051 < lower and upper < 111_848_068


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 140
    scale()
    slope_check()
    run_check()
    window_check()
    for a, count in ((7, 1), (9, 13), (11, 29), (13, 64), (15, 128), (17, 256)):
        check(a, count)

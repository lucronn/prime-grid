"""Alias counts and an outward-rounded two-root sieve majorant."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from math import exp, gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through


def length_sum(h, step, offset=0):
    """Total overlap in units of R² for k=offset mod step, omitting zero."""
    def linear(lo, hi, residue, intercept, slope):
        start = lo + (residue-lo) % step
        count = max(0, (hi-start)//step+1)
        return count*(intercept+slope*start) + slope*step*count*(count-1)//2

    return (linear(1, h, offset, 7*h//8, 0)
            + linear(h+1, 15*h//8-1, offset, 15*h//8, -1)
            + linear(1, h//8, -offset, 7*h//8, 0)
            + linear(h//8+1, h-1, -offset, h, -1))


def length_tests():
    checks = 0
    for s in range(2, 7):
        h = 1 << (2*s)
        for step in (1, 3, 6, 24, 96, 384, 1536):
            for offset in range(min(3, step)):
                expected = sum(max(0, min(h, 2*h-k)-max(h//8, -k))
                               for k in range(-h, 2*h) if k and k % step == offset)
                assert expected == length_sum(h, step, offset)
                checks += 1
    print("Interval checks", checks)


def chi(p, field):
    if p == 3:
        return 0 if field != 8 else -1
    a = 1 if p % 8 in (1, 7) else -1
    b = 1 if p % 3 == 1 else -1
    if field == 8:
        return a
    return a*b if field == -24 else b


def ideals(parts, field):
    out = 1
    for prime, exponent in parts:
        kind = chi(prime, field)
        if kind == 1:
            out *= 1+exponent
        if kind == -1 and exponent % 2:
            return 0
    return out


def prefix_tests():
    """Split eligible products of odd numbers below 256 at the divisor 16."""
    checked = exceptions = 0
    for field in (-24, -3):
        items = [(n, factors(n)) for n in range(1, 256, 2) if n % 3]
        for _, first in items:
            for _, second in items:
                actual = ideals(first, 8)*ideals(second, field)
                if not actual:
                    continue
                sequence = sorted((p, i) for i, group in enumerate((first, second))
                                  for p, e in group for _ in range(e))
                d = 1
                prefix = [Counter(), Counter()]
                for p, i in sequence:
                    if d*p > 16:
                        break
                    d *= p
                    prefix[i][p] += 1
                copies = sum(sum(group.values()) for group in prefix)
                missing = 0
                majorant = 1
                for i, (group, symbol) in enumerate(zip(prefix, (8, field))):
                    for p, e in group.items():
                        if chi(p, symbol) == 1:
                            majorant *= 1+e
                        elif e % 2:
                            assert (p, i) in sequence[copies:]
                            missing += 1
                assert missing <= 1
                assert actual <= majorant << (len(sequence)-copies-missing)
                checked += 1
                exceptions += missing
    assert exceptions
    print("Prefix checks, partial inert valuations", checked, exceptions)


def representations(size, a, b, field):
    """Unrestricted pairs up to 2X and the two independent input truncations."""
    x = size*size
    full = [0]*(2*x//8)
    clipped = [0]*len(full)
    for u in range(1, isqrt((2*x-1)//a)+1, 2):
        left = a*u*u
        for v in range(1, isqrt((2*x-1-left)//b)+1, 2):
            right = b*v*v
            index = (left+right)//8
            full[index] += 1
            if left < x and right < x:
                clipped[index] += 1
    # Independent divisor sums, restricted to the residue seven modulo eight.
    ideal = [0]*len(full)
    for p in range(1, 2*x, 2):
        if p % 3 == 0:
            continue
        value = chi(p, field)
        for n in range(p*(-p % 8), 2*x, 8*p):
            ideal[n//8] += value
    assert all(2*v <= bound for v, bound in zip(full, ideal))
    assert all(2*v == ideal[i] for i, v in enumerate(full) if (8*i+7) % 3 == 1)
    return full, clipped, ideal


def small(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    x, h, stride = size*size, q*q, (size//q)**2
    slots = Counter()
    stats = Counter()
    for x0, y0 in grids(size, q, d, wheel):
        for y in (y0, y0+3*size//8):
            for i in range(-q, q):
                address = x0+i*size//q
                n = 2*y*y-address*address
                if abs(address) < y and x//8 <= n < x:
                    slots[n] += 1
                    stats["negative"] += address < 0
                    stats["holes"] += not address % 3
    for n in range(x//8+(1 << d)-1, x, 2 << d):
        if n % 3 != 1 or gcd(n, wheel) != 1:
            continue
        assert 2*slots[n] == ideals(factors(n), 8)
    for a, b, field in ((1, 6, -24), (4, 3, -3)):
        full, clipped, ideal = representations(size, a, b, field)
        steps = (1, *(6*4**j for j in range(s)))
        direct = [Counter() for _ in steps]
        for i, count in enumerate(clipped):
            if count:
                for bucket, step in zip(direct, steps):
                    bucket[(8*i+7) % (stride*step)] += count
        totals = [0]*len(steps)
        for n, weight in slots.items():
            if n % 3 == 2:
                stats["hole aliases"] += weight*direct[0][n % stride]
                continue
            sums = [0]*len(steps)
            for shift in range(-(n//stride), (2*x-1-n)//stride+1):
                if not shift:
                    continue
                m = n+shift*stride
                index = m//8
                assert clipped[index] <= full[index] <= ideal[index]//2
                if m % 3 == 2:
                    assert full[index] == 0
                stats["removed by caps"] += weight*(full[index]-clipped[index])
                for j, step in enumerate(steps):
                    if not shift % step:
                        sums[j] += clipped[index]
            for j, (bucket, step) in enumerate(zip(direct, steps)):
                assert sums[j] == bucket[n % (stride*step)]-clipped[n//8]
                stats["comparisons"] += 1
                totals[j] += weight*sums[j]
        print("Shape, form, nonzero aliases", (wheel, k, d, s), (a, b), totals)
    assert min(stats.values()) > 0
    print("Positions", sum(slots.values()), dict(stats))


def exp_up(value):
    # Decimal.exp is correctly rounded to nearest even.
    return value.exp().next_plus()


def integral_up(t):
    term = Decimal(1)
    total = Decimal(0)
    for i in range(1, 49):
        term = term*t/i
        total += term/i
    return total+2*term*t/49**2


def tilt(target):
    """Choose an admissible tilt. Only the bound evaluation uses directed arithmetic."""
    lo, hi = 0., 2.8
    for _ in range(16):
        t = (lo+hi)/2
        if 2*(exp(t)-1)/t < target:
            lo = t
        else:
            hi = t
    return Decimal(round(100*lo))/100


def majorant(a):
    alpha, beta = Decimal(a)/1000, Decimal(664-a)/2000
    # All remaining j>=65 and the CRT errors are charged together below.
    costs = {}
    for j in range(2, 65):
        t = tilt(float(alpha*j-1))
        moment = exp_up(2*integral_up(t)-t*(alpha*j-1))
        terminal = Decimal("1.001")+exp_up(t)/(2*j)
        tail = int(((2-alpha)*(j+1)).to_integral_value(rounding=ROUND_CEILING))
        scale = max(1/(beta*j), Decimal(j+1)/j)
        costs[j] = 9*(1 << tail)*moment*terminal*scale**2
    options = []
    for start in range(2, 9):
        base = 9*(1 << (2*start))*max(1, 1/(beta*start))**2
        options.append((base+sum(costs[j] for j in range(start, 65))+1, start, a))
    return min(options)


def active_lower():
    count = 0
    unit = 1 << 14
    for z in range(256):
        for row in (0, 1):
            low = 4096+24*(256*row+z)
            high = low+24
            outside = isqrt(min(low*low, 2*low*low-unit*unit//8))
            inside = isqrt(max(0, 2*high*high-unit*unit))+1
            cells = max(0, outside-inside-1)
            count += 2*(2*cells//3)
    return Fraction(count, 256)


def production():
    assert integral_up(Decimal("2.8")) < 8
    best, start, a = min(majorant(a) for a in range(545, 571))
    print("Normalized majorant, first band, alpha/1000", best, start, a)
    ratio = Decimal(1)
    for p in primes_through(65536):
        if p < 5:
            continue
        if chi(p, 8) == 1:
            ratio = ratio*p/(p-1)
        elif p <= 1024:
            ratio = ratio*p/(p+1)
    q, h = 1 << 14, 1 << 28
    active = active_lower()
    unit = best*ratio*q*2/6
    print("Wheel ratio, grid unit, mean active lower, per-slot unit",
          ratio, unit, active, unit*active.denominator/active.numerator)

    def show(label, total):
        batch = unit*681*total/h
        cap = int((1000*batch).to_integral_value(rounding=ROUND_CEILING))
        print(label, "overlap", Fraction(total, h), "batch ceil",
              int(batch.to_integral_value(rounding=ROUND_CEILING)), "cap", cap)

    show("all active", length_sum(h, 3)+length_sum(h, 3, 2))
    show("holes only", length_sum(h, 3, 1)+length_sum(h, 3, 2))
    for level in (0, 6, 8, 10, 11, 12, 13):
        show(level, length_sum(h, 6*4**level))


def rectangles():
    """One residue lookup with two products at the last affine level."""
    exhaustive, active = Counter(), Counter()
    for wheel, k, d, s in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        q, size = 1 << s, wheel << k
        x = size*size
        period = 6*4**(s-1)*(size//q)**2
        assert 2*period == 3*x
        slots = Counter()
        for start, base in grids(size, q, d, wheel):
            for y in (base, base+3*size//8):
                for i in range(-q, q):
                    address = start+i*size//q
                    n = 2*y*y-address*address
                    if address % 3 and abs(address) < y and x//8 <= n < x:
                        slots[n] += 1
        for a, b in ((1, 6), (4, 3)):
            exact = Counter()
            low_all, high_low, high_high = Counter(), Counter(), Counter()
            for u in range(1, isqrt((x-1)//a)+1, 2):
                left = a*u*u
                for v in range(1, isqrt((x-1)//b)+1, 2):
                    right = b*v*v
                    m = left+right
                    if m < x:
                        exact[m] += 1
                    if left < x//2:
                        low_all[m % period] += 1
                    elif right < x//2:
                        high_low[m % period] += 1
                    else:
                        high_high[m % period] += 1
            for n in range(x//8+(7-x//8) % 24, x, 24):
                assert exact[n] == low_all[n]+high_low[n]
                for stats, count in ((exhaustive, 1), (active, slots[n])):
                    stats["checks"] += count
                    stats["restored"] += count*bool(high_high[n])
                    stats["omit first"] += count*bool(low_all[n])
                    stats["omit second"] += count*bool(high_low[n])
    for stats in (exhaustive, active):
        assert min(stats.values()) > 0
        print("Two rectangles", dict(stats))


if __name__ == "__main__":
    length_tests()
    prefix_tests()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        small(*shape)
    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_CEILING
        production()

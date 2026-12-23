"""Audit 32-bit-aligned positive transforms for the fixed quartic CPU queue.

The short transform needs 3*2^20 | p+1. Use 3*2^32 instead so every
low word is all ones. The existing joint catalog supplies the independent
108-unit proof and any primary whose aligned product is too small.
"""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, localcontext
from functools import lru_cache
from math import prod

import prime_norm_window_wheel_quarticdevice as gpu
import prime_norm_window_wheel_quarticdual as dual
from prime_norm_window_wheel_quarticnegfields import PRIMARY_ORDER, catalog
from prime_norm_window_wheel_quarticrecheck import native_taps, row_limit
from prime_norm_window_wheel_quarticwide import bounds_for, m, q, width


ORDER = 3 << 32
SIZE = dual.FROZEN[-1][1]*q.BIN
FIXTURES = ((83_052_291, 1, -72), (83_048_220, -1, 1))


@lru_cache(maxsize=None)
def phase(p):
    assert (p+1)%ORDER == 0 and (1 << 32)-1 == p%(1 << 32)
    assert (2**32-1)**2 > p
    z = q.exact_root(p, ORDER, (2, 3))
    rho = q.old.power(z, ORDER//(4*gpu.R), p)
    if gpu.phase_power(rho, gpu.R, p) != (0, 1):
        rho = (rho[0], -rho[1]%p)
    assert gpu.phase_power(rho, gpu.R, p) == (0, 1)
    assert gpu.phase_power(rho, p+1, p) == (1, 0)
    return rho


def positive_pair(fields, t, v):
    """Return the two device.field records at indices 2 and 3."""
    # negfields.catalog indexes by the sign giving nonsquare roots.
    # Negating all four roots flips their character since p = 3 mod 4.
    rows = []
    for p, raw in fields[v, -t]:
        roots = tuple(t*r%p for r in raw)
        assert len(set(roots)) == 4
        for x in roots:
            assert (x**4+t*x**3+v*x**2+1)%p == 0
            assert pow(x, (p-1)//2, p) == 1
        rows.append((p, phase(p), roots))
    assert len(rows) == 2 and rows[0][0] > rows[1][0]
    return tuple(rows)


def direct_width(v, t, capacity):
    """Invert the short-transform height using independently constructed taps."""
    n = m.SHORT
    maximum = max(map(row_limit, native_taps(v, t)))
    height = int((capacity/maximum).to_integral_value(rounding=ROUND_CEILING))-1
    exponent = (height//n).bit_length()
    tail = (height >> (exponent-1))-n
    assert 0 <= tail < n
    last = (exponent*n+tail)//2
    return max(0, min(SIZE, last-q.START+1))


def audit(widths, fields):
    """Check actual a-parity for each (v,s) row at the frozen 26-bin horizon."""
    assigned = {}
    primes = set()
    loads = []
    fast_loads = []
    for v in sorted({v for v, _ in widths}):
        bounds = bounds_for(v, q.IDENTITY)
        for t in (-1, 1):
            pair = positive_pair(fields, t, v)
            primes.update(p for p, _, _ in pair)
            capacity = prod(p for p, _, _ in pair)
            limit = min(SIZE, width(capacity, bounds, 6))
            assert direct_width(v, t, capacity) == limit
            assigned[v, t] = (pair, capacity, limit, bounds)

    fallback = []
    raw = twists = 0
    for (v, s), length in sorted(widths.items()):
        for t in (-1, 1):
            pair, capacity, limit, bounds = assigned[v, t]
            # s=t*(-1)^a. Convert the general exclusive width to this parity.
            parity = int(s != t)
            start = q.START + (parity-q.START)%2
            exponents = range(start, q.START+min(SIZE, length), 2)
            assert exponents and s == t*(-1)**start
            raw += len(exponents)
            loads.append((m.range_test(capacity, exponents[-1], bounds, 6), v, s, t))
            fast = range(start, min(exponents.stop, q.START+limit), 2)
            if fast:
                load = m.range_test(capacity, fast[-1], bounds, 6)
                assert load < 1
                fast_loads.append((load, v, s, t))
                for a in (fast[0], fast[-1]):
                    for index, row in enumerate(pair, 2):
                        gpu.field(index, *row, t, v, a, limb=True)
                    twists += 8
            tail = exponents[len(fast):]
            if tail:
                assert m.range_test(capacity, tail[0], bounds, 6) >= 1
                fallback.extend((a, t, v) for a in tail)

    assert raw == sum(min(SIZE, length) for length in widths.values())
    assert len(loads) == 2*len(widths) and len(fallback) == len(set(fallback))
    print("Rows, signed classes, widths cross-checked, raw, twists",
          len(widths), len(loads), len(assigned), raw, twists)
    print("Distinct primes, min p, max gap in 32-bit words",
          len(primes), min(primes), (2**64-1-min(primes)) >> 32)
    print("Smallest product / 2^128", Decimal(min(row[1] for row in assigned.values()))/2**128)
    print("Worst raw load and v,s,t", *max(loads))
    print("Worst accepted load and v,s,t", *max(fast_loads))
    print("Fallback positions, (v,t) pairs, (v,s) rows, signed classes",
          len(fallback), len({(v, t) for a, t, v in fallback}),
          len({(v, t*(-1)**a) for a, t, v in fallback}),
          len({(v, t, a%2) for a, t, v in fallback}))
    for a, t, v in FIXTURES:
        pair, capacity, limit, bounds = assigned[v, t]
        assert 0 <= a-q.START < min(SIZE, widths[v, t*(-1)**a], limit)
        for index, row in enumerate(pair, 2):
            gpu.field(index, *row, t, v, a, limb=True)
        print("Fixture a,t,v,load", a, t, v, m.range_test(capacity, a, bounds, 6))
        print(pair)
    return fallback


def check_fallback(fallback):
    """Count the possible ordinary-path slots by a direct shallow replay."""
    primes = q.primes_to(1 << 18)
    raw, eligible17, eligible18 = Counter(), Counter(), Counter()
    for a, t, v in fallback:
        index = (a-q.START)//q.BIN
        raw[index] += 1
        if (v+t*(-1)**a)%3 and dual.witnesses.witness(a, t, v) is None:
            continue
        for p in primes:
            x = pow(2, a, p)
            if (x*x*(x*x+t*x+v)+1)%p == 0:
                if p > 1 << 17:
                    eligible17[index] += 1
                break
        else:
            eligible17[index] += 1
            eligible18[index] += 1
    print("Fallback totals (raw, TF17, TF18)", *(sum(c.values()) for c in (raw, eligible17, eligible18)))
    start = 0
    for depth, stop, _, _ in dual.FROZEN:
        counts = [sum(c[i] for i in range(start, stop)) for c in (raw, eligible17, eligible18)]
        print("Depth, end, raw fallback, TF17, TF18", depth, stop, *counts)
        start = stop
    return sum(eligible18.values())


def main():
    assert ORDER%PRIMARY_ORDER == 0 and ORDER%(2*m.WIDE) != 0
    # Verify old short and independent wide endpoints before replacing primaries.
    widths, _ = dual.physical()
    fields = catalog(ORDER, {v for v, _ in widths})
    fallback = audit(widths, fields)
    assert len(fallback) == 279
    assert check_fallback(fallback) == 40


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 48
        main()

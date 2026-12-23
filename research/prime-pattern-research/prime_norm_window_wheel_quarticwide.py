"""Check a fixed quartic shear and the cost of widening the exponent sieve."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from math import prod
from random import Random

import prime_norm_window_wheel_quarticmix as m
import prime_norm_window_wheel_quarticprice as q


VALUES = tuple(v for v in range(-303, 304, 2) if v % 3 and v != -1)
LENGTH = 1 << 20
ENDS = (LENGTH//2, 3*LENGTH//4, LENGTH)
SHEAR = q.IDENTITY.copy()
SHEAR[2] = (0, 0, 1, 1)
BITS = (4, 5, 6)
SEED = 20261220373


def algebra():
    # Integer powers verify the reciprocal and direct root inequalities.
    assert 18**4 > 18**3+303*18**2+1
    assert 4**10*305 < 8**10 and 4**5*305 < 13**5 and 4**5*18 < 8**5
    for trace in (-5, 5):
        for b in range(-19, 20):
            if b%2 and not b%5 and abs(25-2*b) < 13:
                assert b == 15
                for c in range(-7, 8):
                    assert (trace**5-5*trace**3*b+5*trace*b*b
                            +5*trace**2*c-5*b*c-5*trace)
    assert 4**22*305 < 11**22 and 2**11*305 < 4**11
    assert 4**22*305**3 < 9**22 and 2**17*305 < 3**17
    for b in (-3, 1, 3):
        # Polynomial Z^4 + b Z^2 + Z + 1 (negation handles the other sign).
        traces = [4, 0, -2*b, -3]
        for j in range(4, 18):
            traces.append(-b*traces[j-2]-traces[j-3]-traces[j-4])
        assert traces[11] and traces[13]
        print("b and traces 11, 13, 17", b, traces[11], traces[13], traces[17])
        if b == 1:
            assert abs(traces[17])**38 > 4**38*305**17


def carry_checks():
    assert q.START//m.SHORT >= 52 and q.START//m.WIDE >= 46
    assert (q.START+LENGTH-1)//m.SHORT <= 54
    assert 4*607*(2**55+1)+4*2**17 < 2**67
    assert 6*(2*2**128+2**67)+2**87+2**55 < 2**(46+87)
    assert 303*2**87+2**50+2**56 < 2**(46+50)
    assert max(abs(v).bit_count() for v in VALUES) == 7
    for v, t in product(VALUES, (-1, 1)):
        native = [q.row(w, t, v) for w in q.IDENTITY]
        assert max(sum(map(abs, r[4:])) for r in native) <= 607
        high = q.reduce_poly([0]*6+[1], t, v)
        assert high == [v-1, t, v*v-v-1, t*(2*v-1)]
        assert max(map(abs, high)) < 2**17
        assert q.row((0, 0, 1, t), t, v) == (-1, -2*t, 0, 0, 1, t, -v-1, t)


def bounds_for(v, basis):
    signed = []
    for t in (-1, 1):
        signed.append([m.row_bounds(q.row(w, t, v)) for w in q.transform(basis, t)])
    assert signed[0] == signed[1]
    return signed[0]


def width(capacity, bounds, bits):
    # Use proportionality in H to locate the transition, certify both sides exactly.
    initial = m.range_test(capacity, q.START, bounds, bits)
    height = m.cycle(m.SHORT, 2*q.START)
    lo, hi = 0, LENGTH
    while lo < hi:
        mid = (lo+hi)//2
        if initial*m.cycle(m.SHORT, 2*(q.START+mid)) < height:
            lo = mid+1
        else:
            hi = mid
    if lo:
        assert m.range_test(capacity, q.START+lo-1, bounds, bits) < 1
    if lo != LENGTH:
        assert m.range_test(capacity, q.START+lo, bounds, bits) >= 1
    return lo


def layouts(checks=True):
    fields = q.split_catalog(27, VALUES)
    plans = {(mode, k): {} for mode in ("native", "shear") for k in BITS}
    rng = Random(SEED)
    stats = Counter()
    replay_load = D(0)
    for v in VALUES:
        pair = fields[v]
        if len(pair) < 2:
            continue
        cap = prod(p for p, *_ in pair)
        native = bounds_for(v, q.IDENTITY)
        shear = bounds_for(v, SHEAR)
        limit = max(s for s, _, _ in native)*m.cycle(m.WIDE, 2*(q.START+LENGTH-1))
        assert limit < cap
        replay_load = max(replay_load, D(limit)/cap)
        for mode, bounds in (("native", native), ("shear", shear)):
            for k in BITS:
                plans[mode, k][v] = width(cap, bounds, k)
        if not checks:
            continue
        endpoints = {q.START+plans["shear", k][v]-1 for k in BITS if plans["shear", k][v]}
        if not endpoints:
            continue
        for t in (-1, 1):
            for a, n in product(endpoints | {q.START}, (m.SHORT, m.WIDE)):
                for p, order, root, roots in pair:
                    for x in roots:
                        q.twist(p, root, order, n, a, t*x % p)
                        stats["twists"] += 1
            for base in (q.IDENTITY, SHEAR):
                q.miniature(pair, q.transform(base, t), v, t, rng)
                stats["physical miniature"] += 1
            for k in BITS:
                if plans["shear", k][v]:
                    m.mini_step(v, t, 4, 29, t, k, SHEAR, rng, stats)
    print("replay load, checks", round(replay_load, 10), dict(stats))
    for key, widths in plans.items():
        possible = [v for v, w in widths.items() if w]
        assert all(widths[v] <= plans[key[0], 6][v] for v in widths)
        print(key, "rows, min, max, raw", len(possible), min(possible), max(possible),
              [sum(min(end, w) for w in widths.values()) for end in ENDS])
    return plans


def marked_positions(primes):
    for p in primes:
        period = p-1
        repetitions = (LENGTH+period-1)//period
        tiling = ((1 << (period*repetitions))-1)//((1 << period)-1)
        residues = {}
        y = pow(-2, q.START, p)
        for offset in range(period):
            center = -y*y-pow(y, -2, p)
            for sign in (-1, 1):
                key = (sign, (center-sign*y)%p)
                residues[key] = residues.get(key, 0) | (1 << offset)
            y = -2*y%p
        yield p, tiling, residues


def pilot(plans):
    primes = q.primes_to(1 << 17)
    small = [p for p in primes if 3 < p <= 251]
    growth = prod(1-1/p for p in primes if p > 251)
    masks = list(marked_positions(small))
    totals = Counter()
    rng = Random(SEED)
    probes = [0, LENGTH-1]+rng.sample(range(1, LENGTH-1), 14)
    for v in VALUES:
        sign = q.high_sign(v, 0)
        live = (1 << LENGTH)-1
        for p, tiling, residues in masks:
            strikes = residues.get((sign, v%p), 0)
            if strikes:
                live &= ~(strikes*tiling)
        for offset in probes:
            a = q.START+offset
            def composite(p):
                x = pow(2, a, p)
                return (x**4+q.high_sign(v, a%2)*x**3+v*x*x+1)%p == 0
            assert bool((live >> offset)&1) == (not any(map(composite, small)))
        for key, widths in plans.items():
            for end in ENDS:
                width_used = min(widths.get(v, 0), end)
                totals[key, end] += (live & ((1 << width_used)-1)).bit_count()
    print("through-251 direct flags, product", len(probes)*len(VALUES), growth)
    for key in plans:
        count = [totals[key, end] for end in ENDS]
        print(key, "observed, projected TF17", count, [round(c*growth) for c in count])


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 50
        algebra()
        carry_checks()
        pilot(layouts())

"""Odd projective orbits and exceptional Hasse coefficients for the line trace."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod
from time import process_time

from cubic_orientation import crt
from primitive import multiply
from quadratic_line_theta import (
    LIMIT, MASK, convolution, evaluate, initial_state, line_series, pack,
    powers, projective_directions, theta, transfer, unsigned_rows,
)
from quadratic_linear import prime_powers


SEVEN = sum(1 << j for j in range(7, LIMIT+1, 8))


def line(a, b, odd):
    first = second = 0
    size = 1
    for p, power in prime_powers(odd):
        inverse = pow(a if a % p else b, -1, power)
        first = crt(first, size, a*inverse % power, power)
        second = crt(second, size, b*inverse % power, power)
        size *= power
    return first, second


def rotate(g, odd):
    a, b = g
    return line(a-b, a+b, odd)


def conjugate(g, odd):
    return line(g[0], -g[1], odd)


@cache
def orbits(odd):
    remaining = {g for g in projective_directions(odd) if gcd(sum(x*x for x in g), odd) == 1}
    factors = prime_powers(odd)
    expected = prod(q//p*(p-1 if p % 4 == 1 else p+1) for p, q in factors)
    assert len(remaining) == expected
    groups = []
    while remaining:
        g = min(remaining)
        cycle = [g]
        for _ in range(3):
            cycle.append(rotate(cycle[-1], odd))
        assert rotate(cycle[-1], odd) == g
        members = set(cycle) | {conjugate(w, odd) for w in cycle}
        assert members <= remaining
        if odd == 1:
            kind = "single"
        elif len(members) == 8:
            kind = "generic"
        else:
            assert len(members) == len(set(cycle)) == 4
            axes = [w for w in cycle if conjugate(w, odd) == w]
            kind = "axis" if axes else "skew"
            if axes:
                assert len(axes) == 2
                g = axes[0]
        groups.append((kind, g, members))
        remaining.difference_update(members)
    counts = Counter(kind for kind, _, _ in groups)
    if odd > 1:
        assert counts["axis"] == 2**(len(factors)-1)
        split = all(p % 8 in (1, 7) for p, _ in factors)
        assert counts["skew"] == split*counts["axis"]
    return groups


def classes(odd, g):
    values = {(1, 0): Counter(), (0, 1): Counter(), (1, 1): Counter()}
    for x, y in unsigned_rows(odd, g):
        parity = x % 2, y % 2
        if parity != (0, 0):
            values[parity][x*x+y*y] += 1
    return tuple(values.values())


def products(odd, g, counts):
    horizontal, vertical, both = classes(odd, g)
    neighbor = rotate(g, odd)
    other_h, other_v, _ = classes(odd, neighbor)
    assert both == Counter({2*i: n for i, n in (other_h+other_v).items() if 2*i <= LIMIT})
    assert convolution(horizontal, vertical) == convolution(other_h, other_v)
    rows = unsigned_rows(odd, g)
    left = line_series(rows, 4, 2)[0]
    right = line_series(rows, 4, 0)[0]
    assert left+right == horizontal
    assert convolution(left, right) == convolution(vertical, both, 2, 2)
    counts["integer comparisons"] += 4


def orbit_polynomial(terms):
    # Expand Φ_r(H,V,t²)+Φ_r(V,H,t²), using s=H+V, p=HV.
    paired = set()
    for a, b, c in terms:
        for i in powers(abs(a-b)):
            paired.symmetric_difference_update([(i, c//2, (a+b-i)//2)])
    swapped = {(j, i, k) for i, j, k in paired}
    assert not paired & swapped and all(i % 2 and j % 4 == 0 for i, j, _ in paired)
    whole = paired | swapped
    skew = set()
    for i, j, k in whole:
        if j % 2:
            skew.symmetric_difference_update([(i+j, 0, k)])
    axis = {j: {(i, 0, k) for i, power, k in whole if power == j} for j in (1, 4)}
    return whole, skew, axis


def square(x):
    return multiply(x, x) & MASK


def axis_root(odd, g, p):
    # For precision LIMIT in sqrt(HV), the ordinary product needs twice that precision.
    u = prod(q for prime, q in prime_powers(odd) if g[0] % prime == 0)
    v = odd//u
    root = 0
    radius = isqrt(2*LIMIT)
    for a in range(u, radius+1, 2*u):
        for b in range(v, isqrt(2*LIMIT-a*a)+1, 2*v):
            root ^= 1 << ((a*a+b*b)//2)
    assert square(root) == p
    return root


def orbit_value(odd, g, kind, depth, levels, polynomials, counts):
    if kind == "single":
        delta = sum(1 << (i*i) for i in range(1, isqrt(LIMIT)+1, 2))
        fourth = square(square(delta))
        child = multiply(delta, fourth) & MASK
        return evaluate(levels[depth], (child, child, delta ^ fourth), counts) & SEVEN
    h, v, _ = map(pack, classes(odd, g))
    s, p = h ^ v, multiply(h, v) & MASK
    whole, skew, axis = polynomials[depth]
    if kind == "axis":
        first = evaluate(axis[1], (s, 0, p), counts)
        fourth = evaluate(axis[4], (s, 0, p), counts)
        return (multiply(axis_root(odd, g, p), first) ^ multiply(square(p), fourth)) & SEVEN
    if kind == "skew":
        return evaluate(skew, (s, 0, p), counts) & SEVEN
    other_h, other_v, _ = map(pack, classes(odd, rotate(g, odd)))
    t = other_h ^ other_v
    return evaluate(whole, (s, t, p), counts) & SEVEN


def compare(levels, polynomials):
    start = process_time()
    counts = Counter()
    for odd in range(1, 106, 2):
        for kind, g, members in orbits(odd):
            counts[kind+" census"] += 1
            if odd > 35:
                continue
            for w in members:
                products(odd, w, counts)
            for depth in (0, 1):
                value = orbit_value(odd, g, kind, depth, levels, polynomials, counts)
                expected = 0
                individual = 0
                for w in members:
                    state = initial_state(unsigned_rows(odd, w))
                    part = evaluate(levels[depth], state, counts) & SEVEN
                    individual += part.bit_count()
                    expected ^= part
                assert expected == value
                counts[kind+" checks"] += 1
                counts[kind+" odd"] += value.bit_count()
                counts["cancelled terms"] += individual-value.bit_count()
    print("Census and comparison CPU", process_time()-start, dict(counts))


def recover(levels, polynomials):
    cases = []
    for a in range(7, LIMIT+1, 8):
        for spacing in ((16, 32, 48, 64, 80, 96) if a <= 511 else (512,)):
            slots = range(1, 1+isqrt((a*a-1)//2)//spacing, 2)
            if slots and all(gcd(a, spacing*s) == 1 for s in slots):
                cases.append((a, spacing, slots))
    needed = {spacing*s//2 for _, spacing, slots in cases for s in slots}
    counts = Counter()
    orbits.cache_clear()
    start = process_time()
    queries = {}
    for level in sorted(needed):
        power = level & -level
        odd = level//power
        depth = power.bit_length()-4
        total = generic = 0
        for kind, g, members in orbits(odd):
            value = orbit_value(odd, g, kind, depth, levels, polynomials, counts)
            counts[kind] += 1
            counts["lines"] += len(members)
            total ^= value
            if kind == "generic":
                generic ^= value
        queries[level] = total, generic
    evaluated = process_time()
    answers = {}
    for a, spacing, slots in cases:
        for s in reversed(slots):
            total, generic = queries[spacing*s//2]
            bits = ((total >> a) & 1) + 2*((generic >> a) & 1)
            for t in range(3*s, slots.stop, 2*s):
                bits ^= answers[a, spacing, t]
                counts["XORs"] += 1
            answers[a, spacing, s] = bits
    recovered = process_time()
    for (a, spacing, s), bits in answers.items():
        assert bits % 2 == len(theta(a*a-2*(spacing*s)**2)) % 2
        counts["odd"] += bits % 2
        counts["omission errors"] += bits in (1, 2)
    assert len(answers) == 526 and counts["odd"] == 209
    print("Cases, labels, levels", len(cases), len(answers), len(queries))
    print("Evaluation, recovery, reference CPU", evaluated-start, recovered-evaluated,
          process_time()-recovered, dict(counts))


def bounds():
    # Same smoothing and absolute dual count as quadratic_reverse.md, with the tighter wheel.
    wheel_low = 24_140_073
    odd_upper = 24_228_000+25
    scale = 27_682_736
    first = odd_upper-2*scale
    second = 55_365_474+2*odd_upper-4*scale
    assert max(first, second) == -6_909_420
    tail = second+100+4*401+1
    assert tail == -6_907_715
    exceptional = 2+1_031_727
    assert exceptional-wheel_low < tail
    assert 40+max(exceptional-wheel_low, tail)+1 < -6_907_670
    assert 24_139_963+65+3-wheel_low+40 == -2
    assert wheel_low-4-1-3 == 24_140_065
    print("Dual, pooled short-orbit upper exponents, generic orbit lower exponent",
          tail, 40+tail+1, wheel_low-8)


if __name__ == "__main__":
    start = process_time()
    levels = [{(1, 2, 8)}]
    for _ in range(4):
        levels.append(transfer(levels[-1]))
    levels.append(transfer({t for t in levels[-1] if sum(t) <= LIMIT}, LIMIT))
    polynomials = [orbit_polynomial(levels[n+2]) for n in range(3)]
    print("Formal setup, polynomial sizes", process_time()-start,
          [(len(g), len(s), len(a[1]), len(a[4])) for g, s, a in polynomials])
    recover(levels, polynomials)
    compare(levels, polynomials)
    bounds()


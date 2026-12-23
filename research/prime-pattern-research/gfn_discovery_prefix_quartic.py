"""Small-field checks of the 00 prefix moments, fibers and subgroup shifts."""

from collections import Counter
from cmath import rect
from fractions import Fraction
from itertools import product
from math import fsum, tau

from gfn_discovery_prefix_triples import trial_prime


def production_bounds():
    """Check the worst exponents using only outward rational bounds."""
    prime_bits = 332_000_000
    group_bits = prime_bits // 2 - 505
    # B^4 <= sqrt(L). For A >= 420, floor(A/20) >= A/21.
    assert group_bits >= 8 * 6 and (2**6)**2 >= 420
    assert 4 * (20 + 4) < 20**2
    assert prime_bits > 40 and group_bits > 12  # 12 p^.9 < p and 40 sqrt(L) < L
    assert 4 * (96 + 336) <= 4096
    loss = 160_001
    assert 3 - Fraction(3, 10) * prime_bits < -loss
    for n in (1, 2, 3):
        # Bound 5/L plus the Holder term, allowing half the target to each.
        target = -(n + 1) * loss - 1
        inside = 16 + 505 * (2*n + Fraction(1, 8)) - Fraction(prime_bits, 16)
        assert inside < -20_746_000
        assert 3 - group_bits < target and inside / (2*n) < target
        print("Dimension, upper log inside Holder, log term, target",
              n, inside, inside / (2*n), target)
    assert 75_000_000 > loss and loss == 2 * 80_000 + 1


def quartic(t, u, s, k, d):
    """Eliminate the last two roots, keeping t = x+y and u = xy."""
    return (-u*u + u*(t*t + s*t + k - s*s)
            - s*t**3 + s*s*t*t - s*k*t - d)


def pair(t, u, s, r):
    return t**4 - 4*t*t*u + 2*u*u + (s-t)**4 - r


def components(p):
    # Each restriction has degree at most four. For xy=c, use t as the
    # free indeterminate rather than sampling only attained trace values.
    assert p > 4
    field = range(p)
    axes = lines = pair_lines = 0
    for c in range(1, p):
        cube_root = (c*c+c+1) % p == 0
        axis = [(a+c, a*c) for a in field]  # Covers both coordinate orders.
        line = [(a+c*a, c*a*a) for a in field]
        hyperbola = [(a, c) for a in field]
        for s, k, d in product(field, repeat=3):
            fixed, slope, inverse = [
                all(quartic(t, u, s, k, d) % p == 0 for t, u in family)
                for family in (axis, line, hyperbola)]
            assert fixed == (c == s and (d+k*s*s) % p == 0)
            assert slope == (cube_root and k == d == 0)
            assert not inverse
            axes += fixed
            lines += slope
        for s, r in product(field, repeat=2):
            fixed, slope, inverse = [
                all(pair(t, u, s, r) % p == 0 for t, u in family)
                for family in (axis, line, hyperbola)]
            assert not fixed and not inverse
            assert slope == (cube_root and s == r == 0)
            pair_lines += slope
    assert (axes, lines, pair_lines) == (p*(p-1), 2*p, 2)
    print("Field, fixed axes per order, slopes, pair slopes", p, axes, lines, pair_lines)


def four_roots(p, roots, key, checks):
    x, y, z, w = roots
    s, q, r = key
    k = (s*s-q)*pow(2, -1, p) % p
    d = (s**4 - 4*s*s*k + 2*k*k - r)*pow(4, -1, p) % p
    t, u = x+y, x*y
    assert (k-u-t*(s-t)) % p == z*w % p
    assert d == (u*z*w - s*(u*(z+w)+t*z*w)) % p
    assert quartic(t, u, s, k, d) % p == 0
    checks["wrong Newton sign"] += quartic(t, u, s, k, -d) % p != 0
    triple_zero = (d+k*s*s) % p == 0
    assert triple_zero == (s in roots)
    checks["zero triple"] += triple_zero
    checks["zero sum"] += s == 0
    return s == 0 or triple_zero


def dot_mod(a, b, p):
    return sum(x*y for x, y in zip(a, b, strict=True)) % p


def panel(p, group, powers, checks):
    n = len(group)
    m = len(powers)
    points = {x: tuple(pow(x, j, p) for j in powers) for x in group}

    def key(roots):
        rows = [points[x] for x in roots]
        return tuple(sum(col) % p for col in zip(*rows, strict=True))

    moments = Counter(key(xs) for xs in product(group, repeat=m))
    energy = sum(count**2 for count in moments.values())
    if m == 3:
        assert sum(v for h, v in moments.items() if h[0] == 0) <= n*n
        for h, count in moments.items():
            assert count <= (6 if h[0] else 2*n)
            checks["above six"] += count > 6
        assert energy <= 8*n**3
    else:
        assert max(moments.values()) <= 4 and energy <= 4*n*n

    sums = Counter()
    exceptional = 0
    for roots in product(group, repeat=m+1):
        h = key(roots)
        sums[h] += 1
        if m == 3:
            exceptional += four_roots(p, roots, h, checks)
        else:
            x, y, z = roots
            s, r = h
            assert (s-x-y) % p == z and pair(x+y, x*y, s, r) % p == 0
            exceptional += s == 0
    assert exceptional <= (5*n**3 if m == 3 else n*n)
    checks["ordered roots"] += sum(sums.values())

    # A common subgroup shift permutes the sum histogram exactly.
    for a, shift in points.items():
        for h, count in sums.items():
            moved = tuple(x*y % p for x, y in zip(h, shift, strict=True))
            assert sums[moved] == count
            checks["wrong powers"] += sums[tuple(x*a % p for x in h)] != count

    phases = [rect(1, tau*j/p) for j in range(p)]
    spectrum = {b: sum(phases[dot_mod(b, v, p)] for v in points.values()) / n
                for b in product(range(p), repeat=m)}
    complete = fsum(abs(value)**(2*m) for value in spectrum.values())
    assert abs(complete - p**m*energy/n**(2*m)) < 1e-10
    checks["frequencies"] += len(spectrum)
    for b in ((1,)*m, tuple((-1)**j % p for j in range(m))):
        total = 0j
        for h, count in sums.items():
            frequency = tuple(x*y % p for x, y in zip(h, b, strict=True))
            total += count*spectrum[frequency]
        assert abs(total/n**(m+1) - spectrum[b]**(m+1)) < 1e-10
    checks["panels"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the finite-field assertions")
    production_bounds()
    checks = Counter()
    for p in (5, 7, 11, 13):
        trial_prime(p)
        if p in (7, 13):
            components(p)
        for index in range(1, p):
            if (p-1) % index == 0:
                group = {pow(x, index, p) for x in range(1, p)}
                assert len(group)*index == p-1
                for powers in ((1, 2, 4), (1, 4)):
                    panel(p, group, powers, checks)
    assert checks == {
        "panels": 34, "ordered roots": 38_198, "frequencies": 22_022,
        "above six": 14, "zero triple": 9_910, "zero sum": 2_990,
        "wrong Newton sign": 31_176, "wrong powers": 17_925,
    }
    print(dict(checks))

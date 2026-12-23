"""Global rational and polynomial maps between two-square counts."""

from collections import Counter
from itertools import combinations
from math import ceil, gcd, isqrt, log, log1p
from time import process_time

from flint import ctx

from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_band34 import records, selected, trial31


def norm(z):
    x, y = z
    return x*x+y*y


def conj(z):
    x, y = z
    return x, -y


def mul(z, w):
    x, y = z
    u, v = w
    return x*u-y*v, x*v+y*u


def power(z, exponent):
    value = (1, 0)
    for _ in range(exponent):
        value = mul(value, z)
    return value


def gaussian_gcd(z, w):
    while w != (0, 0):
        d = norm(w)
        u, v = mul(z, conj(w))
        q = ((u+d//2)//d, (v+d//2)//d)
        a, b = mul(q, w)
        remainder = (z[0]-a, z[1]-b)
        assert norm(remainder) < d
        z, w = w, remainder
    return z


def recover(target, numerator, denominator):
    """Use the Gaussian ratio alone to recover a divisor or a point."""
    x, y = mul(numerator, conj(denominator))
    g = gcd(x, y)
    primitive = x//g, y//g
    divisor = gcd(target, norm(primitive))
    assert divisor > 1
    if divisor < target:
        return "factor", divisor
    point = gaussian_gcd((target, 0), primitive)
    assert norm(point) == target
    return "point", point


def marks(n):
    """Independent enumeration of the positive, odd-first convention."""
    result = set()
    for x in range(1, isqrt(n)+1, 2):
        y = isqrt(n-x*x)
        if y and x*x+y*y == n:
            result.add((x, y))
    return result


def check_recovery(target, points, num, den, counts):
    kind, result = recover(target, num, den)
    if kind == "factor":
        assert 1 < result < target and target % result == 0
    else:
        x, y = map(abs, result)
        assert ((x, y) if x % 2 else (y, x)) in points
    counts[kind] += 1


def rational_maps(rows):
    """Test several degrees using rational maps with nonconstant denominators."""
    checks = Counter()
    for n, source in rows:
        for m, target in rows:
            if n != m and gcd(n, m) != 1:
                continue
            # F(z) = c z^l (z+a)^r / (n + conjugate(a) z)^r.
            # N(a)=5 differs from all source norms, so no factor cancels.
            a = (1, 2)
            u, v = min(source), min(target)
            for r in range(4):
                for ell in range(-2, 3):
                    num = mul(v, power(u, max(0, r-ell)))
                    den = power(u, max(0, ell-r))
                    z = max(source)
                    shifted = z[0]+a[0], z[1]+a[1]
                    x, y = mul(conj(a), z)
                    top = mul(mul(num, power(z, max(0, ell))), power(shifted, r))
                    bottom = mul(mul(den, power(z, max(0, -ell))), power((n+x, y), r))
                    assert norm(top) == m*norm(bottom) > 0
                    checks["maps"] += 1

                    # Extract from the constant of P and leading coefficient of Q.
                    first = conj(mul(num, power(a, r)))
                    last = mul(den, power(conj(a), r))
                    assert norm(first)*n**max(0, ell-r) == m*norm(last)*n**max(0, r-ell)
                    odd = (r+abs(ell)) % 2
                    if n != m or not odd:
                        check_recovery(m, target, first, last, checks)
                    if n != m and odd:
                        check_recovery(n, source, first, last, checks)
    return checks


def polynomial_maps(rows):
    """Find the reduced denominator directly for maps from two source circles."""
    checks = Counter()
    for (n, source), (k, other), (m, target) in combinations(rows, 3):
        if gcd(n, k) != 1 or gcd(n*k, m) != 1:
            continue
        for z in source:
            for w in other:
                for a, b in ((1, 1), (2, 1), (1, 3), (4, 2)):
                    multiplier = mul(power(z, a), power(conj(w), b))
                    x, y = mul(min(target), conj(multiplier))
                    denominator = norm(multiplier)
                    reduced = denominator//gcd(x, y, denominator)
                    g, h = gcd(*z), gcd(*w)
                    assert reduced == (n//g)**a*(k//h)**b
                    checks["imprimitive" if g*h > 1 else "primitive"] += 1
    return checks


def specialization():
    """A degree-one ratio attaining the finite specialization bound."""
    hits = []
    for t in range(100):
        target = 17+24*t
        y, den = 40+28*t, 10+t
        residue = den*den+y*y-target*den*den
        assert residue == -24*t*(t-2)*(t-10)
        if not residue:
            assert y % den == 0 and (1, y//den) in marks(target)
            assert marks(target+24)
            hits.append(t)
    assert hits == [0, 2, 10]
    print("Degree-one specialization labels", hits)


def archive():
    cutoff = 17_183_108_573
    count = 4_798_585
    assert 3*(COUNT-1) < cutoff and (2*(COUNT-1)).bit_length() < EXPONENT
    trial = trial31()
    for t, _ in records():
        trial[t//8] &= ~(1 << (t%8))
    # Two entries have separate algebraic factorizations in proth_eta_products.md.
    unresolved = {t for t in special_multipliers() if selected(trial, t)}
    unresolved -= {1_568_424, 47_601_666}
    assert len(unresolved) == 440
    roots = range(1, isqrt((3*COUNT-1)//2)+1)
    square = {(2*s*s-2)//3 for s in roots if s % 3}
    assert unresolved <= square
    print("Square family, raw and unresolved", len(square), len(unresolved))
    upper = 183e-9
    print("2e + d lower bound, entire archive", count-1)
    print("Minimum labels at 50%, union bound, independent model",
          ceil(0.5/upper), ceil(log(0.5)/log1p(-upper)))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    specialization()
    for exponent in (3, 5, 7):
        values = [1+((2+3*t) << exponent) for t in range(24)]
        circles = [(n, marks(n)) for n in values]
        represented = [(n, points) for n, points in circles if points]
        print("Exponent, represented, rational, polynomial", exponent, len(represented),
              dict(rational_maps(represented)), dict(polynomial_maps(represented)))
    archive()
    print("CPU seconds", round(process_time()-start, 4))

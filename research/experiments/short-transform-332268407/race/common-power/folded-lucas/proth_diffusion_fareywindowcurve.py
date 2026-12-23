"""Exact tests for simultaneous small roots of shared quadratic windows."""

from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz_poly

from proth_diffusion_fareywindow import matrix


S = fmpz_poly([0, 1])
FIRST = 3073
SIZE = 1 << 26


def cross(h, k):
    a, b, c = h
    d, e, f = k
    return b*f-c*e, c*d-a*f, a*e-b*d


def discriminant(h):
    c, b, a = h
    return b*b-4*a*c


def checks_on_rows(rows, modulus, center):
    """Check exact ideal membership; the norm is tested before row selection."""
    for a, b, c in rows:
        assert not (a-center*b+center**2*c) % modulus
    h, k = rows[:2]
    v0, v1, v2 = cross(h, k)
    assert not (v1+center*v0) % modulus
    assert not (v2-center**2*v0) % modulus
    minors = [sum(u*v for u, v in zip((v0, v1, v2), row)) for row in rows[2:]]
    assert all(minor and not minor % modulus for minor in minors)
    common = minors[0]
    for minor in minors[1:]:
        common = common.gcd(minor)
    assert common == common.content()*S**6*modulus

    # Eliminate e twice as an independent certificate.
    results = []
    for row in rows[1:3]:
        a, b, c = cross(h, row)
        results.append(b*b-a*c)
    both = results[0].gcd(results[1])
    assert both == both.content()*S**8*modulus
    print("Nonzero minors, first degree, gcd degree, two-resultant gcd degree",
          len(minors), minors[0].degree(), common.degree(), both.degree())


def short_rows(m, degree, bound, smallest):
    a = 29 << m
    modulus = a*S**2+1
    rng = Random(120521)
    coef = [rng.randrange(a), rng.randrange(a)]
    center = fmpz_poly(coef)
    mat, scales = matrix(a, coef, degree, 2, bound, 256)
    reduced = mat.lll(gram="approx")
    eligible = []
    for row in reduced.tolist():
        if sum(abs(v) for v in row)**2 >= modulus(smallest):
            continue
        assert all(v % scale == 0 for v, scale in zip(row, scales))
        plain = [v//scale for v, scale in zip(row, scales)]
        width = degree+1
        eligible.append([fmpz_poly(plain[j*width:(j+1)*width]) for j in range(3)])
    print("Exponent, s bound, degree, short rows", m, bound, degree, len(eligible))
    checks_on_rows(eligible, modulus, center)
    return eligible


def square_masks(poly):
    """Possible indices modulo small primes, retaining zeros and singular cases."""
    masks = []
    for p in range(5, 252, 2):
        if any(p % i == 0 for i in range(3, isqrt(p)+1, 2)):
            continue
        squares = {i*i % p for i in range(p)}
        coeffs = [int(v % p) for v in poly]
        allowed = bytearray(p)
        for i in range(p):
            s = (FIRST+6*i) % p
            y = 0
            for c in reversed(coeffs):
                y = (s*y+c) % p
            allowed[i] = y in squares
        masks.append((p, allowed))
    return masks


def square_filter(poly, size):
    masks = square_masks(poly)
    # Lift one period at a time, then compare each survivor with the other masks.
    period = 1
    live = [0]
    for p, allowed in masks[:6]:
        live = [start+i for start in range(0, min(size, period*p), period)
                for i in live if start+i < size and allowed[(start+i) % p]]
        period *= p
    initial = 0
    results = []
    remaining = sorted(masks[6:], key=lambda entry: sum(entry[1])/entry[0])
    for start in range(0, size, period):
        block = [start+i for i in live if start+i < size]
        initial += len(block)
        for p, allowed in remaining:
            block = [i for i in block if allowed[i % p]]
            if not block:
                break
        results.extend(block)
    return initial, results


def is_square(y):
    return y >= 0 and isqrt(y)**2 == y


def controls():
    # Force integral examples of a nonsquare polynomial for the modular screen.
    planted = (0, 1, 107, 2032, 4095)
    poly = S**2
    term = S**0
    for i in planted:
        term *= S-(FIRST+6*i)
    poly += term
    _, live = square_filter(poly, 4096)
    exact = [i for i in range(4096) if is_square(int(poly(FIRST+6*i)))]
    assert set(planted) <= set(exact) <= set(live)
    assert [i for i in live if is_square(int(poly(FIRST+6*i)))] == exact
    print("Planted square values, modular survivors, direct squares", len(planted), len(live), len(exact))

    # Active linear branch L, independent eL, and split quadratic (e−1)L.
    a = 29 << 59
    q, radius, bound = 31, 1024, 160
    assert (a+1) % q == 0
    assert ((bound**2+1+q*radius)*(radius+1))**2 < a+1
    modulus = a*S**2+1
    center = ((a+1)//q)*S**2
    linear = (S**2-1, q*S**0, 0*S)
    shifted = (0*S, S**2-1, q*S**0)
    split = tuple(x-y for x, y in zip(shifted, linear))
    for c, b, k in (linear, shifted, split):
        assert not (c-b*center+k*center**2) % modulus
    v0, v1, v2 = cross(linear, shifted)
    assert v0 == q*q and v1**2 == v0*v2
    hits = []
    for s in range(1, bound+1):
        n, c = int(modulus(s)), int(center(s))
        for e in range(-radius, radius+1):
            g = gcd(n, c+e)
            if g*g < n or g == n:
                continue
            assert n//g == q and q*e+s*s-1 == 0
            assert gcd(n, int(v0(s))) in (q, q*q)
            hits.append((s, e))
    expected = [(s, (1-s*s)//q) for s in range(1, bound+1) if (s*s-1) % q == 0]
    assert hits == expected
    print("Direct offset checks and proper hits", bound*(2*radius+1), len(hits))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    short_rows(511, 12, 32, 1)
    middle = process_time()
    rows = short_rows(2431, 8, 1 << 29, FIRST)
    last = process_time()
    delta = discriminant(rows[0])
    initial, live = square_filter(delta, SIZE)
    actual = [i for i in live if is_square(int(delta(FIRST+6*i)))]
    assert not actual
    print("First-row discriminant degree, first six primes, all masks, exact",
          delta.degree(), initial, len(live), len(actual))
    print("CPU seconds controls, whole-progression certificate, single-row screen",
          round(middle-start, 4), round(last-middle, 4), round(process_time()-last, 4))

"""Detect all zero Jacobi symbols of one probe on a quadratic label interval."""

from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from proth_diffusion_fareywindowbox import norm_gcd
from proth_diffusion_fareywindowradix import AC, FIRST, Y_BITS


def norm_poly(coeffs):
    """Interpolate Res(1+928*z*t^6, G(t)) as a polynomial in z."""
    g = fmpz_poly(coeffs)
    if not 0 <= g.degree() <= 5:
        raise ValueError("expected a nonzero probe of degree at most five")
    values = [fmpz_poly([1, 0, 0, 0, 0, 0, AC*j]).resultant(g)
              for j in range(1, g.degree()+2)]
    result = fmpz_poly()
    term = fmpz_poly([1])
    den = 1
    for j in range(1, len(values)+1):
        coefficient, rem = divmod(values[0], den)
        assert not rem
        result += term*coefficient
        term *= fmpz_poly([-j, 1])
        den *= j
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def elimination(coeffs):
    """Short exact substitution for primitive binomials of degree dividing six."""
    g = fmpz_poly(coeffs)
    j = g.degree()
    if j in (1, 2, 3) and all(g[i] == 0 for i in range(1, j)) and gcd(g[0], g[j]) == 1:
        power = 6//j
        return fmpz_poly([g[j]**power, AC*(-g[0])**power])
    return norm_poly(coeffs)


def levels(rows):
    tree = [rows]
    while len(rows) > 1:
        nxt = [a*b for a, b in zip(rows[::2], rows[1::2])]
        if len(rows) % 2:
            nxt.append(rows[-1])
        rows = nxt
        tree.append(rows)
    return tree


def reverse(coeffs, exponent, start, count, packet):
    """One powering per packet of small integer resultants and sparse descent."""
    formula = elimination(coeffs)
    g = fmpz_poly(coeffs)
    hits = {}
    leaves = 0
    for base in range(start, start+count, packet):
        end = min(base+packet, start+count)
        tree = levels([abs(formula((FIRST+6*i)**2)) for i in range(base, end)])
        modulus = tree[-1][0]
        y = pow(fmpz(2), exponent, modulus)
        h = modulus.gcd(g(y))
        if h == 1:
            continue
        active = [(0, h, AC*pow(y, 6, h) % h)]
        for row in reversed(tree[:-1]):
            children = []
            for j, value, a in active:
                for idx in range(2*j, min(2*j+2, len(row))):
                    d = row[idx].gcd(value)
                    if d > 1:
                        children.append((idx, d, a%d))
            active = children
        for j, value, a in active:
            leaves += 1
            i = base+j
            divisor = value.gcd(1+a*(FIRST+6*i)**2)
            if divisor > 1:
                hits[i] = int(divisor)
    return hits, leaves


def blocked(coeffs, exponent, start, count):
    """Even polynomial in each block midpoint, then localize modulo reduced gcds."""
    modulus = abs(fmpz_poly(coeffs)(fmpz(1) << exponent))
    if not modulus:
        return {i: 1+(AC*(FIRST+6*i)**2 << (6*exponent))
                for i in range(start, start+count)}, 0
    if modulus == 1:
        return {}, 0
    a = AC*pow(fmpz(2), 6*exponent, modulus) % modulus
    if not a:
        return {}, 0
    ring = fmpz_mod_poly_ctx(modulus)
    width = isqrt(count-1)+1
    terms = []
    for j in range(width//2):
        h = 3*(width-1-2*j)
        t = a*h*h
        terms.append(ring([(1+t)**2, 2*a*(1-t), a*a]))
    if width % 2:
        terms.append(ring([1, a]))
    polynomial = levels(terms)[-1][0]
    starts = range(start, start+count, width)
    points = [(FIRST+6*i+3*(width-1))**2 for i in starts]
    values = polynomial.multipoint_evaluate(points)
    hits = {}
    volume = 0
    for i, z in zip(starts, values, strict=True):
        reduced = modulus.gcd(int(z))
        if reduced == 1:
            continue
        volume += reduced.bit_length()
        small = a % reduced
        for j in range(i, min(start+count, i+width)):
            divisor = reduced.gcd(1+small*(FIRST+6*j)**2)
            if divisor > 1:
                hits[j] = int(divisor)
    return hits, volume


def individual(coeffs, exponent, start, count):
    hits = {}
    for i in range(start, start+count):
        s = FIRST+6*i
        result = norm_gcd(AC*s*s, coeffs, exponent)[0]
        if result > 1:
            hits[i] = result
    return hits


def literal(coeffs, exponent, start, count):
    y = 1 << exponent
    g = sum(c*y**j for j, c in enumerate(coeffs))
    hits = {}
    for i in range(start, start+count):
        n = 1+AC*(FIRST+6*i)**2*y**6
        divisor = gcd(n, g)
        if divisor > 1:
            hits[i] = divisor
    return hits


def linear(coeffs, exponent, start, count):
    """One materialized probe with straightforward scalar gcds."""
    modulus = abs(fmpz_poly(coeffs)(fmpz(1) << exponent))
    a = AC*pow(fmpz(2), 6*exponent, modulus) % modulus
    hits = {}
    for i in range(start, start+count):
        divisor = modulus.gcd(1+a*(FIRST+6*i)**2)
        if divisor > 1:
            hits[i] = int(divisor)
    return hits


def controls():
    zero = repeated = false_leaves = checks = labels = 0
    rng = Random(2026121814)
    for exponent in (1, 3, 15, 59, 137):
        probes = [[1], [0, 1], [1, 1], [1, 0, -1], [5, 2, 1],
                  [31**3], [-(1 << exponent), 1], [1, 0, 0, 0, -1, 0]]
        for degree in range(6):
            p = [rng.randrange(-16, 17) for _ in range(degree+1)]
            p[-1] = p[-1] or 1
            probes.append(p)
        for coeffs in probes:
            size = rng.randrange(1, 140)
            start = rng.randrange(20)
            args = (coeffs, exponent, start, size)
            expected = literal(*args)
            assert individual(*args) == expected
            recovered, visits = reverse(*args, 9)
            assert recovered == expected == blocked(*args)[0]
            zero += not expected
            repeated += len(expected) > 1
            checks += 1
            labels += size
            false_leaves += visits-len(expected)
    print("Control intervals, labels, empty, multiple hits, false candidates",
          checks, labels, zero, repeated, false_leaves)


def run_short():
    probes = (([-31, 0, 0, 1], 25_829_300),
              ([-7709, 0, 0, 1], 4096),
              ([-31, -31, -31, 1, 1, 1], 25_829_300),
              ([5, 2, 1], 4096))
    for coeffs, start in probes:
        args = (coeffs, Y_BITS, start, 4096)
        begin = process_time()
        reference = individual(*args)
        first = process_time()
        single, _ = reverse(*args, 1)
        second = process_time()
        small, visits = reverse(*args, 8)
        third = process_time()
        medium, _ = reverse(*args, 32)
        end = process_time()
        assert reference == single == small == medium
        assert all((1+AC*(FIRST+6*i)**2*pow(2, 6*Y_BITS, g)) % g == 0
                   for i, g in reference.items())
        times = (begin, first, second, third, end)
        print("Target", coeffs, start, visits, reference,
              [round(1000*(b-a), 4) for a, b in zip(times, times[1:])])


def run_long():
    cases = [([3, 9, 177, 17, -15, 5], 163, size) for size in (256, 1024, 4096, 16384)]
    cases.append(([5, 2, 1], 101, 4096))
    for coeffs, exponent, size in cases:
        args = (coeffs, exponent, 0, size)
        begin = process_time()
        reference = linear(*args)
        first = process_time()
        grouped, visits = reverse(*args, 64)
        second = process_time()
        result, volume = blocked(*args)
        end = process_time()
        assert reference == grouped == result
        times = (begin, first, second, end)
        print("Materialized", exponent, size, visits, len(result), volume,
              [round(1000*(b-a), 4) for a, b in zip(times, times[1:])])


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    run_short()
    run_long()
    print("Total CPU", process_time()-start)

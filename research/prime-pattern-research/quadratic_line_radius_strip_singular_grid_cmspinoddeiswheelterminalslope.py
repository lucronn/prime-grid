"""Direct finite replay of mixed-scale traces and their Euler polynomials."""

from collections import Counter
from functools import reduce
from math import isqrt
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower import rank, section
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import dilate, indices, multiply, trunc, unary


DEGREE = 4095
LAST = 2047


def product(*factors):
    result = 1
    for factor in factors:
        result = multiply(result, factor, DEGREE)
    return result


def square_power(poly, e):
    return dilate(poly, e, DEGREE)


def anchor(o, a, cross, stats):
    s = a[0] ^ a[1]
    delta = product(*a)
    powers = {0: 1}
    for k in range(2, 7, 2):
        powers[k] = product(powers[k-2], square_power(s, 2))
    for i, u in enumerate(o):
        for e in (2, 4, 8):
            terms = product(powers[e-2], product(cross, a[i]) ^ product(delta, o[1-i]))
            first = terms
            j = 2
            while 2*j <= e:
                terms ^= product(square_power(delta, j), powers[e-2*j], u)
                j *= 2
            assert terms == product(u, square_power(a[i], e))
            stats["anchor cases"] += 1
            stats["omitted higher terms"] += (terms ^ first).bit_count()


def check_traces():
    stats = Counter()
    for m in (4, 8, 16, 32):
        for c in range(1, 2*m, 2):
            x = [trunc(section(1, 2*m, c+i*m), DEGREE) for i in range(2)]
            first = x[0] ^ x[1]
            dx = product(*x)
            for d in range(c % 4, 2*m, 4):
                y = [trunc(section(3, 2*m, d+i*m), DEGREE) for i in range(2)]
                third = y[0] ^ y[1]
                dy = product(*y)
                correction = product(first, dy)
                residue = (c*c+6*d*d) % (4*m)
                selector = sum(1 << i for i in range(residue, DEGREE+1, 4*m))
                assert correction & selector == product(x[1], dy) & selector
                stats["selected correction bits"] += (correction & selector).bit_count()
                for eps in (0, 1):
                    a = (c+3*d+eps*m)//4
                    b = (c-d+eps*m)//4
                    paired = product(x[0], y[eps]) ^ product(x[1], y[1-eps])
                    rotated = product(section(1, m, a), section(3, m, b))
                    rotated ^= product(section(1, m, a+m//2), section(3, m, b+m//2))
                    assert paired == square_power(rotated, 4)
                    target = product(x[0], square_power(y[eps], 2))
                    second = product(x[1], square_power(y[1-eps], 2))
                    assert target ^ second == product(paired, third) ^ correction
                    assert second & selector == 0
                    stats["paired cases"] += 1
                    stats["omitted mixed correction"] += correction.bit_count()
                    if eps == 0:
                        other = product(square_power(x[0], 4), y[0]) ^ product(square_power(x[1], 4), y[1])
                        main = product(first, square_power(first, 2), paired)
                        assert other == main ^ product(third, dx, square_power(first, 2) ^ dx)
                        stats["companion cases"] += 1
                        stats["omitted companion correction"] += (other ^ main).bit_count()
                        anchor(x, y, paired, stats)
                        anchor(y, x, paired, stats)
    print("Traces", dict(stats))


def canonical(r, p):
    return min(r % p, (-r) % p)


def direct(p):
    result = {r: 0 for r in range(1, p//2, 2)}
    limit = 7+24*LAST
    for z in range(1, isqrt(limit//6)+1, 2):
        inverse = pow(z, -1, p)
        for r in range(1, isqrt(limit-6*z*z)+1, 2):
            if r % 3:
                j = (r*r+6*z*z-7)//24
                result[canonical(r*inverse, p)] ^= 1 << j
    return result


def basis_rows(last_degree):
    # E^7 = E^3 E^4 and E^24 is the eighth power of the triangular series.
    euler = 0
    for k in range(-isqrt(LAST), isqrt(LAST)+1):
        degree = k*(3*k-1)//2
        if degree <= LAST:
            euler |= 1 << degree
    phi = unary(4, 1, LAST)
    row = multiply(phi, dilate(euler, 4, LAST), LAST)
    step = dilate(phi, 8, LAST)
    basis = [row]
    for _ in range(last_degree):
        basis.append(multiply(basis[-1] << 1, step, LAST))
    return basis


def evaluate(poly, basis):
    return reduce(xor, (basis[i] for i in indices(poly)), 0)


def solve(row, degree, basis):
    # Only degrees through the proposed bound are used as pivots.
    poly = 0
    for i in range(degree+1):
        if (row >> i) & 1:
            poly |= 1 << i
            row ^= basis[i]
    assert poly.bit_length() == degree+1 and row == 0
    return poly


def prime(n):
    return all(n % d for d in range(2, isqrt(n)+1))


def check_slopes():
    basis = basis_rows((128**2-16)//48)
    primes = sum(1 << j for j in range(LAST+1) if prime(7+24*j))
    selectors = [sum(1 << j for j in range(LAST+1) if (8+24*j) % (2*d) == d)
                 for d in (16, 64, 256)]
    prev = {}
    for p in (4, 8, 16, 32, 64, 128):
        degree = (p*p-16)//48
        rows = direct(p)
        polys = {r: solve(row, degree, basis) for r, row in rows.items()}
        assert reduce(xor, polys.values()) == 1 and rank(polys.values()) == p//4
        leading_errors = 0
        if prev:
            m = p//2
            for r, parent in prev.items():
                assert parent == polys[r] ^ polys[m-r]
            for r, row in rows.items():
                other = canonical(r*pow(1+m//2, -1, m), m)
                main = prev[other] << (m*m//16)
                assert (polys[r] ^ main).bit_length() <= degree
                leading_errors += (row ^ evaluate(main, basis)).bit_count()
        weights = [poly.bit_count() for poly in polys.values()]
        union = set(i for poly in polys.values() for i in indices(poly))
        ranks = []
        for mask in selectors:
            restricted = [row & mask for row in rows.values()]
            hits = [row & primes for row in restricted]
            assert sum(v.bit_count() for v in hits) == (mask & primes).bit_count()
            assert reduce(xor, hits) == mask & primes
            ranks.append((rank(restricted), sum(bool(v) for v in hits)))
        print("P", p, "degree", degree, "weights min/max/sum/union",
              (min(weights), max(weights), sum(weights), len(union)),
              "later bits", len(rows)*(LAST-degree), "leading errors", leading_errors,
              "ranks/pivots", ranks)
        if p <= 32:
            print("Polynomials", {r: list(indices(poly)) for r, poly in polys.items()})
        prev = polys


if __name__ == "__main__":
    check_traces()
    check_slopes()

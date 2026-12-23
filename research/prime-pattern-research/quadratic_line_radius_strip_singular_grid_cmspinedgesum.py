"""Congruence loops for the selected, addressed Farey weights."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def legendre5(n):
    return (0, 1, -1, -1, 1)[n % 5]


def signed(z, origin, stride):
    difference = (z-origin) % (2*stride)
    return (difference == 0) - (difference == stride)


def form(matrix, m):
    p, r, q, t = matrix
    return p*p-m*q*q, m*t*t-r*r, m*q*t-p*r


def block(matrix, k, modulus):
    p, r, q, t = matrix
    return tuple(x % modulus for x in (
        k*p+(k+1)*r, (k-1)*p+k*r, k*q+(k+1)*t, (k-1)*q+k*t))


def universal(k, j, origin, totals):
    m = 8 << (2*k)
    stride = 2 << j
    odd = 5*7*17
    modulus = 2*stride*odd
    r = odd*(-origin*pow(odd, -1, 2*stride) % (2*stride))
    initial = 1, r, 0, 1
    first = modulus//5
    first *= (1 if m % 5 == 2 else -1)*pow(first, -1, 5) % 5
    second = odd
    matrix = initial
    for i, parameter in enumerate((first, second, modulus-first, modulus-second)):
        d, e, z = form(matrix, m)
        assert gcd(d*e, 7*17) == 1
        address = signed(z, origin, stride)
        for mark in (address, address+signed(-z, origin, stride)):
            weight = mark*(legendre5(d)-legendre5(e))//2
            assert weight == (i == 0)
        p, r, q, t = matrix
        assert p % 2 and r % 2 and (p+r) % 2 == 0
        matrix = block(matrix, parameter, modulus)
    assert matrix == initial
    totals["closed words"] += 1


def ordinary(k, totals):
    m = 8 << (2*k)
    for absolute in range(1, isqrt(m)+1, 2):
        n = m-absolute**2
        for d in divisors(n):
            if d % 8 != 1:
                continue
            e = n//d
            selected = n % 5 in (2, 3)
            weight = (legendre5(d)-legendre5(e))//2
            assert weight == selected*chi(d)
            totals["ordinary"] += 1
            for s in (absolute, -absolute):
                e_new, d_new = 4*e+4*s-d, 4*d+4*s-e
                if min(e_new, d_new) <= 0:
                    continue
                a, b = 2*s-d, -2*s+e
                assert (a-b) % 8 == 4
                left = int(d*e_new % 5 in (2, 3))*chi(d)
                right = int(d_new*e % 5 in (2, 3))*chi(d_new)
                assert left+right == weight
                totals["paired"] += 1
                totals["signed mismatch"] += left-right != weight
    for j in range(2, k+2):
        for y in range(1 << (j-1)):
            universal(k, j, pow(5, y, 4 << j), totals)


def physical(p, j, multiple, extra, totals):
    stride = 2 << j
    period = 10*stride
    modulus = multiple*period
    determinant = 1 << ((p*p*modulus-1).bit_length()+extra)
    m = 2*determinant**2
    radius = isqrt(m)
    for root in range(p):
        if (m-root*root) % p:
            continue
        start = radius-(radius-root) % p
        assert start-p*(p+multiple)*period > -radius
        for y in range(1 << (j-1)):
            origin = pow(5, y, 2*stride)
            first = (start-origin)*pow(p, -1, stride) % stride
            selected = []
            for i in range(first, period, stride):
                z = start-p*i
                if (m-z*z) % 5 in (2, 3):
                    selected.append((i, signed(z, origin, stride)))
            assert len(selected) == 6 and sum(sign for _, sign in selected) == 0
            pulses = [0]*p
            for i, sign in selected:
                z = start-p*i
                e = (m-z*z)//p
                h = -e*pow(2*z*period, -1, p) % p
                assert pulses[h] == 0
                pulses[h] = sign
            assert sum(pulses) == 0
            extended = pulses+pulses
            hit = next((i for i in range(p) if sum(extended[i:i+multiple]) % 2), None)
            if multiple == p:
                assert hit is None
                totals["control"] += 1
                continue
            assert hit is not None
            ordinary_sum = coprime = primitive = 0
            for i in range(hit*period+first, hit*period+modulus, stride):
                z = start-p*i
                n = m-z*z
                if n % 5 not in (2, 3):
                    continue
                common = gcd(p, n//p)
                weight = signed(z, origin, stride)*chi(p)
                ordinary_sum += weight
                coprime += weight*(common == 1)
                primitive += weight*prod(1-chi(q) for q, _ in factors(common))
            assert ordinary_sum == 0 and coprime % 2 == primitive % 2 == 1
            totals["physical"] += 1


if __name__ == "__main__":
    for lo, hi in ((2, 5), (6, 9)):
        results = Counter()
        for height in range(lo, hi+1):
            ordinary(height, results)
        print(lo, hi, dict(results))
    for prime in (17, 41, 73):
        results = Counter()
        for level in (2, 3, 4):
            for size in (1, 2, 3, 5, prime):
                for lift in (0, 1):
                    physical(prime, level, size, lift, results)
        print(prime, dict(results))

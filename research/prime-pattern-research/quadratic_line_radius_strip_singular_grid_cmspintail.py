"""Small common-divisor counts, checked by signed roots and even spin words."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin


@cache
def factors(value):
    result = []
    p = 2
    while p*p <= value:
        if value % p == 0:
            e = 0
            while value % p == 0:
                value //= p
                e += 1
            result.append((p, e))
        p += 1 if p == 2 else 2
    if value > 1:
        result.append((value, 1))
    return result


def divisors(n):
    values = [1]
    for p, e in factors(n):
        values = [d*p**j for j in range(e+1) for d in values]
    return values


def check_weights():
    prefix = 0
    for n in range(1, 4097):
        ds = divisors(n)
        g = sum((0, 1, 0, -1, 0, -1, 0, 1)[d % 8] for d in ds)
        prefix += g
        assert g >= 0 and prefix <= n
        if all(p % 8 in (1, 7) for p, _ in factors(n)):
            assert g == len(ds)
        for base, power, cutoff, num, den in ((2, 20, 9, 1, 81), (4, 25, 8, 9, 16384)):
            weight = sum(base**len(factors(d)) for d in ds if d**power <= n**cutoff)
            assert weight*den >= len(ds)*num
    print("Short divisor inequalities and character prefixes", 8192, 4096)


def roots(k, stats):
    """Generate (q,z,n) by short progressions, then by the reduced norm."""
    bound = 8 << (2*k)
    radius = isqrt(bound-1)
    for q in range(3, isqrt(bound//7)+1, 2):
        if any(p % 8 not in (1, 7) for p, _ in factors(q)):
            continue
        if q*q > radius:
            for n in range(7, bound//(q*q)+1, 8):
                square = bound-q*q*n
                z = isqrt(square)
                if z*z == square:
                    yield q, z if z % 4 == 1 else -z, n
            continue
        mod = q*q
        line = [z for z in range(mod) if (z*z-bound) % mod == 0]
        assert len(line) == 2**len(factors(q))
        for residue in line:
            first = -radius+(residue+radius) % mod
            for z in range(first, radius+1, mod):
                if z % 4 == 1:
                    yield q, z, (bound-z*z)//mod
            wrong = -radius+(residue+radius) % q
            stats["unsquared false hits"] += sum(
                z % 4 == 1 and (bound-z*z) % mod != 0
                for z in range(wrong, radius+1, q)
            )


def check_height(k, stats):
    norms = set()
    direct = Counter()
    crt = Counter()
    bound = 8 << (2*k)
    for q, z, n in roots(k, stats):
        assert n % 8 == 7 and n not in norms
        norms.add(n)
        stats["reduced norms"] += 1
        assert z*z+n*q*q == bound and z % 4 == 1
        assert all(p % 8 in (1, 7) for p, _ in factors(n))
        for m in (2, 3):
            crt[q, m, z % (4 << m)] += 1
        for v in range(1, isqrt(n//5)+1, 2):
            square = (n-5*v*v)//2
            u = isqrt(square)
            if u*u == square:
                direct[q, z] += 1
        cap = prod(e+1 for p, e in factors(n) if pow(-10, (p-1)//2, p) == 1)
        assert direct[q, z] <= cap
    for (q, m, _), count in crt.items():
        width = (4 << m)*q*q
        assert count <= 2**len(factors(q))*(1+2*isqrt(bound-1)//width)
        stats["CRT bins"] += 1
    actual = Counter()
    sliced = Counter()
    for signs in product((1, -1), repeat=k):
        t, z, b = spin(signs, False)
        stats["words"] += 1
        for q in divisors(gcd(t, b))[1:]:
            actual[q, z] += 1
            stats["divisor occurrences"] += 1
            stats["composites"] += sum(e for _, e in factors(q)) > 1
            stats["squarefree composites"] += len(factors(q)) > 1 and all(
                e == 1 for _, e in factors(q)
            )
            for s in (1, 2, 3):
                for m in (2, 3):
                    sliced[q, z, signs[-s:], m, z % (4 << m)] += 1
    assert actual == direct
    for (q, z, suffix, m, residue), count in sliced.items():
        assert count <= direct[q, z] and z % (4 << m) == residue
        stats["nonempty suffix bins"] += 1
    assert sum(sliced.values()) == 6*sum(direct.values())


def production():
    k = 166490646
    h = 2*k+3
    assert 6932*h < 10000*(1 << 28)-10000
    assert 6932*(h+1) < 20000*((1 << 27)-1)
    assert 6932*(5*k+32) < 160000*((1 << 26)-1)
    assert 7*(29*32768*16+h) < 16*k
    for m, numerator, denominator, cost in ((k//16, 9, 10, 41), (k//3-300, 16, 25, 74)):
        assert 3*m+7+128 <= k
        assert 2*denominator*(49*k-50*m-50) >= 50*h*numerator
        assert (5*k+32)*3+16*k+48 <= 48*(k-m)
        assert 128+58+m-k//3 < -65
        print("Maximum m, 64-bit cutoff exponent at suffix 128", m, 128+cost+65)
    assert k//100-32-2-26*512-129 > 1000002
    assert k//42-2-129 > 1000002


if __name__ == "__main__":
    production()
    check_weights()
    for first, last in ((3, 8), (9, 12)):
        totals = Counter()
        for height in range(first, last+1):
            check_height(height, totals)
        print("Heights", first, last, dict(totals))

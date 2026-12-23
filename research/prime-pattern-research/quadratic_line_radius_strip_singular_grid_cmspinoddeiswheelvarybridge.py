"""Exact small controls for square shifts, folded arcs and coefficient support."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import positive_pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryorbit import weights
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import centers, ordinary, shifts
from structure import primes_through


@cache
def factors(n):
    out = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            n //= p
            out[p] = out.get(p, 0)+1
        p += 1
    if n > 1:
        out[n] = 1
    return out


def local():
    checks = 0
    for q in range(1, 49):
        primes = factors(q)
        mu = 0 if any(e > 1 for e in primes.values()) else (-1)**len(primes)
        phi = sum(gcd(r, q) == 1 for r in range(q))
        for n in range(7, 200, 24):
            for j in (1, 2, 16):
                b = 24*j*j
                # Each exact Ramanujan sum counts primitive roots by inclusion-exclusion.
                total = 0
                for r in range(q):
                    value = b*(2*r+1)**2-n
                    total += sum(d*(-1)**len(factors(q//d)) for d in range(1, q+1)
                                 if q % d == value % d == 0
                                 and all(e == 1 for e in factors(q//d).values()))
                observed = Fraction(mu*total, phi*q)
                expected = Fraction(int(mu != 0))
                for p in primes:
                    symbol = pow(b*n, (p-1)//2, p)
                    if symbol == p-1:
                        symbol = -1
                    expected *= Fraction(1 if p <= 3 else -symbol, p-1)
                assert observed == expected
                checks += 1
    print("Local factors", checks)


def projection():
    stats = Counter()
    for d in range(1, 7):
        for power in range(7):
            low = 1 << power
            for j in range(min(d, power)+1):
                points = Counter()
                for q in range(low, 2*low):
                    if q & -q != 1 << j:
                        continue
                    for a in range(q):
                        if gcd(a, q) == 1:
                            points[Fraction((a << d) % q, q)] += 1
                ordered = sorted(points)
                if not ordered:
                    continue
                assert max(points.values()) <= 1 << j
                stats["merged"] += sum(points.values())-len(points)
                for left, right in zip(ordered, ordered[1:]+[ordered[0]+1]):
                    assert (right-left)*4*low*low >= 1 << (2*j)
                    stats["gaps"] += 1
    print("Projection", dict(stats))


def fourier():
    length, modulus = 512, 12289
    root = pow(11, (modulus-1)//length, modulus)
    assert pow(root, length//2, modulus) == modulus-1
    table = [pow(root, i, modulus) for i in range(length)]
    primes = primes_through(223)
    squares = [24*s*s for s in (1, 3)]
    assert max(primes)+max(squares) < length

    def transform(values, i):
        return sum(table[i*t % length] for t in values) % modulus

    spectrum = [transform(primes, i)*transform(squares, i) % modulus for i in range(length)]
    truth = Counter(p+s for p in primes for s in squares)
    for n in range(length):
        value = sum(a*table[-i*n % length] for i, a in enumerate(spectrum))
        assert value*pow(length, -1, modulus) % modulus == truth[n]
    print("Fourier", length, "addresses", len(truth), "representations", sum(truth.values()))


def scales(j):
    mask, _ = weights(j)
    return [24*t+1 for t in range(mask.bit_length()) if mask & (1 << t)]


def square_classes():
    stats = Counter()
    for j in (1, 2, 4):
        for n in (*range(7, 800, 24), 7, 7, 343):
            word = set()
            for center in centers(n, scales(j), stats):
                word ^= shifts(center, j)
            direct = len(positive_pairs(n, 1, 6)) % 2
            corrected = blind = 0
            for value in word:
                b = 1
                for p, e in factors(value).items():
                    if e % 2:
                        b *= p
                v = isqrt(value//b)
                assert b*v*v == value
                bit = b > 1 and prime(b)
                true_bit = bit and factors(v).get(b, 0) % 2 == 0
                assert true_bit == ordinary(value)
                blind ^= bit
                corrected ^= true_bit
                stats["addresses"] += 1
                stats["changed"] += bit != true_bit
            assert corrected == direct
            stats["words"] += 1
            stats["wrong words"] += blind != direct
    assert stats["wrong words"]
    print("Square classes", dict(stats))


def endpoint():
    stats = Counter()
    for j in (1, 2, 4, 8, 16):
        for k in range(1, 13):
            norms = (7+24*1000, 7+24*10000, 7+24*(1000000+k))
            all_centers = [c for n in norms for c in centers(n, scales(j), stats)]
            top = max(all_centers)
            assert top == (8*j*j+17)*max(norms)
            width = 2
            start = (isqrt(top//(24*j*j))//width-2)*width
            for s in range(start+1, start+width, 2):
                shift = 24*(j*s)**2
                active = [c-shift for c in all_centers if c > shift]
                assert active == [top-shift], (j, k, active)
                stats["positions"] += 1
                stats["ones"] += ordinary(active[0])
                stats["prime"] += prime(active[0])
    assert stats["prime"] > 0
    print("Endpoint", dict(stats))


if __name__ == "__main__":
    local()
    projection()
    fourier()
    square_classes()
    endpoint()

"""Primitive reduced forms from a short list of splitting primes."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, log2, prod

from structure import primes_through
from quadratic_line_radius_strip_singular_grid_wholeblock import H


def local(p):
    center = pow(2, H, p)
    squares = {x*x % p for x in range(1, p)}
    values = Counter((x*x-center) % p for x in range(p))
    hits = sum(values[r] for r in squares)
    zeros = 2 if p % 8 in (1, 7) else 0
    assert values[0] == zeros
    assert 2*hits == p-1-zeros
    return hits, zeros


def production(primes):
    assert len(primes) == 216 and max(primes) < 2**11
    distribution = [1]
    lower = Fraction(0)
    errors = 0
    for p in primes:
        hits, zeros = local(p)
        errors += int(zeros != 0)
        lower += Fraction(hits, p)-Fraction(hits, 65536)
        new = [0]*(len(distribution)+1)
        for k, count in enumerate(distribution):
            new[k] += count*(p-hits)
            new[k+1] += count*hits
        distribution = new
    period = prod(primes)
    assert sum(distribution) == period
    miss = Fraction(sum(distribution[:28]), period)+Fraction(period, 1 << 2040)
    assert 30*(1 << 26)*miss < Fraction(1, 1 << 68)
    assert lower > 100
    print("Primes, last, CRT bits, zero-admission errors", len(primes), primes[-1],
          period.bit_length(), errors)
    print("Minimum average, failure single, all", float(lower), float(miss),
          float(30*(1 << 26)*miss))
    # The binary threshold bound uses 10^1000 > 2^3321 and floor division.
    assert 10**1000 > 2**3321
    for size, bits in ((28, 19), (100, 17)):
        leading_bits = 11*size*(1 << bits)
        assert 2*leading_bits+2 < (99_999_999//1000)*3321
        count = ((1 << (bits+1))+1)**size
        print("Splits, maximum log2 A, log2 forms", size, leading_bits, log2(count))


def primitive(label):
    result = set()
    for a in range(1, isqrt(label//3)+1):
        for b in range(-a, a+1):
            c, rest = divmod(b*b+label, 4*a)
            if rest or c < a or gcd(a, b, c) != 1:
                continue
            if b < 0 and (abs(b) == a or a == c):
                continue
            result.add((a, b, c))
    return result


def forms(n, primes):
    counts = Counter()
    center = 1 << (n+2)
    limit = isqrt(center)
    for x in range(1-4*((limit+1)//4), limit+1, 4):
        label = center-x*x
        full = primitive(label)
        max_a = isqrt(label//4)
        leading = {1: 1}
        for p in primes:
            if p > max_a:
                break
            if pow(-label, (p-1)//2, p) != 1:
                continue
            for first, count in list(leading.items()):
                a = first*p
                while a <= max_a:
                    assert a not in leading
                    leading[a] = 2*count
                    counts["powers"] += a % (p*p) == 0
                    a *= p
        built = set()
        for a, expected in leading.items():
            roots = [b for b in range(2*a) if (b*b+label) % (4*a) == 0]
            assert len(roots) == expected
            for residue in roots:
                b = residue if residue <= a else residue-2*a
                c = (b*b+label)//(4*a)
                assert c > a and gcd(a, b, c) == 1
                built.add((a, b, c))
        assert len(built) == sum(leading.values()) and built <= full
        assert (1, 1, (label+1)//4) in built and (1, -1, (label+1)//4) not in full
        counts["labels"] += 1
        counts["forms"] += len(built)
        counts["primitive"] += len(full)
        counts["unit sign errors"] += 1
    print(n, dict(counts))
    return counts


if __name__ == "__main__":
    primes = [p for p in primes_through(1400) if p >= 5][:216]
    production(primes)
    totals = sum((forms(n, primes) for n in (9, 11, 13)), Counter())
    assert totals["powers"] > 0
    print("Totals", dict(totals))

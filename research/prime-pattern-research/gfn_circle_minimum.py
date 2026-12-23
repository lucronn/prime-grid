"""Check cancellation at the first nonzero abscissa bin of X²+1."""

from collections import Counter
from math import isqrt, prod

from flint import fmpz


def depth(n):
    assert n
    return (n & -n).bit_length()-1


def gaussian_prime(p, x):
    """Return the odd-real associate dividing 1-iX, by small enumeration."""
    for d in range(2, isqrt(p)+1, 2):
        g = isqrt(p-d*d)
        if g*g+d*d == p:
            if (g-x*d) % p:
                d = -d
            assert (g-x*d) % p == 0 and (d+x*g) % p == 0
            return g, d
    raise AssertionError("expected a split prime")


def odd_squares(x, j):
    n = x*x+1
    parity = 0
    for s in range(1, (x >> j)+1, 2):
        t = n-(s << j)**2
        parity ^= isqrt(t)**2 == t
    return parity


def ambiguous(x, factors, counts):
    n = x*x+1
    (q, e), = [(p, e) for p, e in factors if e % 2]
    assert e % 4 == 1
    y = isqrt(n//q)
    assert y > 1 and q*y*y == n
    g, d = gaussian_prime(q, x)
    v, h = depth(d), depth(x)
    bins = Counter()
    tags = Counter()
    hits = 0
    for a in range(2, x, 2):
        b = isqrt(n-a*a)
        if b*b == n-a*a:
            bins[depth(a)] ^= 1
            tags[tuple(sorted((depth(x-a), depth(x+a))))] ^= 1
            hits += 1
    assert hits+1 == prod(e+1 for _, e in factors)//2
    counts["positions"] += x//2-1
    counts["at least 3 primes"] += len(factors) >= 3
    plain, first = any(bins.values()), any(tags.values())
    counts["abscissa misses"] += not plain
    counts["displacement misses"] += not first
    counts["v<h"] += v < h
    counts["v=h"] += v == h
    counts["v>h"] += v > h
    assert v == h or (plain and first)
    bins[h] ^= 1
    assert min(j for j, bit in bins.items() if bit) == v
    if v == h:
        b = g*y
        modulus = 1 << (2*h+2)
        assert 1 < b < x and b % modulus in (1, modulus-1)
        assert x > modulus-1
    for j in range(1, min(6, h)):
        assert odd_squares(x, j) == bins[j]
        counts["odd-square checks"] += 1


def census(xs):
    counts = Counter()
    for x in xs:
        n = fmpz(x*x+1)
        counts["rows"] += 1
        if n.is_prime():
            counts["primes"] += 1
            continue
        factors = [(int(p), e) for p, e in n.factor()]
        if prod(e+1 for _, e in factors) % 4 == 2:
            counts["ordinary misses"] += 1
            ambiguous(x, factors, counts)
    print("Ordinary count controls", dict(counts))


def angle(g, d, j):
    """Lift the exponent of 1+4i representing g+di modulo 2^(j+1)."""
    index = 0
    real, imag = 1, -4
    for level in range(3, j+2):
        if d % (1 << level):
            g, d = g*real-d*imag, d*real+g*imag
            index += 1 << (level-3)
        assert d % (1 << level) == 0
        real, imag = real*real-imag*imag, 2*real*imag
    return index


def cyclic(xs):
    counts = Counter()
    for x in xs:
        factors = [(gaussian_prime(int(p), x), e) for p, e in fmpz(x*x+1).factor()]
        assert all(d % 4 == 0 for (_, d), _ in factors)
        for j in range(1, min(6, depth(x))):
            observed = odd_squares(x, j)
            if j <= 2:
                assert observed == 0
                counts["elementary zeros"] += 1
                continue
            period = 1 << (j-1)
            parity = [1]+[0]*(period-1)
            weight = total = 0
            for (g, d), e in factors:
                index = angle(g, d, j)
                total += index*e
                weight += (1 << (depth(d)-2))*((1 << depth(e+1))-1)
                updated = [0]*period
                for k in range(e+1):
                    for r, bit in enumerate(parity):
                        updated[(r+k*index) % period] ^= bit
                parity = updated
            assert total % period == 0
            assert parity[period//4] == observed
            counts["cyclic coefficients"] += 1
            counts["occupied"] += observed
            if weight >= period:
                assert not any(parity)
                counts["forced zeros"] += 1
    print("Fourth-power low bins", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    fourth = [b*b for b in range(162, 301, 2)
              if all((b**4+1) % d for d in range(2, 33))]
    census(range(4098, 12289, 2))
    census(fourth)
    cyclic(fourth)

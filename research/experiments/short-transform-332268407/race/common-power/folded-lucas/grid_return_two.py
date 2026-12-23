"""Tiny controls for the two-position exponent and an exact quartic subfamily."""

from collections import Counter
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz

def blocks(k):
    """Strip primes dividing k from the values of the cyclotomic polynomials."""
    full = {}
    values = []
    for e in range(1, k+1):
        if k % e:
            continue
        previous = prod(value for j, value in full.items() if e % j == 0)
        value, remainder = divmod((1 << e) - 1, previous)
        assert remainder == 0
        full[e] = value
        while (common := gcd(k, value)) > 1:
            value //= common
        if value > 1:
            assert gcd(value, prod(values)) == 1
            values.append(value)
    assert ((1 << k) - 1) % prod(values) == 0
    return values


def supply():
    factors = blocks(2520)
    assert len(factors) == 43
    # Pack polynomial coefficients in base 2^(r+1). At most 2^r subsets exist.
    width = len(factors) + 1
    positive, negative = 1, 0
    scale = 64
    for value in factors:
        weight = (value**scale).bit_length() - 1
        same, other = positive, negative
        if value % 3 == 2:
            same, other = other, same
        positive += same << (width * weight)
        negative += other << (width * weight)
    lower = scale * 1252
    window = positive >> (width * lower)
    mask = (1 << width) - 1
    count = 0
    for _ in range(scale - len(factors) + 1):
        count += window & mask
        window >>= width
    assert count == 1_323_582_342
    print("Coprime blocks", len(factors), "certified 1253-bit products", count)


def base_two(n, k, m, levels):
    """Start at a single bit, then use one modular halving and only squares."""
    skip = min(k, (n.bit_length() - 1).bit_length() - 1)
    value = 1 << (1 << skip)
    for _ in range(k - skip):
        value = value * value % n
    if value % 2:
        value += n
    value //= 2
    for _ in range(m - levels - 1):
        value = value * value % n
    if value == 1:
        return "fallback"
    for depth in range(levels, 0, -1):
        if value == n - 1:
            return depth
        if depth > 1:
            value = value * value % n
    return "composite"


def controls():
    factors = [3, 3, 5, 5, 7, 11, 13, 31, 41, 61, 151, 331, 1321]
    assert prod(factors) == (1 << 60) - 1
    products = {1}
    for q in factors:
        products |= {q * d for d in products}
    labels = sorted(d for d in products if d % 3 == 1 and d < 1 << 28)
    counts = Counter()
    for m in range(44, 68, 2):
        for d in labels:
            n = (d << m) + 1
            assert n < ((1 << (m - 8)) + 1)**2
            result = base_two(n, 60, m, 8)
            if result == "fallback":
                accepted = pow(3, (n - 1)//2, n) == n - 1
                result = "fallback prime" if accepted else "fallback composite"
                if accepted:
                    print("Example needing fallback", m, d, n)
            else:
                accepted = result != "composite"
            assert accepted == bool(fmpz(n).is_prime())
            assert (result == 1) == (pow(2, (n-1)//4, n) == n-1)
            counts[result] += 1
    print("Tested", sum(counts.values()), "outcomes", dict(counts))


def quartic_controls():
    for h in (10, 20, 30, 40, 50, 510):
        t = 1 << h
        sign = (-1)**(h//10)
        assert (t - sign) % 25 == 0
        a = (15 - 6*t*t + 16*sign*t)//25
        b = (12*t - 20*sign + 8*sign*t*t)//25
        d = (t*t-1)//25
        m = 2*h+2
        n = (d << m) + 1
        assert a*a + b*b == n and b % 8 == 4
        test = base_two(n, 2*h, m, 1) == 1
        assert test == (pow(2, (n-1)//4, n) == n-1)
        assert test == (h == 510)
        if h < 510:
            assert not fmpz(n).is_prime()
        if test:
            print("Quartic certificate", h, "bits", n.bit_length())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    supply()
    controls()
    quartic_controls()
    print("Replay CPU seconds", round(process_time() - start, 3))

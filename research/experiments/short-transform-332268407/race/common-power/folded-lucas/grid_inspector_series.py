"""Offline marked parity by return series and sparse samples."""

from math import gcd, prod
from time import process_time

import gmpy2 as g
from flint import ctx, fmpz

from grid_inspector_union import ARCHIVE, VARIABLE, P, pooled


def target():
    d0 = 4096 * prod(2 ** g.mpz(s) - 1 for s in ARCHIVE if s != P) ** 4
    d = d0 * prod(VARIABLE) ** 4
    assert (d << 27).bit_length() < P
    assert d0.bit_length() == 1833088
    assert d.bit_length() == 2077188
    assert all(q > 2**2220 for q in VARIABLE)
    assert all(s > 2220 for s in ARCHIVE if s != P)
    print("Fixed stride bits", d0.bit_length(), "D bits", d.bit_length())


def first_return(a, n):
    if gcd(a, n) != 1:
        return 0
    x = 1
    for length in range(1, n):
        x = x * a % n
        if x == 1:
            return length
    raise AssertionError("Missing first return")


def pole_weight(length, p, d):
    if length == 0:
        return 0
    j = 0
    while length % p == 0:
        length //= p
        j += 1
    if j < 2:
        return 0
    assert j <= 4 and d % length == 0
    # The coefficient of x^P^j in 1 - (1+x)^period equals -length.
    return d * pow(length, -1, p) % p


def samples(a, n, p, d):
    return [
        int(pow(a, p**4 * t, n) == 1) - int(pow(a, p * t, n) == 1)
        for t in range(1, d + 1)
    ]


def literal():
    p, d = 31, 6
    ns = [1 + k * p**4 for k in (2, 6)]
    assert [bool(fmpz(n).is_prime()) for n in ns] == [False, True]
    rows = []
    for power in (1, p, p**2, p**3, p**4):
        terms = [0] * d
        weights = 0
        lengths = []
        for n in ns:
            a = pow(7, power, n)
            length = first_return(a, n)
            lengths.append(length)
            # Compare an explicit orbit with the Cartier sample powers.
            values = samples(a, n, p, d)
            assert values == [
                int((p**4 * t) % length == 0) - int((p * t) % length == 0)
                for t in range(1, d + 1)
            ]
            terms = [u + v for u, v in zip(terms, values, strict=True)]
            weights += pole_weight(length, p, d)
        assert terms[-1] == int(power < p**3)
        assert weights == sum(terms)
        assert weights % 2 == terms[-1]
        rows.append((power, lengths, weights))
    print("Literal", rows)


def quartic():
    p = 2**127 - 1
    assert fmpz(p).is_prime()
    totals = []
    for triple in ((51, 69, 45), (21, 5, 1949)):
        factors = [1 + (17 * a << (8 + 2 * i)) for i, a in enumerate(triple)]
        assert all(fmpz(q).is_prime() for q in factors)
        u = p * prod(factors)
        d = 4096 * (u // p) ** 4
        labels = [
            1 + (8 * p * prod(q for i, q in enumerate(factors) if mask >> i & 1)) ** 4
            for mask in range(8)
        ]
        assert all((n - 1) // p**4 + 1 < p**2 for n in labels)
        modulus = prod(labels)
        prime_label = next(n for n in labels if fmpz(n).is_prime())
        for w in (0, 1, 2, prime_label):
            a = 3 * w * w
            _, selected = pooled(labels, u, p, a, modulus)
            hits = [
                n for n in labels if pow(a, p**4 * d, n) == 1 and pow(a, p * d, n) != 1
            ]
            assert prod(hits) == selected
            assert ((selected >> 12) & 1) == len(hits) % 2
            totals.append(len(hits))
    print("Quartic hits", totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.threads = 1
    target()
    start = process_time()
    literal()
    print("Literal seconds", round(process_time() - start, 4))
    quartic()

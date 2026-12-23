"""Check which short products could reuse a Mersenne power calculation."""
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_census import extended_labels, range_data
from grid_census_orbit import period

MINIMUM = 332_192_807


def census():
    labels, bits, extra, _ = range_data()
    labels, _ = extended_labels(labels, bits, extra)
    assert len(labels) == 2_329_806 and labels[0] >= MINIMUM and labels[-1] < 10**9
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    start = process_time()
    exceptions = []
    for i, p in enumerate(map(int, labels)):
        value = pow(2, p-1, p*p)
        assert value % p == 1
        if value == 1:
            exceptions.append(p)
        if i % 10007 == 0:
            assert value == pow(fmpz(2), p-1, fmpz(p*p))
    print("Exponents, Wieferich exceptions, CPU seconds", len(labels), exceptions, process_time()-start)
    assert not exceptions
    assert (2**31+1)//3 == 715827883 and 715827883 not in labels
    assert period(715827883) == 31

    # The first ten primes already multiply to more than 10^9.
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    assert prod(primes)*29 > 10**9
    assert 400*prod(p-1 for p in primes) > 65*prod(primes)
    assert min(int(fmpz(n).euler_phi()) for n in range(330, 400)) == 80
    assert 2**(65-2) > 10**18


def threshold(m, n, k=0):
    # Two ways to bound the largest augmented minor, with p^k on the right.
    assert m >= n >= 0 and k >= 0
    gap = max(m, n+30*k)+1
    direct = (m+n+2)*gap*isqrt(2*m**m*n**n)
    if k:
        return direct
    if n == 0:
        return 2*(2**m-1)
    compressed = (n+1)*4*(2**m-1)*isqrt((4*n)**n)
    return min(direct, compressed)


def limits():
    for n in range(8):
        m = max(m for m in range(n, 30) if threshold(m, n) < MINIMUM)
        print("Minimum side, maximum opposite length, bound, next",
              n, m, threshold(m, n), threshold(m+1, n))
    assert all(threshold(m, n) < MINIMUM for n in range(8) for m in range(n, 15-n))
    assert threshold(6, 6, 11) < MINIMUM
    assert threshold(7, 7, 1) >= MINIMUM
    assert (1 << 27)+(1 << 24) < MINIMUM//2
    assert 8193**2+8192+(1 << 26) < MINIMUM//2
    print("Six factors per side, p^11, bound", threshold(6, 6, 11))


def canonical(x, p):
    # Multiplication by 2 rotates the p-digit word. A sign complements all bits.
    mask = (1 << p)-1
    x %= mask
    assert x
    return min(min(v, mask-v) for i in range(p)
               for v in [((x << i) & mask) | (x >> (p-i))])


def shifted_products(p, length):
    for factors in combinations_with_replacement(range(1, (p+1)//2), length):
        value = prod((1 << i)+1 for i in factors)
        yield value, factors


def normalized(factors):
    # Replace each 9 by two 3s before comparing the multisets.
    return sorted(i for d in factors for i in ((1, 1) if d == 3 else (d,)))


def small_controls():
    total = 0
    first_exception = None
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83):
        records = {}
        for length in range(4):
            for value, factors in shifted_products(p, length):
                key = canonical(value, p)
                if key in records:
                    previous, old = records[key]
                    if value != previous and first_exception is None:
                        first_exception = p, old, factors
                    if p > threshold(length, len(old)):
                        assert value == previous
                        assert normalized(factors) == normalized(old)
                else:
                    records[key] = value, factors
                total += 1
    print("Small products, first additional modular relation", total, first_exception)
    assert first_exception is not None
    # p=11 has an extra relation by completing the doubling orbit.
    assert prod(1+(1 << d) for d in (1, 2, 3, 4, 5)) % 2047 in {
        (sign << i) % 2047 for sign in (1, -1) for i in range(11)}
    # At a larger exponent check every signed rotation collision with two terms per side.
    p = 263
    assert threshold(2, 2) < p
    words = {}
    hits = 0
    for n in range(3):
        for value, factors in shifted_products(p, n):
            key = canonical(value, p)
            if key in words:
                previous, old = words[key]
                assert previous == value and normalized(factors) == normalized(old)
                hits += 1
            words[key] = value, factors
    assert hits == 1
    print("Two terms per side at 263, distinct signed rotations, repeats", len(words), hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    limits()
    census()
    small_controls()

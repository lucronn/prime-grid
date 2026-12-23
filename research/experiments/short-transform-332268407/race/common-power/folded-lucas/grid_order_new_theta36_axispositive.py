"""Check an exact positive series against the three norms and 50-bit weighted reads."""
from collections import Counter
from functools import reduce
from math import gcd, isqrt, prod
from operator import xor
from random import Random
from statistics import median
from time import process_time_ns

import numpy as np
from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_order_new_theta36_axisfive import BITS, MAXIMUM, WIDTH, address_word, unranker
from grid_order_new_theta36_axisparity import decode, packed, series, tag
from grid_strip_holdout import small_primes


def positive(first, last, wheel=2):
    """Entry i represents (first | 1) + 2*i. Read only labels coprime to the wheel."""
    first |= 1
    marks = np.zeros((last-first)//2+1, dtype=np.uint8)
    for u in range(1, isqrt(last)+1, 2):
        if gcd(u, wheel) != 1:
            continue
        start = (u*u-first)//2
        if u % 4 == 1:
            start += u
        if start < 0:
            start %= u
        marks[start::u] ^= 1
    return marks


def exhaustive():
    last = (1 << 18)-1
    marks = positive(1, last)
    _, exact = series(1, last)
    raw = exact.to_bytes((exact.bit_length()+7)//8, "little")
    norm = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little")
    assert np.array_equal(marks, norm[1:last+1:2])
    expected = np.zeros_like(marks)
    primes = 0
    for p in range(3, last+1, 2):
        if not fmpz(p).is_prime():
            continue
        primes += 1
        for m in range(1, isqrt(last//p)+1, 2):
            rest = m
            while rest % (p*p) == 0:
                rest //= p*p
            if rest % p:
                expected[(p*m*m)//2] = 1
    squares = np.arange(1, isqrt(last)+1, 2)**2//2
    nonsquares = marks.copy()
    nonsquares[squares] = 0
    assert np.array_equal(nonsquares, expected)
    wheel = prod(small_primes(37))
    units = np.gcd(np.arange(1, last+1, 2), wheel) == 1
    assert np.array_equal(positive(1, last, wheel)[units], marks[units])
    print("Odd labels, squares, marked squares, primes, extra nonsquares, wheel labels",
          len(marks), len(squares), marks[squares].sum(), primes,
          int(expected.sum())-primes, units.sum())


def pole_check():
    """Compare direct fraction reduction over F2 with the order-by-order pole count."""
    x = fmpz_mod_poly_ctx(2).gen()
    phi = {d: sum(gcd(i, d) == 1 for i in range(1, d+1)) for d in range(1, 96, 2)}
    count = 0
    for wheel in (2, 6, 30, 210, prod(small_primes(37))):
        top, bottom = 0*x, x**0
        rows = []
        for u in range(1, 96, 2):
            if gcd(u, wheel) == 1:
                rows.append(u)
                exponent = u*u//2 + (u if u % 4 == 1 else 0)
                step = 1+x**u
                top, bottom = top*step + bottom*x**exponent, bottom*step
            reduced = bottom // top.gcd(bottom)
            degree = sum(phi[d] for d in rows if sum(v % d == 0 for v in rows) % 2)
            assert reduced.degree() == degree
            count += 1
    print("Exact denominator comparisons", count)


def weighted():
    rng = Random(1_630_233)
    q, size = 67, 30
    d = ((1 << 16)+q-1)//q
    slots = (1, 2, 3, 1 << 24, (1 << 24)+1, MAXIMUM-1, MAXIMUM)
    tags = [tag(j, BITS) for j in slots]
    counts = Counter()
    samples = []
    for _ in range(256):
        stride = q*rng.randint(1, d >> 7)
        first = 1+q*(d+rng.randrange(d))
        while gcd(first, stride, size) != 1:
            first = 1+q*(d+rng.randrange(d))
        last = first+(size-1)*stride
        _, address = unranker(first, stride, (2, 3, 5))
        seed = [rng.getrandbits(WIDTH) for _ in range(2*BITS+1)]
        labels = [first+stride*address(address_word(seed, w)) for w in tags]
        samples.append((first, last, labels))
        flags = positive(first, last, size)
        common, exact = series(first, last)
        hit = [j for j, n in zip(slots, labels) if flags[(n-first)//2]]
        word = reduce(xor, (w for w, n in zip(tags, labels) if (exact >> n) & 1), 0)
        assert hit == [j for j, n in zip(slots, labels) if (exact >> n) & 1]
        assert word == reduce(xor, (tag(j, BITS) for j in hit), 0)
        prime = [j for j, n in zip(slots, labels) if fmpz(n).is_prime()]
        assert set(prime) <= set(hit)
        if len(hit) <= 2:
            assert decode(word, MAXIMUM, BITS) == hit
            counts["within capacity"] += 1
        counts["slots"] += len(labels)
        counts["repeats"] += len(labels)-len(set(labels))
        counts["common differences"] += sum(((common ^ exact) >> n) & 1 for n in labels)
        counts["prime slots"] += len(prime)
        counts["extra marks"] += len(hit)-len(prime)
    print("50-bit samples", dict(counts))

    def exact_read(first, last, labels):
        flags = positive(first, last, size)
        return reduce(xor, (w for w, n in zip(tags, labels) if flags[(n-first)//2]), 0)

    def common_read(first, last, labels):
        parts = packed(first, last)
        return reduce(xor, (w for w, n in zip(tags, labels) if parts[n % 8] >> (n//8) & 1), 0)

    def prime_read(first, last, labels):
        return reduce(xor, (w for w, n in zip(tags, labels) if fmpz(n).is_prime()), 0)

    timings = {fn: [] for fn in (exact_read, common_read, prime_read)}
    for _ in range(7):
        for fn in rng.sample(list(timings), len(timings)):
            start = process_time_ns()
            for sample in samples:
                fn(*sample)
            timings[fn].append((process_time_ns()-start)/1e6)
    print("Median CPU ms on all samples", {fn.__name__: round(median(t), 3)
                                            for fn, t in timings.items()})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    exhaustive()
    pole_check()
    weighted()

"""Compare exact Mersenne decisions via triangular numbers, norms, and 2-adic digits."""

from math import gcd, isqrt
from time import process_time

from flint import fmpz
import numpy as np


def triangle(a):
    return a*(a+1)//2


def limit(h):
    return isqrt(2 << (2*h)) - (1 << h)


def direct(h):
    """Enumerate only the fundamental domain 0 < 2a+1 < 2b."""
    base = 1 << h
    pairs = set()
    for c in range(limit(h)+1):
        target = 1+8*c*(c+2*base)
        x = isqrt(target)
        if x*x == target:
            assert x % 2 and x//2 < base+c
            pairs.add((x//2, c))
    return pairs


def even_branch(c, bits):
    """Lift g(g+1)=2c^2 one bit at a time, always choosing even g."""
    g = np.zeros_like(c)
    rhs = 2*c*c
    for j in range(1, bits):
        g += (rhs-g*(g+1)) & (1 << j)
    assert np.all(((g*(g+1)-rhs) & ((1 << bits)-1)) == 0)
    return g


def shared(max_h):
    """Use the same 2-adic root array at every exponent."""
    assert 1 <= max_h <= 29
    offsets = np.arange(limit(max_h)+1, dtype=np.uint64)
    roots = even_branch(offsets, max_h+2)
    answer = {}
    for h in range(1, max_h+1):
        b0 = 1 << h
        end = limit(h)+1
        c = offsets[:end]
        r = roots[:end] & (4*b0-1)
        a = np.minimum(r, 4*b0-1-r)
        mask = (a < b0+c) & (a*(a+1) == 2*c*(c+2*b0))
        answer[h] = set(zip(map(int, a[mask]), map(int, c[mask])))
    return answer


def one_per_interval(max_h):
    """Recover possible heights without iterating over them inside a height interval."""
    assert 1 <= max_h <= 20
    offsets = np.arange(limit(max_h)+1, dtype=np.uint64)
    roots = even_branch(offsets, 2*max_h+2)
    answer = {h: {(0, 0)} for h in range(1, max_h+1)}
    probes = 0
    for c in range(1, len(offsets)):
        v = (c & -c).bit_length()-1
        j = c.bit_length()
        low = max(j+1, 2*v+1)
        while low <= max_h:
            high = min(max_h, 2*(low+v)-j-1)
            assert high >= low
            mask = (1 << (low+v+2))-1
            r = int(roots[c]) & mask
            a = min(r, mask-r)
            gap = triangle(a)-c*c
            probes += 1
            if gap > 0:
                h = gap.bit_length()-j-1
                if low <= h <= high and gap == c << (h+1) and a < (1 << h)+c:
                    assert c <= limit(h)
                    answer[h].add((a, c))
            low = high+1
    return answer, probes


def lucas(p):
    if not fmpz(p).is_prime():
        return False
    n = (1 << p)-1
    value = 4
    for _ in range(p-2):
        value = (value*value-2) % n
    return value == 0


def decision_checks(max_h):
    began = process_time()
    direct_sets = {h: direct(h) for h in range(1, max_h+1)}
    enumerated = process_time()
    result = shared(max_h)
    lifted = process_time()
    skipped, probes = one_per_interval(max_h)
    ended = process_time()
    assert skipped == result == direct_sets
    all_count = primitive_count = primes = repeats = 0
    for h, pairs in result.items():
        p = 2*h+3
        m = fmpz((1 << p)-1)
        primitive = sum(gcd(2*a+1, (1 << h)+c) == 1 for a, c in pairs)
        assert 2*len(pairs) == m.divisor_sigma(0)
        assert 2*primitive == 1 << len(m.factor())
        assert (len(pairs) == 1) == (primitive % 2 == 1) == lucas(p) == bool(m.is_prime())
        all_count += len(pairs)
        primitive_count += primitive
        primes += len(pairs) == 1
        repeats += primitive != len(pairs)
    print("heights, pairs, primitive, primes, repeated-factor inputs",
          max_h, all_count, primitive_count, primes, repeats)
    print("separate, shared-root, interval probes on positive c",
          sum(limit(h) for h in result), limit(max_h), probes)
    print("CPU seconds direct, shared, interval",
          round(enumerated-began, 5), round(lifted-enumerated, 5), round(ended-lifted, 5))
    print("p=11 representations (a,c)", sorted(result[4]))
    # The weaker root modulus B^2 admits a false positive on the prime 127.
    assert (1*2-2*(1+8)) % 16 == 0 and 5**2-triangle(1) != 16


def rank_and_states():
    for h in range(3, 17):
        base = 1 << h
        squares = {c*c % base for c in range(limit(h)+1)}
        expected = 1 + sum(1 << max(h-2*v-3, 0) for v in range((h+1)//2))
        assert len(squares) == expected
        assert squares == {c*c % base for c in range(base)}
        assert len({triangle(a) % base for a in range(base)}) == base
    for j in range(1, 14):
        # Prefix d plus one of two continuations, at h=2j+2.
        base = 1 << (2*j+2)
        offsets = np.arange(2 << j, dtype=np.uint64)
        assert len(offsets)-1 <= limit(2*j+2)
        g = even_branch(offsets, 2*j+2)
        signatures = set()
        for d in range(1 << j):
            start, end = int(g[d]), int(g[d+(1 << j)])
            delta = (end-start) % base
            assert delta == ((d << (j+2))*pow(1+2*start, -1, base) + base//2) % base
            assert (start-end) % (1 << j) == 0
            signatures.add((start >> j, end >> j))
        assert len(signatures) == 1 << j
    print("rank controls through h=16, state controls through j=13")
    h = (335_544_235-3)//2
    print("minimum h, log2 minor, log2 state bound", h, h-3, h//2-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    decision_checks(20)
    rank_and_states()

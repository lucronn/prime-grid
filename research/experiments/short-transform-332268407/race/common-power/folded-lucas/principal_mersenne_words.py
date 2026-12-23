"""Primitive compositions, shifted supports and shared checks for Mersenne factors."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_sieve import (
    BLOCK, FIRST, LENGTH, STOP, by_power, previous, prime_slice, progressions,
)
from principal_quintic import START, centered_power, prime_pairs
from principal_window import prime_table


BASELINE = 7_669_879
POSITIVE = 18
SIGNED = 12
OLD_SHA = "d59eea1dbcf23181080fb1a6bba1e358373a389a4bd13d57af4a9b0ff68c0279"
NEW_SHA = "5dce0840ad5fe29347525b2576f567396d4f579c0b8cf61e7ecb6e7e5e139710"
REMOVED_SHA = {
    "positive": "0d1e9dba5ebb4ce1964772a7de986d77598b748a9b4b323af7cb25b6f0b6b1f4",
    "signed": "51a68a52e6e5f361144507f7b3af0a87138c30f4dab31b7fd3776d1c1279d893",
    "b=7": "b2077a29e589a94a5b6f70f7ee147bc8a44f52e23c83c21926ebe6a4c3e44937",
}


def literal(n):
    allowed = [0]*(n+1)
    for j in range(7, n+1):
        allowed[j] = int(j == 7) ^ allowed[j-7] ^ (allowed[j-8] if j >= 8 else 0)
    raw = primitive = 0

    def visit(parts, left):
        nonlocal raw, primitive
        if not left:
            raw ^= 1 << len(parts)
            if not any(parts == parts[:k]*(len(parts)//k)
                       for k in range(1, len(parts)) if len(parts) % k == 0):
                primitive ^= 1 << len(parts)
            return
        for a in range(7, left+1):
            if allowed[a]:
                visit(parts+[a], left-a)

    visit([], n)
    return raw, primitive


def dilate(bits, step):
    answer = 0
    while bits:
        bit = bits & -bits
        answer |= 1 << (step*(bit.bit_length()-1))
        bits -= bit
    return answer


def polynomial_gcd(a, b):
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        a ^= b << (a.bit_length()-b.bit_length())
        if not a:
            return b
    return a


def coefficients(p):
    """A_M encoded with one bit per coefficient by the prefix products."""
    current = total = 2
    for i in range(1, p//3):
        current ^= current << (1 << (p-3*i))
        total ^= current
    return total


def weight(p):
    length = p//3
    return ((1 << length)-(-1)**length)//3


def controls():
    # Ordinary coefficients at every length. Retain only the last nine rows.
    state = [0]*9
    small = [0]
    for n in range(1, 1 << 17):
        a = state[(n-7) % 9] if n >= 7 else 0
        raw = a ^ (a << 1) ^ (state[(n-8) % 9] if n >= 8 else 0)
        if n == 7:
            raw ^= 2
        state[n % 9] = raw
        if n < 64:
            primitive = raw
            for d in range(2, n+1):
                if not n % d:
                    primitive ^= dilate(small[n//d], d)
            small.append(primitive)
            assert literal(n) == (raw, primitive)
        if n >= 7 and not (n & (n+1)):
            p = n.bit_length()
            assert raw == coefficients(p) and raw.bit_count() == weight(p)
            if p > 3 and fmpz(p).is_prime():
                f = raw >> 1
                assert polynomial_gcd(f, (1 << n) | 1) == 1
                rhs = 1
                for i in range(p % 3+3, p+1, 3):
                    rhs ^= rhs << (1 << i)
                assert dilate(f, 8) ^ f ^ (f << (1 << p)) == 1 ^ rhs

    factors = 0
    for p in range(3, 48, 2):
        if not fmpz(p).is_prime():
            continue
        n = (1 << p)-1
        primes = [int(q) for q, _ in fmpz(n).factor()]
        bit = 0
        for mask in range(1 << len(primes)):
            k = n
            for i, q in enumerate(primes):
                if mask >> i & 1:
                    k //= q
            bit ^= int(k % 8 == 7)
        assert bit == bool(fmpz(n).is_prime())
        shifts = [1]
        found = set()
        for i in range(1, p//3):
            row = [x+(1 << (p-3*i)) for x in shifts]
            shifts.extend(row)
            if (p//3-i) % 2:
                for j in row:
                    rotated = (j << (3*i)) % n
                    assert set(oct(rotated)[2:]) <= {"0", "1"}
                    assert gcd(j, n) == gcd(rotated, n)
                    if gcd(j, n) > 1:
                        found.add(gcd(j, n))
        factors += len(found)
        print("small p, weight, prime bit, gcds", p, weight(p), bit, sorted(found))
    print("small distinct (p,gcd)", factors)


def inside(size, signed):
    """All middle octal digits with two or three choices."""
    if not size:
        yield 0
        return
    for value in inside(size-1, signed):
        yield 8*value
        yield 8*value+1
        if signed:
            yield 8*value-1


def candidates(width, signed):
    for i in range(1, width+1):
        for middle in inside(i-1, signed):
            top = (1 << (3*i))+8*middle
            yield top+1
            if signed:
                yield top-1


def collision_controls():
    for a, t in ((5, 7), (7, 11), (11, 19), (13, 23)):
        w = (t+1)//2
        assert w < a
        exponents = [p for p in range(a, t+1) if fmpz(p).is_prime()]
        pool = 1
        for p in exponents:
            pool *= (1 << p)-1
        result = 1
        for value in candidates(w-1, True):
            result = result*value % pool
        found = []
        for p in exponents:
            n = (1 << p)-1
            g = gcd(result, n)
            assert (g == 1) == bool(fmpz(n).is_prime())
            if g > 1:
                found.append((p, g))
        print("shared signed width, exponents, hits", w, exponents, found)


def trace_check(p, q):
    """Check 2^p+2^(-p)=2 independently by Lucas recurrence."""
    start = (q+5)//2
    u, v = 2, start
    for bit in bin(p)[2:]:
        cross = (u*v-start) % q
        if bit == "1":
            u, v = cross, (v*v-2) % q
        else:
            u, v = (u*u-2) % q, cross
    return u == 2


def sparse(width, signed):
    start = process_time()
    hits = {}
    count = matches = possible = 0
    for z in candidates(width, signed):
        count += 1
        if z <= 2*FIRST:
            continue
        for q, _ in fmpz(z).factor():
            q = int(q)
            if q <= 2*FIRST or q % 8 not in (1, 7):
                continue
            for p, _ in fmpz((q-1)//2).factor():
                p = int(p)
                if FIRST <= p <= STOP:
                    possible += 1
                    if pow(2, p, q) == 1:
                        assert z % q == 0 and trace_check(p, q)
                        assert fmpz(q).is_prime() and fmpz(p).is_prime()
                        hits.setdefault(p, (q, z))
                        matches += 1
    assert count == (3 if signed else 2)**width-1
    print("width, signed, words, possible, matches, unique p, seconds", width, signed,
          count, possible, matches, len(hits), round(process_time()-start, 4))
    return hits


def factor_sweep(b, residue, step):
    """Sieve p and 2bp+1 in a progression, checking all pairs independently."""
    start = process_time()
    first = FIRST+(residue-FIRST) % step
    scale = 2*b
    assert gcd(first, step) == gcd(scale*first+1, scale*step) == 1
    flags = np.ones((STOP-first)//step+1, dtype=np.bool_)
    for r in prime_table(isqrt(scale*STOP+1)):
        if step % r:
            flags[-first*pow(step, -1, r) % r::r] = False
        if scale*step % r:
            flags[-(scale*first+1)*pow(scale*step, -1, r) % r::r] = False
    p = first+step*np.flatnonzero(flags).astype(np.uint64)
    del flags
    q = scale*p+1
    assert (b*STOP)**2 < 1 << 64
    x = np.ones_like(q)
    for j in reversed(range(STOP.bit_length())):
        small = np.minimum(x, q-x)
        x = small*small % q
        x <<= (p >> j) & 1
        x -= (x >= q)*q
    fast = process_time()
    matches = p[x == 1]
    # Independent arbitrary-precision powering on every sieved pair.
    slow = np.fromiter((pow(fmpz(2), k, scale*k+1) == 1 for k in map(int, p)),
                       dtype=np.bool_, count=len(p))
    assert np.array_equal(p[slow], matches)
    assert all(fmpz(k).is_prime() and fmpz(scale*k+1).is_prime() and trace_check(k, scale*k+1)
               for k in map(int, matches))
    print(f"b={b} pairs, matches, vector seconds, check seconds", len(p), len(matches),
          round(fast-start, 4), round(process_time()-fast, 4))
    return {k: (scale*k+1, 0) for k in map(int, matches)}


def seven():
    return factor_sweep(7, 5, 12)


def compare(stages):
    reports = set(previous())
    earlier = set()
    total = BASELINE
    for name, hits in stages:
        fresh = {}
        reasons = Counter()
        for p, (q, z) in hits.items():
            if p in earlier:
                reasons["same run"] += 1
            elif p in reports:
                reasons["reports"] += 1
            elif any(fmpz(2*b*p+1).is_prime() and pow(2, p, 2*b*p+1) == 1
                     for b in (1, 3, 4, 5)):
                reasons["prior sieve"] += 1
            else:
                fresh[p] = (q, z)
        earlier.update(hits)
        total -= len(fresh)
        digest = sha256()
        for p, (q, z) in sorted(fresh.items()):
            digest.update(f"{p} {q} {z}\n".encode("ascii"))
        assert digest.hexdigest() == REMOVED_SHA[name]
        examples = sorted(fresh.items())[:3]
        print(name, "removed, remaining, prior", len(fresh), total, dict(reasons))
        print(name, "digest", digest.hexdigest())
        print(name, "examples", examples)
        if name != "b=7":
            print("largest sparse q", max((q, p, z) for p, (q, z) in fresh.items()))
            print("also in b=7", sum(p in stages[-1][1] for p in fresh))
    return total, earlier, reports


def survivor_blocks(excluded, reports):
    """Yield sorted exponent blocks before and after the word and b=7 screens."""
    p = START+6*np.flatnonzero(prime_pairs())
    fifth = p[centered_power(p)]
    del p
    steps = {b: progressions(b) for b in (0, 1, 3, 4)}
    prior = np.union1d(fifth, np.array(sorted(reports), dtype=np.int64))
    removed = np.array(sorted(excluded), dtype=np.int64)
    for first in range(0, LENGTH, BLOCK):
        size = min(BLOCK, LENGTH-first)
        local = np.flatnonzero(prime_slice(steps[0], first, size))
        p = FIRST+2*(local+first)
        lo, hi = np.searchsorted(prior, [p[0], p[-1]+1])
        keep = ~np.isin(p, prior[lo:hi], assume_unique=True)
        for b in (1, 3, 4):
            idx = np.flatnonzero(prime_slice(steps[b], first, size)[local])
            keep[idx] &= ~by_power(p[idx].astype(np.uint64), b)
        old = p[keep]
        lo, hi = np.searchsorted(removed, [p[0], p[-1]+1])
        yield old, old[~np.isin(old, removed[lo:hi], assume_unique=True)]


def full_replay(excluded, reports, expected):
    """Independently reconstruct the older list and intersect all exclusions."""
    start = process_time()
    before, after = sha256(), sha256()
    old_count = new_count = bits = 0
    for old, new in survivor_blocks(excluded, reports):
        old_count += len(old)
        new_count += len(new)
        bits += int(new.sum())
        before.update(old.astype("<u4").tobytes())
        after.update(new.astype("<u4").tobytes())
    assert old_count == BASELINE and before.hexdigest() == OLD_SHA
    assert new_count == expected == 7_630_497
    assert after.hexdigest() == NEW_SHA and bits == 3_185_913_508_148_379
    print("full replay", new_count, bits, after.hexdigest(), round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the numerical checks")
    controls()
    collision_controls()
    positive = sparse(POSITIVE, False)
    differences = sparse(SIGNED, True)
    direct = seven()
    count, removed, reports = compare([
        ("positive", positive), ("signed", differences), ("b=7", direct),
    ])
    full_replay(removed, reports, count)

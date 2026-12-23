"""Stream primitive Mersenne norm counts using a single family of rational lines."""

import resource
from collections import Counter
from math import gcd, isqrt
from time import process_time

import gmpy2 as g

from grid_inspector_mersenne_multiorbit import ll
from grid_knownresidual import exponents


def odd_root(n, bits):
    """One odd square root modulo 2**bits, reduced modulo 2**(bits-1)."""
    assert bits >= 3 and n % 8 == 1
    r = 1
    precision = 3
    while precision < bits:
        precision = min(bits, 2 * precision - 2)
        mod = 1 << (precision - 1)
        r = (r + ((n - r * r) // 2) * pow(r, -1, mod)) % mod
    return r


def direction(x, y, m):
    """Reduce the signed short multiple of y/x modulo 2**(2m)."""
    base = 1 << m
    mod = base * base
    prev, r = mod, y * pow(x, -1, mod) % mod
    a, b = 0, 1
    while r > base:
        quotient, rem = divmod(prev, r)
        prev, r = r, rem
        a, b = b, a - quotient * b
    assert 0 < abs(b) <= base and r > 0
    common = gcd(b, r)
    return abs(b) // common, (r if b > 0 else -r) // common


def lines(m, top):
    """All possible positive constants for each primitive direction."""
    bound = 1 << m
    for u in range(1, bound, 2):
        for v in range(1, bound, 2):
            if gcd(u, v) > 1:
                continue
            level = m + (max(u, v) - 1).bit_length()
            norm = u * u + 6 * v * v
            period = 1 << (2 * level)
            root = odd_root(-norm, 2 * level + 1)
            limit = isqrt((norm << top) - 1)
            for start in (root, period - root):
                for c in range(start, limit + 1, period):
                    yield u, v, norm, c, level


def direct_line(norm, offset, first, last):
    """Independent integer square tests for every odd exponent."""
    for p in range(first, last + 1, 2):
        value = (norm << (p - 1)) - offset
        if value >= 0:
            w = isqrt(value // 3)
            if value == 3 * w * w:
                yield p, w


def merged_line(u, v, norm, c, offset, first, last, stats):
    """Recover the exponent from the perpendicular coordinate, using both moduli."""
    e = (offset & -offset).bit_length() - 1
    if e % 2:
        return
    # If 3 divides u, the odd modulus loses exactly one factor of three.
    common = gcd(u, norm)
    if c % common:
        return
    odd = offset >> e
    for p in (e - 1, e + 1, e + 3):
        if first <= p <= last and (p != e + 3 or odd % 8 == 1):
            stats["boundary"] += 1
            yield from direct_line(norm, offset, p, p)
    start = max(first, e + 5)
    if start > last or odd % 8 != 5:
        return
    modulus = norm // common
    d = (modulus // common).bit_length() - 1
    residue = -v * (c // common) * pow((u // common) << (e // 2), -1, modulus) % modulus
    blocks = 0
    while start <= last:
        stop = min(last, d + 2 * start - e - 4)
        bits = start - 1 - e
        dyadic = 1 << bits
        unit = (-odd * pow(3, -1, dyadic)) % dyadic
        root = odd_root(unit, bits)
        blocks += 1
        stats["blocks"] += 1
        half = dyadic >> 1
        inv = pow(half, -1, modulus)
        period = modulus * half
        seen = set()
        for r in (root, -root):
            w = r + half * ((residue - r) * inv % modulus)
            w = (w + period // 2) % period - period // 2
            value = 3 * w * w + odd
            exponent = (value & -value).bit_length() - 1
            p = 1 + e + exponent
            if p % 2 and start <= p <= stop and value == norm << exponent:
                key = p, abs(w) << (e // 2)
                if key not in seen:
                    seen.add(key)
                    yield key
        start = stop + 1 + (stop % 2)
    stats["max_blocks"] = max(stats["max_blocks"], blocks)


def recover(u, v, c, norm, w, m):
    """Select the unique signed orientation belonging to this canonical line."""
    for signed_w in (w, -w) if w else (0,):
        x, rem = divmod(u * c - 6 * v * signed_w, norm)
        y, rem2 = divmod(v * c + u * signed_w, norm)
        if rem or rem2:
            continue
        chosen = direction(abs(x), abs(y), m)
        if chosen == (u, v if x * y > 0 else -v):
            yield abs(x), abs(y)


def stream(first, last, stats, merged=True):
    m = (last + 5) // 6
    assert first >= 4 * m + 1 and first % 2 == last % 2 == 1
    for u, v, norm, c, level in lines(m, last):
        stats["lines"] += 1
        offset = (c * c + norm) // 2
        assert offset % (1 << (2 * level)) == 0
        if merged:
            pairs = merged_line(u, v, norm, c, offset, first, last, stats)
        else:
            pairs = direct_line(norm, offset, first, last)
        for p, w in pairs:
            assert 3 * w * w + offset == norm << (p - 1)
            for x, y in recover(u, v, c, norm, w, m):
                assert x * x + 6 * y * y + 1 == 1 << p
                yield p, x, y


def batch(first, last):
    """Return exact binary primality indicators, storing one parity per odd slot."""
    result = bytearray((last - first) // 2 + 1)
    stats = Counter()
    for p, x, y in stream(first, last, stats):
        stats["points"] += 1
        if gcd(x, y) == 1:
            result[(p - first) // 2] ^= 1
            stats["primitive"] += 1
    return result, stats


def reference(first, last):
    result = set()
    for p in range(first, last + 1, 2):
        n = (1 << p) - 1
        for y in range(1, isqrt(n // 6) + 1, 2):
            t = n - 6 * y * y
            x = isqrt(t)
            if x * x == t:
                result.add((p, x, y))
    return result


def controls():
    # Both points lie on x + 6y = 181, at different exponents.
    shared = list(merged_line(1, 1, 7, 181, (181**2 + 7) // 2, 13, 17, Counter()))
    assert sorted(shared) == [(13, 64), (17, 384)]
    for m in range(2, 9):
        low, high = 4 * m + 1, 6 * m - 1
        stats = Counter()
        hits = list(stream(low, high, stats))
        direct = reference(low, high)
        assert len(hits) == len(direct) and set(hits) == direct
        for p in range(low, high + 1, 2):
            assert sum(q == p and gcd(x, y) == 1 for q, x, y in hits) % 2 == ll(p)
        print(
            "Full grid, points, lines, boundaries, CRT sections, max sections",
            low,
            high,
            len(hits),
            stats["lines"],
            stats["boundary"],
            stats["blocks"],
            stats["max_blocks"],
        )
    for first, last in ((13, 17), (29, 41), (33, 47), (37, 53)):
        start = process_time()
        result, stats = batch(first, last)
        middle = process_time()
        check = bytearray(len(result))
        for p, x, y in stream(first, last, Counter(), False):
            check[(p - first) // 2] ^= int(gcd(x, y) == 1)
        end = process_time()
        assert result == check == bytearray(ll(p) for p in range(first, last + 1, 2))
        print(
            "All exponents, merged and per-line scalar CPU s",
            first,
            last,
            round(middle - start, 6),
            round(end - middle, 6),
            dict(stats),
        )
        print(
            "Scalar exponent visits, prime exponents",
            len(check) * stats["lines"],
            [first + 2 * i for i, bit in enumerate(check) if bit],
        )


def known_prime_check():
    """Generate independent positive coordinates only for published prime controls."""
    counts = Counter()
    for p in exponents():
        if not 31 <= p <= 4423:
            continue
        n = (1 << p) - 1
        a, b = n, int(g.powmod(-6, 1 << (p - 2), n))
        while b * b > n:
            a, b = b, a % b
        x, y = b, isqrt((n - b * b) // 6)
        assert x * x + 6 * y * y == n
        for m in {(p + 5) // 6, (p - 1) // 4}:
            lo, hi = 4 * m + 1, 6 * m - 1
            assert lo <= p <= hi
            u, v = direction(x, y, m)
            c = abs(u * x + 6 * v * y)
            v = abs(v)
            norm = u * u + 6 * v * v
            level = m + (max(u, v) - 1).bit_length()
            period = 1 << (2 * level)
            root = odd_root(-norm, 2 * level + 1)
            assert c % period in (root, period - root)
            possible = merged_line(u, v, norm, c, (c * c + norm) // 2, lo, hi, counts)
            assert (p, x, y) in [
                (q, t, z) for q, w in possible for t, z in recover(u, v, c, norm, w, m)
            ]
            counts["lines"] += 1
            counts["reduced_modulus"] += u % 3 == 0
    print("Published controls through 4423", dict(counts))


def scale():
    first = 332_237_683
    last = 449_999_947
    m = (last + 5) // 6
    assert first >= 4 * m + 1
    small = (last - first + 5) // 2
    assert 2 * small - 5 >= last - first - 1
    print(
        "Direction bits, total grid log2, last exceptional level", m, 2 * m - 2, small
    )
    assert m == 74_999_992
    print(
        "First single-section level",
        small + 1,
        "exceptional lines below 2^",
        m + small + 5,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
    start = process_time()
    controls()
    known_prime_check()
    scale()
    print(
        "CPU s, peak bytes",
        process_time() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )

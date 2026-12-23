"""Exact base counts, sampled shallow screens and a thin-rectangle bound."""

from math import ceil, exp2, gcd, isqrt, log, log2, prod, sqrt
from random import Random

import numpy as np


WIDTH = 333_192_839
DRAWS = 16_384
DEPTH = 80 + log2(13)


def power_bound(base, exponent, upper):
    """Outward 160-bit mantissa and binary scale for base**exponent."""
    mantissa, shift = 1, 0
    for digit in bin(exponent)[2:]:
        mantissa = mantissa**2 * (base if digit == "1" else 1)
        drop = max(0, mantissa.bit_length() - 160)
        mantissa = (mantissa + ((1 << drop) - 1 if upper else 0)) >> drop
        shift = 2 * shift + drop
    return mantissa, shift


def bigger(pair, other):
    left, right = pair[0], other[0]
    delta = pair[1] - other[1]
    return (left << max(0, delta)) > (right << max(0, -delta)) + 1


def intervals(k, r, width):
    # The float estimate only selects which adjacent endpoints to certify.
    lower = 99_999_999 * log2(10)
    out = []
    for shift in range(1, r):
        if gcd(shift, r) != 1:
            continue
        endpoints = []
        for bits, base, power in [(lower, 10, 99_999_999), (width, 2, width)]:
            endpoint = ceil(exp2((bits / 2**k - shift) / r))
            upper = power_bound(base, power, True)
            while not bigger(power_bound(endpoint**r << shift, 2**k, False), upper):
                endpoint += 1
            while endpoint > 1 and bigger(power_bound((endpoint - 1)**r << shift, 2**k, False), upper):
                endpoint -= 1
            if endpoint > 1:
                prev = power_bound((endpoint - 1)**r << shift, 2**k, True)
                assert bigger(power_bound(base, power, False), prev)
            curr = power_bound(endpoint**r << shift, 2**k, False)
            assert bigger(curr, upper)
            endpoints.append(endpoint)
        if endpoints[0] < endpoints[1]:
            out.append((shift, *endpoints))
    return out


def excluded(limit):
    """Powers of two times a proper odd power, including odd part one."""
    powers = {1}
    for base in range(3, isqrt(limit) + 1, 2):
        value = base**2
        while value <= limit:
            powers.add(value)
            value *= base
    return {p << j for p in powers for j in range((limit // p).bit_length())}


def counts(bands, bad, divisor):
    def admissible(n):
        return n - n // divisor

    raw = sum(admissible(high - 1) - admissible(low - 1) for _, low, high in bands)
    removed = sum(1 for _, low, high in bands for t in bad if low <= t < high and t % divisor)
    return raw, raw - removed


def primes(limit):
    flags = bytearray(b"\1") * (limit + 1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p, flag in enumerate(flags) if flag]


def roots(q, k, r):
    g = gcd(r, (q - 1) >> (k + 1))
    return (g << k) if pow(2, (q - 1) // g, q) == 1 else 0


def check_periods():
    cases = 0
    for p in primes(1000):
        for k in (2, 3, 4):
            if (p - 1) % (2 << k):
                continue
            target = roots(p, k, 3)
            for u in (1, 2):
                assert sum(pow(t**3 << u, 2**k, p) == p - 1 for t in range(p)) == target
                cases += 1
    return cases


def sample(seed, bands, bad, divisor, qs):
    rng = Random(seed)
    rows = []
    domain = sum(high - low for _, low, high in bands)
    while len(rows) < DRAWS:
        index = rng.randrange(domain)
        for shift, low, high in bands:
            if index < high - low:
                t = index + low
                if t % divisor and t not in bad:
                    rows.append((shift, t))
                break
            index -= high - low
    shift, t = np.asarray(rows, dtype=np.uint64).T
    live = np.ones(DRAWS, dtype=bool)
    for q in qs:
        z = (t * t % q) * t % q
        z = (z << shift) % q
        for _ in range(22):
            z = z * z % q
        hits = z == q - 1
        assert not hits.any() or roots(q, 22, 3)
        assert hits[:64].tolist() == [pow(v**3 << u, 2**22, q) == q - 1 for u, v in rows[:64]]
        live &= ~hits
    return int(live.sum()), len(set(rows)), sum(v % 3 == 0 for u, v in rows)


def sparse_bound(bands, divisor):
    total = 0
    for _, low, high in bands:
        steps = isqrt((high - 1 - low)**2 // (high - 1))
        total += steps + 1 - (steps + 1) // divisor
    print("sparse cells and diagnostic maximum", 5350 * total, 5350 * total * .90 * 32 / DEPTH)


def vector_power(values, exponent, q):
    answer = values % q
    for bit in bin(exponent)[3:]:
        answer = answer * answer % q
        if bit == "1":
            answer = answer * values % q
    return answer


def prime_keys(trial, start):
    stop = start + 150_000
    flags = bytearray(b"\1") * (stop - start)
    for p in trial:
        if p*p >= stop:
            break
        first = (-start) % p
        flags[first::p] = bytes(len(range(first, len(flags), p)))
    return [start + i for i, mark in enumerate(flags) if mark][:5350]


def pair_keys(trial, start, stop):
    keys = []
    pools = []
    for first, last in [(7300, 8100), (5400, 6200)]:
        pairs = []
        for p in trial:
            if not first <= p < last:
                continue
            for q in trial:
                if p * q > stop:
                    break
                if p * q >= start:
                    pairs.append((p, q))
            if len(pairs) >= 2675:
                break
        pairs = pairs[:2675]
        keys.extend(p * q for p, q in pairs)
        pools.extend(({p for p, q in pairs}, {q for p, q in pairs}))
    assert len(set.union(*pools)) == sum(map(len, pools))
    print("seed pools", [(min(pool), max(pool), len(pool)) for pool in pools])
    print("inverse table bytes", 2 * sum(map(sum, pools[:2])))
    return keys, pools


def seed_check(keys, pools, q):
    """Count the scalar Montgomery products independently of the census."""
    assert pow(3, (q - 1) // 2, q) == q - 1
    radix = 1 << 87
    inverse = pow(radix, -1, q)
    calls = 0

    def multiply(x, y):
        nonlocal calls
        calls += 1
        return x * y * inverse % q

    def squares(value, n):
        for _ in range(n):
            value = multiply(value, value)
        return value

    scale = -squares(radix >> 64, 15) % q
    encoded = {}
    for p in pools[0] | pools[1]:
        u = -radix * pow(q, -1, p) % p
        z, remainder = divmod(radix + u * q, p)
        assert not remainder and z*z < radix * q
        value = squares(multiply(multiply(z, z), z), 21)
        encoded[p] = multiply(value, scale) if p in pools[0] else value
    for p in pools[2] | pools[3]:
        assert p**6 < radix
        encoded[p] = squares(multiply(p**6, radix**2 % q), 20)
    for i, key in enumerate(keys):
        inverted = i < 2675
        pool = pools[0] if inverted else pools[2]
        p = next(p for p in pool if key % p == 0)
        value = multiply(encoded[p], encoded[key // p])
        ref = -pow(2 * key**3, -(1 << 21), q) if inverted else pow(key, 3 << 21, q)
        assert value == radix * ref % q
    print("seed q, calls", q, calls)


def grid(trial, paired):
    _, low, high = intervals(21, 3, WIDTH)[0]
    start = isqrt(low - 1) + 1
    if paired:
        keys, pools = pair_keys(trial, start, isqrt(high - 1))
        for q in ((31 << 68) + 1, (25 << 78) + 1):
            seed_check(keys, pools, q)
    else:
        keys = prime_keys(trial, start)
    assert len(set(keys)) == 5350 and low <= min(keys)**2 and max(keys)**2 < high
    x = np.array(keys[:2675], dtype=np.uint64)
    y = np.array(keys[2675:], dtype=np.uint64)
    exponent = 3 << 21
    live = [(1 << 2675) - 1] * 2675
    direct = np.ones(2675, dtype=bool)
    progression = ((j << 22) + 1 for j in range(1, 1024))
    qs = [q for q in progression if all(q % p for p in trial)]
    for q in qs:
        # Join 2^L x^(3L) to -y^(-3L), excluding nonunits.
        left = vector_power(x, exponent, q) * pow(2, 1 << 21, q) % q
        right = q - vector_power(y, q - 1 - exponent, q)
        positions = {}
        for i, value in enumerate(right.tolist()):
            if value != q:
                positions[value] = positions.get(value, 0) | (1 << i)
        for i, value in enumerate(left.tolist()):
            live[i] &= ~positions.get(value, 0)

        z = x * y % q
        z = (z * z % q) * z % q
        z = 2 * z % q
        for _ in range(21):
            z = z * z % q
        direct &= z != q - 1
    assert [bool(mask & (1 << i)) for i, mask in enumerate(live)] == direct.tolist()
    count = sum(mask.bit_count() for mask in live)
    print("grid", low, high, x.min(), x.max(), y.min(), y.max())
    print("primes, compatible, live, diagonal, diagnostic", len(qs),
          sum(bool(roots(q, 21, 3)) for q in qs), count, int(direct.sum()), count * .90 * 32 / DEPTH)


def main():
    for k, r in [(23, 3), (22, 3), (22, 5), (21, 5), (21, 7), (20, 11), (20, 13), (20, 15)]:
        bands = intervals(k, r, WIDTH)
        bad = excluded(max(high for _, _, high in bands))
        print("k, r, raw, primitive", k, r, *counts(bands, bad, 3))

    trial = primes(65_536)
    progression = ((j << 23) + 1 for j in range(1, 512))
    qs = [q for q in progression if all(q % p for p in trial)]
    print("periods, primes, compatible, product", check_periods(), len(qs),
          sum(bool(roots(q, 22, 3)) for q in qs), prod(1 - roots(q, 22, 3) / q for q in qs))
    for index, (width, divisor) in enumerate([(WIDTH, 3), (WIDTH, 15), (WIDTH + 250_000, 3)]):
        bands = intervals(22, 3, width)
        bad = excluded(max(high for _, _, high in bands))
        raw, eligible = counts(bands, bad, divisor)
        print("bands, raw, primitive", bands, raw, eligible)
        rectangles = [ceil(4 * (sqrt(high - 1) - sqrt(low))**2) for _, low, high in bands]
        print("nontrivial rectangle bounds", rectangles)
        sparse_bound(bands, divisor)
        live, distinct, fives = sample(202612215201 + index, bands, bad, divisor, qs)
        margin = sqrt(log(6e8) / (2 * DRAWS))
        shallow = [eligible * (live / DRAWS + side * margin) for side in (-1, 0, 1)]
        print("live, unique, witness5, half-width", live, distinct, fives, margin)
        print("shallow", shallow, "projected", [n * .90 * 32 / DEPTH for n in shallow])
    grid(trial, False)
    grid(trial, True)


if __name__ == "__main__":
    main()

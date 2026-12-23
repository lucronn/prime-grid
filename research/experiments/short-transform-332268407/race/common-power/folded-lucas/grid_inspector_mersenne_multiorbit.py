"""Shared primitive Mersenne queries using one dual orbit across many heights."""

import resource
from math import gcd, isqrt
from time import process_time

from grid_inspector_mersenne_orbit import maps, prefixes, suffixes


def widths(p):
    width = p // 2 - 1
    n = width + 4
    return n // 3 - 1, (n + 1) // 3, (n + 2) // 3 - 3


def batch(group, check=False):
    top = max(group)
    alpha, beta, gamma = widths(top)
    assert beta >= 2 and gamma >= 1
    modulus = 1 << (gamma + 4)
    inv = [pow(i, -1, modulus) if i % 2 else 0 for i in range(modulus)]
    points = []
    counts = {p: [0, 0, 0] for p in group}
    for p in group:
        depth = alpha - (top - p) // 2
        assert p % 2 == 1 and depth >= 0
        for x, y, z in prefixes(depth):
            side = depth % 2
            residue = (y if side else x) % 3
            assert residue and (x if side else y) % 3 == 0
            points.append((p, x, y, z, side, residue))

    seeds = suffixes(beta)
    for first, second, third in maps(gamma - 1):
        a, b, c = (v + 3 * w for v, w in zip(second, third))
        d, e, f = (2 * u for u in first)
        g, h, i = (v - w for v, w in zip(second, third))
        bins = ({}, {})
        start = True
        for j, k, l in seeds:
            u = a * j + b * k + c * l
            v = d * j + e * k + f * l
            w = g * j + h * k + i * l
            iw = inv[w % modulus]
            r = u * iw % modulus
            s = v * iw % modulus
            if start:
                ref_r, ref_s = r, s
                start = False
            if check:
                assert (r - ref_r) % (1 << (gamma + 2)) == 0
                assert (s - ref_s) % (1 << (gamma + 1)) == 0
            # Both terminal signs share the same vector up to the first coordinate.
            for sign in (1, -1):
                key = (iw - 2 * sign * r - s) % modulus
                # At equality this residue fixes y−1 modulo eight.
                if key % 8 == 3:
                    key = (key - 4 * (s - ref_s)) % modulus
                q = (sign * u, v, w)
                bins[0].setdefault((sign, key, q[0] % 3), []).append(q)
                bins[1].setdefault((sign, key, v % 3), []).append(q)

        for p, x, y, z, side, residue in points:
            dkey = (x - 2) * ref_r
            base = (y - 1) * ref_s + 3 * z
            for sign in (1, -1):
                key = (base + sign * dkey) % modulus
                for u, v, w in bins[side].get((sign, key, residue), ()):
                    xi = x * u + y * v + 3 * z * w
                    if check:
                        assert (xi - 1) % (3 * modulus) == 0
                    counts[p][0] += 1
                    if xi == 1:
                        # The cross product preserves primitivity at every odd prime.
                        counts[p][1] += 1
                        counts[p][2] += (
                            gcd(y * w - z * v, z * u - x * w, x * v - y * u) == 1
                        )
    return counts


def reference(p, modulus):
    raw = strong = hits = primitive = 0
    for x, y, z in prefixes(p // 2 - 2):
        for sign in (1, -1):
            xi = sign * x - y
            raw += (xi - 1) % (modulus // 8) == 0
            strong += (xi - 1) % (3 * modulus) == 0
            if xi == 1:
                hits += 1
                primitive += gcd(sign * x + y, z) == 1
    return [strong, hits, primitive], raw


def ll(p):
    if any(p % i == 0 for i in range(2, isqrt(p) + 1)):
        return 0
    s = 4
    n = (1 << p) - 1
    for _ in range(p - 2):
        s = (s * s - 2) % n
    return int(s == 0)


def control():
    total = raw = strong = hits = primitive = 0
    for top in range(19, 38, 2):
        a, _, g = widths(top)
        group = range(top - 2 * a, top + 1, 2)
        counts = batch(group, True)
        for p in group:
            expected, old = reference(p, 1 << (g + 4))
            assert expected == counts[p] and expected[2] % 2 == ll(p)
            total += 1 << (p // 2 - 1)
            raw += old
            strong += expected[0]
            hits += expected[1]
            primitive += expected[2]
    print(
        "pairs, old survivors, new survivors, hits, primitive",
        total,
        raw,
        strong,
        hits,
        primitive,
    )


def sizes(top, first):
    a, b, g = widths(top)
    assert a + b + g == top // 2 - 1 and a >= (top - first) // 2
    print(
        "top, block lengths, shortest prefix, dual exponent, largest probe exponent",
        top,
        (a, b, g),
        a - (top - first) // 2,
        b + g - 1,
        a + g,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    start = process_time()
    control()
    sizes(449999947, 332237683)
    sizes(61, 41)
    then = process_time()
    result = batch(range(41, 62, 2))
    seconds = process_time() - then
    for p, stats in result.items():
        assert stats[2] % 2 == ll(p)
        print("p, retrieved, exact, primitive", p, *stats)
    target = sum(ll(p) << i for i, p in enumerate(result))
    obtained = sum((record[2] % 2) << i for i, record in enumerate(result.values()))
    for mask in range(1 << len(result)):
        assert (target & mask).bit_count() % 2 == (obtained & mask).bit_count() % 2
    print("packet CPU seconds", seconds)
    then = process_time()
    separate = {p: batch([p])[p] for p in result}
    individual = process_time() - then
    assert all(separate[p][1:] == result[p][1:] for p in result)
    generated = probes = 0
    for p in result:
        a, b, g = widths(p)
        generated += 1 << (b + g - 1)
        probes += 1 << (a + g)
    print(
        "singletons, generated, probes, retrieved, CPU s",
        generated,
        probes,
        sum(v[0] for v in separate.values()),
        individual,
    )
    print(
        "packet, generated, probes, retrieved",
        1 << 18,
        (1 << 19) - (1 << 8),
        sum(v[0] for v in result.values()),
    )
    print("total CPU seconds", process_time() - start)

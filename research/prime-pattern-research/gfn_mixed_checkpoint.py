"""Replay mixed Kummer coordinates, the sign-change bound and physical costs."""

from collections import Counter
from itertools import product
from math import gcd, prod

import gmpy2 as mp
from flint import arb, ctx, fmpz

from gfn_odd_checkpoint import AXES, target_row


def physical():
    a = 2**24
    length = a // 2
    max_steps = 333192839
    odd_primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    density = prod(1 - arb(2) / p for p in odd_primes)
    assert density > arb(1) / 8
    constant = 4 * 18 * 42
    assert constant == 3024
    free_gap = constant * a**2 * (8 * max_steps + 8)
    assert free_gap < 2**91
    print("Unit-pair density lower, depth loss", density, arb(free_gap).log() / arb(2).log())
    print("Two retained sides, minimum terms", (2**74 - 1) // (constant * a) + 1)
    assert 3 * 37 > 91
    # Give the early rule credit for every uncomputed bit of the full M.
    min_steps = 332192806 - 2
    for s in (1, 4, 10):
        suffix = s * length
        mixed_min = min_steps - 372 - suffix - 2
        checks = (mixed_min // 2 - 1, mixed_min - 1, mixed_min,
                  mixed_min + (suffix - 24) // 2)
        remaining = [1 - arb(done) / max_steps for done in checks]
        assert all(100 * part < cap for part, cap in zip(remaining, (64, 27, 27, 14), strict=True))
        print("Shift, remaining percentages", s, [round(float(100 * part), 5) for part in remaining])
    peak = arb("0.0061468673")
    print("Ninety plain steps, seconds per input and T4-days", 90 * peak, 90 * peak * 1653856 / 86400)


def character_checks():
    correlations = flips = bad_unadjusted = columns = 0
    for a in (8, 16):
        for odd in ((), (5,), (7,), (5, 7), (5, 7, 11)):
            d = prod(odd)
            m = 4 * a * d
            h = 2 * a
            steps = [t for t in range(1, m, 2) if gcd(t * (t + h), d) == 1]
            assert len(steps) == 2 * a * prod(p - 2 for p in odd)
            for bits in product((0, 1), repeat=len(odd) + 1):
                axes = [p for p, included in zip(odd, bits[1:], strict=True) if included]
                expected = (-1)**(bits[0] + len(axes)) * len(steps) // prod(p - 2 for p in axes)
                total = 0
                for t in steps:
                    relative = (t + h) * pow(t, -1, m) % m
                    value = (-1)**(bits[0] * ((relative - 1) // h))
                    for p in axes:
                        value *= mp.jacobi(relative, p)
                    total += value
                assert total == expected
                if any(bits):
                    assert 3 * (len(steps) - total) >= 2 * len(steps)
                correlations += 1
            # Fix the representative rotation r=1. The parity adjustment
            # subtracts the step in the integer part of b*t/A.
            pairs = [t for t in range(1, m, 2) if gcd(t * (t + a), d) == 1]
            for j in range(1, min(9, m // a)):
                for b in range(a):
                    if b % 2 == j % 2 == 0:
                        continue
                    freq = j + b * (m // a)
                    changes = 0
                    for t in pairs:
                        changes += ((t + a) * freq // m - t * freq // m) % 2
                    corrected = len(pairs) - changes if b % 2 else changes
                    assert corrected <= a * j // 2
                    bad_unadjusted += changes > a * j // 2
                    flips += corrected
                    columns += 1
    print("Character correlations, columns, adjusted flips, failures without adjustment",
          correlations, columns, flips, bad_unadjusted)


def coordinates(p, root, rotation, d, f, pairs):
    generator = pow(root, d, p)
    table = {pow(generator, i, p): i for i in range(f)}
    assert len(table) == f
    out = {}
    for b, j in pairs:
        t = pow(rotation, b, p) * pow(root, j, p) % p
        symbol = pow(1 - t, (p - 1) // f, p)
        i = table[symbol]
        assert pow(symbol, f // 2, p) == mp.jacobi(1 - t, p) % p
        out[b, j] = i
    return out


def comparison(base):
    n = base**4 + 1
    m = n - 1
    d = 625
    f = m // d
    target = target_row(base)
    r = pow(target[1], -1, 8)
    low = f // 2
    panels = (
        ((0, 1), (1, 1), (1, 2), (1, low), (3, low + 1)),
        ((0, 1), (1, 2), (3, 4), (4, low), (5, low - 1)),
        ((0, d), (0, 2 * d), (4, low), (5, d - low), (1, 2)),
    )
    pairs = set().union(*panels)
    original = set(pairs)
    for b, j in original:
        pairs.update({(-b, -j), (b + 4, j), (2 * b, 2 * j)})
    histograms = [Counter() for _ in panels]
    values = [set() for _ in panels[0]]
    probable = primitive = matches = literal = reversals = bad = 0
    for position in range(280000):
        c = 1 + 105 * f * position
        p = 1 + m * c
        if not mp.is_prime(p):
            continue
        probable += 1
        y = int(mp.powmod(3, c, p))
        if pow(y, m // 5, p) == 1 or pow(y, m // 2, p) != p - 1:
            continue
        primitive += 1
        rotation = pow(y, r * (m // 8), p)
        if not all(mp.powmod(v, (p - 1) // 8, p) == pow(rotation, t, p)
                   for v, t in zip(AXES, target, strict=True)):
            continue
        assert fmpz(p).is_prime() and pow(y, m, p) == 1
        assert pow(y, (p - 1) // f, p) == pow(y, d, p)
        indices = coordinates(p, y, rotation, d, f, pairs)
        for b, j in original:
            direct = indices[b, j]
            assert (direct + indices[b + 4, j]) % f == indices[2 * b, 2 * j]
            expected = direct + f // 2 - b * r * (m // 8)
            assert (expected - j) % f == indices[-b, -j]
            bad += expected % f != indices[-b, -j]
            reversals += 1
        for col, pair in zip(values, panels[0], strict=True):
            col.add(indices[pair])
        for histogram, panel in zip(histograms, panels, strict=True):
            histogram[tuple(indices[pair] % 2 for pair in panel)] += 1
        literal += (y == 3 and rotation == base)
        matches += 1
        if matches == 256:
            break
    assert matches == 256
    print("B, positions, probable, primitive, matches, literal, distinct indices, reversal tests and failures",
          base, position + 1, probable, primitive, matches, literal, list(map(len, values)), reversals, bad)
    for histogram in histograms:
        print("Words, least, most", len(histogram), min(histogram.values()), max(histogram.values()))


def boundary():
    cases = 0
    for a in (4, 8, 16):
        for multiplier in (1, 5, 7, 10):
            m = a * a * multiplier
            p = 1 + m
            while not fmpz(p).is_prime():
                p += m
            y = next(pow(t, (p - 1) // m, p) for t in range(2, p)
                     if all(pow(t, (p - 1) // q, p) != 1 for q in (2, 5, 7) if m % q == 0))
            for r in range(1, a, 2):
                rot = pow(y, r * (m // a), p)
                combined = prod(1 - pow(rot, b, p) * pow(y, multiplier, p) for b in range(a)) % p
                assert combined == (1 - pow(rot, pow(r, -1, a), p)) % p != 0
                cases += 1
    print("Full rotation boundaries", cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with ctx.workprec(128):
        physical()
    character_checks()
    boundary()
    for base in (10, 20):
        comparison(base)

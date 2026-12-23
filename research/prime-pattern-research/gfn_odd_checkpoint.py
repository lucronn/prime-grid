"""Check the odd checkpoint obstruction and the small comparison primes."""

from collections import Counter
from math import gcd, prod

import gmpy2 as mp
import numpy as np
from flint import arb, ctx, fmpz

from gfn_symbol_height import AXES


def physical():
    odd_primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    assert prod(odd_primes) * 37 > 2**39
    assert sum((17 + p - 1) // p for p in odd_primes) == 16
    y = 2**30
    log_y = arb(y).log()
    s = 1 + 1 / log_y
    odd_ratio = (1 - arb(2)**(-s)) * (1 + log_y)
    odd_ratio *= (1 + (arb(4).log() + 4) / log_y + arb(2)**29 / (30 * y)).exp()
    assert odd_ratio < 42
    # Each new monomial can be subtracted from all earlier ones in both orientations.
    max_gates = 333192839
    per_sign = 16 * 18 * 42
    assert per_sign == 12096
    constant = per_sign * 2**24
    assert constant * (4 * max_gates + 4) < 2**68
    for g in range(40):
        weight = sum((2 * i + 3) * 2**i for i in range(g + 1))
        assert weight == (4 * g + 2) * 2**g + 1
    print("Odd inverse totient bound, exponent loss",
          odd_ratio, arb(constant * (4 * max_gates + 4)).log() / arb(2).log())
    plain = arb("0.0061468673")
    dose = 68 * plain * 1653856
    print("Depth-only seconds per input and total T4-days", 68 * plain, dose / 86400)
    minimum = 332192806 - 1 - 68
    print("Minimum plain T4-years for the nominal quota",
          minimum * plain * 1653856 / (365.25 * 86400))
    for skipped in (16, 20, 24, 32, 40, 48, 64):
        required = (2**(skipped - 1) + per_sign - 1) // per_sign
        print("Bits, necessary calls, microseconds per call",
              skipped, required, float(plain * 10**6 * skipped / required))


def lattice():
    maps = samples = primitive = underestimated = 0
    for a in (4, 8, 16):
        for m in range(1, 9):
            mod = a * m
            odd = m // (m & -m)
            phi = sum(gcd(t, odd) == 1 for t in range(odd))
            for b in range(a):
                if not (m % 2 or b % 2):
                    continue
                points = [(a * ell - b * u, u) for u in range(a) for ell in range(m)]
                allowed = [(w, u) for w, u in points if u % 2 and gcd(w, m) == 1]
                assert len(allowed) * 2 * odd == mod * phi
                primitive += len(allowed)
                for k in range(1, m + 1):
                    for c in range(a):
                        if not (k % 2 or c % 2):
                            continue
                        counts = Counter((k * w + m * c * u) % mod for w, u in points)
                        size = gcd(a * k, m * c - k * b, mod)
                        assert len(counts) * size == mod and set(counts.values()) == {size}
                        assert all(((k * w + m * c * u) % mod == 0) == ((k, c) == (m, b))
                                   for w, u in allowed)
                        maps += 1
                        samples += len(points)
                        underestimated += size != 1
    print("Maps, representatives, primitive placements, nonunit fibers",
          maps, samples, primitive, underestimated)


def trial_rank(a, d):
    """Compare the two sine signs by exact floors and eliminate over F2."""
    rotations = np.arange(1, a, 2, dtype=np.int64)[:, None]
    units = np.array([t for t in range(1, d) if gcd(t, d) == 1], dtype=np.int64)
    pivots = {}
    columns = {}
    ranks = []
    sufficient = 0
    for j in range(1, 13):
        for b in range(a):
            if not (b % 2 or j % 2):
                continue
            phase = b * d * rotations
            variation = a * j * units
            before = (phase + variation) // (a * d)
            after = (phase + 3 * variation) // (a * d)
            signs = (before ^ after) & 1
            signs ^= signs[:, :1].copy()
            column = int.from_bytes(np.packbits(signs).tobytes(), "little")
            columns[j, b] = column
            while column:
                pivot = column.bit_length()
                if pivot not in pivots:
                    pivots[pivot] = column
                    break
                column ^= pivots[pivot]
        ranks.append(len(pivots))
        # Enumerate the exact frequency union after cubing the reduced panel.
        frequencies = set(range(1, j + 1)) | set(range(3, 3 * j + 1, 3))
        # A subset can have a different top frequency. Open length three
        # supplies a unit on each side for either prime power.
        dense = True
        for m in frequencies:
            odd = m // (m & -m)
            phi = sum(gcd(t, odd) == 1 for t in range(odd))
            weight = sum(k * (a if k % 2 else a // 2) for k in frequencies if k <= m)
            if 4 * 3 * weight * odd >= d * phi:
                dense = False
                break
        if dense:
            assert ranks[-1] == len(columns)
            sufficient += 1
    if (a, d) == (16, 125):
        relation = [columns[1, b] for b in range(a)]
        relation.extend(columns[j, b] for j in (2, 4, 8) for b in range(1, a, 2))
        relation.append(columns[3, 0])
        result = 0
        for col in relation:
            result ^= col
        assert len(relation) == 41 and result == 0 and ranks[7] == 95
    return ranks, sufficient


def toggle_reduced(panel, j, b, a):
    if j % 2 == 0 and b % 2 == 0:
        toggle_reduced(panel, j // 2, b // 2, a)
        toggle_reduced(panel, j // 2, (b + a) // 2, a)
    else:
        panel.symmetric_difference_update({(j, b)})


def rank_checks():
    cases = 0
    for a in (8, 16):
        for d in (25, 125, 625, 3125, 49, 343, 2401):
            ranks, sufficient = trial_rank(a, d)
            cases += sufficient
            if d in (25, 125, 625, 3125):
                expected = {8: (33, 48, 48, 48), 16: (66, 95, 96, 96)}
                assert ranks[7] == expected[a][(25, 125, 625, 3125).index(d)]
            j = (d + a) // (a + 1)
            r = d - a * j
            assert 0 < abs(r) <= j or j < a
            panel = set()
            for b in range(a):
                toggle_reduced(panel, j, b, a)
            toggle_reduced(panel, abs(r), 0, a)
            assert r and (a * j + r) % d == 0
            # Compare actual powers at a small prime admitting both orders.
            p = 1 + 2 * a * d
            while not fmpz(p).is_prime():
                p += 2 * a * d
            x = next(pow(t, (p - 1) // d, p) for t in range(2, p)
                     if pow(t, (p - 1) // (5 if d % 5 == 0 else 7), p) != 1)
            rot = next(pow(t, (p - 1) // a, p) for t in range(2, p)
                       if pow(t, (p - 1) // 2, p) != 1)
            product = prod(1 - pow(rot, b, p) * pow(x, j, p) for b in range(a)) % p
            assert product == (1 - pow(x, -r, p)) % p
            assert mp.jacobi(product, p) == mp.jacobi(1 - pow(x, abs(r), p), p)
            print("A, D, ranks, guaranteed, J, r, terms", a, d, ranks, sufficient, j, r, len(panel))
    print("Guaranteed panels", cases)


def target_row(base):
    factors = (73, 137) if base == 10 else (160001,)
    assert all(fmpz(q).is_prime() for q in factors) and prod(factors) == base**4 + 1
    row = []
    for r in AXES:
        total = 0
        for q in factors:
            table = {pow(base, i, q): i for i in range(8)}
            total += table[pow(r, (q - 1) // 8, q)]
        row.append(total % 8)
    return tuple(row)


def small_scan(base, goal):
    n = base**4 + 1
    target = target_row(base)
    inverse = pow(target[1], -1, 8)
    patterns = Counter()
    fixed_matches = Counter()
    fixed_zeros = 0
    pairs = ((0, 1), (1, 1), (2, 1), (1, 2), (3, 2), (2, 2), (5, 1))
    fixed_x = -(3**((n - 1) // 1250))
    values = [1 - base**b * fixed_x**j for b, j in pairs[:5]]
    fixed_target = tuple(mp.jacobi(v, n) for v in values)
    tested = primitive = literal = zeros = 0
    for index in range(400000):
        p = n + 210 * (n - 1) * index
        if not mp.is_prime(p):
            continue
        tested += 1
        x = int(-mp.powmod(3, (p - 1) // 1250, p)) % p
        if pow(x, 125, p) == 1:
            continue
        primitive += 1
        rotation = pow(int(mp.powmod(3, (p - 1) // 8, p)), inverse, p)
        if not all(mp.powmod(r, (p - 1) // 8, p) == pow(rotation, power, p)
                   for r, power in zip(AXES, target, strict=True)):
            continue
        assert fmpz(p).is_prime() and pow(rotation, 4, p) == p - 1 and pow(x, 625, p) == 1
        literal += rotation == base
        signs = []
        for b, j in pairs:
            value = (1 - pow(rotation, b, p) * pow(x, j, p)) % p
            sign = int(mp.jacobi(value, p))
            assert sign % p == pow(value, (p - 1) // 2, p)
            signs.append(sign)
        zeros += int(0 in signs)
        assert signs[5] == signs[1] * signs[6]
        patterns[tuple(signs[:5])] += 1
        fixed = tuple(mp.jacobi(v, p) for v in values)
        fixed_zeros += 0 in fixed
        if fixed == fixed_target:
            fixed_matches[tuple(signs[:5])] += 1
        if sum(patterns.values()) == goal:
            break
    assert sum(patterns.values()) == goal and zeros == 0
    print("Base, target, positions, probable, primitive, matches, literal, patterns, min, max",
          base, target, index + 1, tested, primitive, goal, literal,
          len(patterns), min(patterns.values()), max(patterns.values()))
    print("Literal signs, zero rows, matching rows, distinct selected words",
          tuple(map(int, fixed_target)), fixed_zeros, sum(fixed_matches.values()), len(fixed_matches))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with ctx.workprec(128):
        physical()
    lattice()
    rank_checks()
    small_scan(10, 128)
    small_scan(20, 384)

"""Recover an unknown nontrivial square root of unity from coarse phase readings."""

from collections import Counter
from math import gcd, isqrt
from pathlib import Path
from random import Random
import json
import sys

from flint import arb, ctx, fmpz

from filter import cos_phase, salie_difference


def recover(n, read):
    """For exactly two different prime factors, read(t) approximates D(t) within 1/4."""
    bits = n.bit_length()
    for pos in range(bits + 1):
        anchor = 1 << pos
        if abs(read(anchor)) <= 1.25:
            break
    else:
        raise ArithmeticError("no anchor")

    # The sign of the sine is fixed by choosing one of the two opposite roots.
    # Octant numerators 1, 3, 5, 7 denote the centers of the four quadrants.
    estimate = 0
    scale = 4
    for j in reversed(range(bits + 1)):
        t = 1 << j
        cos_positive = read(t) >= 0
        sin_positive = read(t - anchor) >= read(t + anchor)
        center = 1 if cos_positive else 3
        if not sin_positive:
            center = 8 - center
        if j == bits:
            estimate = center
        else:
            # Both lifts have denominator 2*scale. Compare circular distances.
            target = center * (scale // 4)
            if scale // 2 < abs(target - estimate) < 3 * scale // 2:
                estimate += scale
        scale *= 2
    root = ((n*estimate + scale//2)//scale) % n
    factor = gcd(root-1, n)
    if not (root*root % n == 1 and 1 < factor < n):
        raise ArithmeticError("invalid phase reconstruction")
    return factor


def prime(bits, residue, rng):
    value = rng.randrange(1 << (bits-1), 1 << bits)
    value += (residue - value) % 4
    while not fmpz(value).is_prime():
        value += 4
    return value


def simulated(n, root, rng, noise, stats):
    def read(t):
        # Round down, round up, or approach the error bound on either side.
        value = 2*cos_phase(t*root, n)
        if noise == 0:
            noisy = (4*value).mid().floor() / 4
        elif noise == 1:
            noisy = (4*value).mid().ceil() / 4
        else:
            noisy = value + rng.choice([-1, 1])*(arb(1)/4 - arb(2)**-48)
        if not abs(noisy.mid()-value) < arb(1)/4:
            noisy = (4*value + arb("0.5")).mid().floor() / 4
        assert abs(noisy.mid()-value) < arb(1)/4
        stats["calls"] += 1
        return noisy.mid()
    return read


def small_controls():
    # Compare the actual Salié expression to the two-root formula. If a
    # frequency shares a proper factor with n, gcd already solves that branch.
    stats = Counter()
    for p in range(5, 60, 4):
        if not all(p % k for k in range(2, isqrt(p)+1)):
            continue
        for q in (7, 11, 19, 23, 31, 43):
            n = p*q
            cache = {}

            def read(t):
                t %= n
                if t == 0:
                    return 2
                if gcd(t, n) > 1:
                    raise StopIteration(gcd(t, n))
                if t not in cache:
                    difference = salie_difference(n, t)
                    assert difference.rad() < arb(2)**-60
                    cache[t] = (4*difference + arb("0.5")).mid().floor()/4
                return cache[t]

            try:
                factor = recover(n, read)
                stats["phase_decodes"] += 1
            except StopIteration as done:
                factor = done.value
                stats["frequency_factors"] += 1
            assert factor in (p, q)
            stats["direct_sums"] += len(cache)
    return dict(stats)


def controls():
    rng = Random(20596)
    stats = Counter()
    for bits in (8, 16, 32, 64, 128):
        for _ in range(8):
            p = prime(bits, 1, rng)
            q = prime(bits+2, 3, rng)
            for a, b in ((p, q), (p**2, q), (p, q**3)):
                n = a*b
                root = (2*a*pow(a, -1, b)-1) % n
                for noise in range(3):
                    divisor = recover(n, simulated(n, root, rng, noise, stats))
                    assert divisor in (a, b)
                    stats["decodes"] += 1
                stats["max_bits"] = max(stats["max_bits"], n.bit_length())
    return dict(stats)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use assertions, with --record only on first run")
    ctx.threads = 1
    ctx.prec = 192
    result = dict(direct=small_controls(), supplied_phases=controls())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result)

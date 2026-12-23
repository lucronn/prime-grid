"""Synchronized composite quartics with identical edge bits and trial residues."""

import resource
from itertools import product
from math import gcd, prod

from flint import ctx, fmpz

from grid_inspector_prune import CUTS, prime_list
from grid_inspector_union import ARCHIVE, VARIABLE, P

CUT = CUTS[-1]
WIDTH = 160


def pairs(primes, cutoff, count):
    first = [p for p in primes if p > cutoff and p % 3 == 1][:count]
    second = [p for p in primes if p > cutoff and p % 3 == 2][:count]
    assert len(first) == len(second) == count
    return list(zip(first, second, strict=True))


def center(q, exponent, retained):
    """Set the exact valuation at q of 1 + (8 * retained * center)^4."""
    assert fmpz(q).is_prime() and q % 8 == 1
    seed = 2
    while pow(seed, (q - 1) // 2, q) == 1:
        seed += 1
    modulus = q
    root = pow(seed, (q - 1) // 8, q)
    inverse = pow(4 * root**3, -1, q)
    for _ in range(exponent):
        error, remainder = divmod(root**4 + 1 - q**exponent, modulus)
        assert remainder == 0
        root -= modulus * (error * inverse % q)
        modulus *= q
        root %= modulus
    a = retained(modulus)
    c = root * pow(8 * a, -1, modulus) % modulus
    assert (1 + (8 * a * c) ** 4) % modulus == q**exponent
    return c, modulus


def setup(controls, retained):
    joint = 1
    anchor = 0
    moduli = []
    for p, q in controls:
        moduli.append(p**2 * q**3)
        for prime, exponent in ((p, 1), (q, 2)):
            c, modulus = center(prime, exponent, retained)
            anchor += joint * ((c - anchor) * pow(joint, -1, modulus) % modulus)
            joint *= modulus
    assert 0 <= anchor < joint == prod(moduli)
    units = []
    for m in moduli:
        other = joint // m
        units.append(other * pow(other, -1, m))
    return joint, anchor, units


def verify_lifts(controls, anchor, retained):
    for p, q in controls:
        m = p**2 * q**3
        base = 8 * retained(m) * anchor % m
        n = (1 + pow(base, 4, m)) % m
        assert n % (p**2) == p and n % (q**3) == q**2


def full_scale():
    primes = [p for p in prime_list(CUT + 25_000) if p % 8 == 1]
    controls = pairs(primes, CUT, WIDTH)
    assert prod(VARIABLE).bit_length() == 61_025
    assert len(ARCHIVE) < 2 ** (min(ARCHIVE) - 1)
    for keep, cutoff, leading, trailing in (
        (False, CUT, 42_000_000, 40_000_000),
        (True, 2**20, 17_000, 13_000),
    ):

        def retained(m, preserve=keep):
            return pow(2, P, m) - 1 if preserve else 1

        joint, anchor, units = setup(controls, retained)
        verify_lifts(controls, anchor, retained)
        assert joint.bit_length() == 16_901
        wheel = 3 * prod(p for p in primes if p <= cutoff)
        assert gcd(joint, wheel) == 1
        # Bound T*J^3 symbolically, without a prize-size power or residue.
        change_bits = (wheel * joint**3).bit_length() + trailing
        budget = sum(ARCHIVE) - (P if keep else 0)
        assert change_bits + leading + 6 < budget
        if keep:
            d_bits = 12 + 4 * (budget + 61_025 + 1)
            assert 16 * (7 + d_bits) < P - 1
        # All individual bit contrasts and several simultaneous changes.
        patterns = [1 << i for i in range(WIDTH)]
        patterns.extend([(1 << WIDTH) - 1, (4 ** (WIDTH // 2) - 1) // 3])
        for pattern in patterns:
            diff = sum(u for i, u in enumerate(units) if pattern >> i & 1) % joint
            support = prod(
                p**2 * q**3 for i, (p, q) in enumerate(controls) if pattern >> i & 1
            )
            assert (diff**2 - 1) % support == 0
        print(
            "Cutoff, leading and trailing bits, max perturbation bits",
            cutoff,
            leading,
            trailing,
            change_bits,
        )
    print(
        "Prime pairs, largest prime, modulus bits",
        len(controls),
        max(max(pair) for pair in controls),
        joint.bit_length(),
    )


def controls():
    primes = [p for p in prime_list(400) if p % 8 == 1]
    for s, index, k, odd in ((521, 107, 107, 775), (607, 89, 181, 51)):
        prime = (1 << s) - 1
        factor = ((1 << index) - 1) * (1 + ((17 * odd) << k))
        n = 1 + (8 * prime * factor) ** 4
        assert fmpz(prime).is_prime() and prime**8 > n
        assert pow(3, n - 1, n) == 1
        assert gcd(pow(3, (n - 1) // prime, n) - 1, n) == 1
        for count, keep, cutoff, leading, trailing in (
            (2, True, 17, 18, 8),
            (4, False, 41, 128, 128),
        ):
            a = prime if keep else 1
            c = factor if keep else factor * prime
            pair_list = pairs(primes, cutoff, count)
            joint, anchor, units = setup(pair_list, lambda m, scale=a: scale % m)
            step = (3 * prod(p for p in primes if p <= cutoff)) << trailing
            slope = (anchor - c) * pow(step, -1, joint) % joint
            shift = n.bit_length() - leading
            if n >> (shift - 1) & 1:
                slope -= joint
            assert slope and step * joint**3 * 2 ** (leading + 5) < c
            positions = [
                sum(u for j, u in enumerate(units) if z >> j & 1) % joint
                for z in range(1 << count)
            ]
            tested = 0
            for i, j in product(range(len(positions)), repeat=2):
                t = positions[i] - positions[j]
                updated = 1 + (8 * a * (c + step * slope * t**2)) ** 4
                assert updated >> shift == n >> shift and (updated - n) % step == 0
                if i == j:
                    assert updated == n
                    continue
                for bit, (p, q) in enumerate(pair_list):
                    if (i ^ j) >> bit & 1:
                        assert updated % (p * p) == p and updated % (q**3) == q**2
                assert not fmpz(updated).is_prime()
                tested += 1
            print(
                "Prime bits, retained P, ordered off-diagonals",
                n.bit_length(),
                keep,
                tested,
            )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.threads = 1
    full_scale()
    controls()

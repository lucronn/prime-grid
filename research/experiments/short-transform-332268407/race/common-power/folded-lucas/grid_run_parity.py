"""Exact state bounds for reading aggregate hits from the common layer power."""

from math import gcd, lcm, prod

from flint import ctx, fmpz

from grid_layers_series import LAYERS, annihilator
from proth_binary_interval import COUNT, LIMIT, POWER, offset


MIN_BITS = 332_192_815
HIGHER_SURVIVORS = 255_797_744  # grid_divisor_runs.md, layers 1 through 31


def window_bound(width, lost):
    overlap = sum((4**k * LIMIT - 5) // 3 for k in range(1, width))
    return (width * COUNT - lost) * MIN_BITS - 2 * overlap


def large_bounds():
    missing = (LAYERS - 1) * COUNT - HIGHER_SURVIVORS
    assert LIMIT == 6 * COUNT - 1 < 2**26
    assert 332_192_904 - MIN_BITS < POWER
    full, width = max((window_bound(w, 0), w) for w in range(1, LAYERS + 1))
    assert width == 14 and 2 * width < LAYERS
    masked = window_bound(width, missing // 2)
    assert full > 4_500_000_000_000_000 * 8
    assert masked > 4_410_000_000_000_000 * 8
    print("Window, omitted at most, full bits, masked bits", width, missing // 2, full, masked)


def exhaustive():
    """Find the first cyclic period by direct comparison, for three outputs."""
    samples = 0
    for labels in ((5, 7, 11), (25, 35, 49), (35, 55, 77),
                   (25, 85, 289), (41, 161), (125, 175, 245)):
        modulus = lcm(*labels)
        assert gcd(6, modulus) == 1
        parity, exists, checksum = bytearray(), bytearray(), bytearray()
        for index in range(modulus):
            value = annihilator(6 * index + 5, modulus, LAYERS)
            hits = [k + 1 for k, n in enumerate(labels) if value % n == 0]
            parity.append(len(hits) % 2)
            exists.append(bool(hits))
            checksum.append(sum(hits) % 5)
        for stream in (parity, exists, checksum):
            assert (stream + stream).find(stream, 1) == modulus
        samples += modulus
    print("Exhaustive inputs", samples)


def scaled():
    """Check actual common powers and every singleton on four reduced grids."""
    singletons = shared = primes = 0
    for size in (1, 2, 3, 4):
        factors = [a for a in range(1, 6 * size) if gcd(a, 6) == 1]
        h = lcm(*factors) ** 2
        m = (h.bit_length() + 65) | 1
        y = h << m
        layers = [
            [1 + (y << (2 * t)) // offset(j) for j in range(size)]
            for t in range(LAYERS)
        ]
        labels = [n for layer in layers for n in layer]
        modulus = 1
        for t, layer in enumerate(layers):
            block = prod(layer)
            assert block == lcm(*layer)
            overlap = gcd(block, modulus)
            shared += overlap > 1
            if t:
                bound = (4**t * (6 * size - 1) - 5) // 3
                assert overlap.bit_length() <= 2 * bound
            modulus = lcm(modulus, block)
        assert len(set(labels)) == len(labels)
        assert max(labels) < 2**(2*m)
        x = pow(fmpz(3), y // 2, fmpz(modulus))
        value = annihilator(x, modulus, LAYERS)
        oracle = [n for n in labels if fmpz(n).is_prime()]
        assert [n for n in labels if value % n == 0] == oracle
        primes += len(oracle)

        # Set x = n - 1 on all prime powers touching n and zero elsewhere.
        ring = fmpz(modulus)
        for n in labels:
            support = int(ring.gcd(pow(fmpz(n), modulus.bit_length(), ring)))
            rest = modulus // support
            x = rest * ((n - 1) * pow(rest, -1, support) % support)
            value = annihilator(fmpz(x), ring, LAYERS)
            assert value.gcd(ring) == n
            assert [other for other in labels if n % other == 0] == [n]
            singletons += 1
    assert shared
    print("Singletons, layers sharing factors, primes", singletons, shared, primes)


if __name__ == "__main__":
    ctx.threads = 1
    large_bounds()
    exhaustive()
    scaled()

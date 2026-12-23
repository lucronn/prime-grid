"""Construct the actual CRT constant and check the full-width Proth progression."""

from hashlib import sha256
from math import prod
from time import process_time

import gmpy2 as gmp
import numpy as np

from grid_parallel_pellgap import LABEL_PRIME, Q_BITS, M, R, T, special_congruences
from grid_parallel_pellmatch import END, HALF, assignments, primes

CHUNK = 4096


def coefficients():
    """Encode K + RQ as dQ modulo each assigned prime, using d=0 for the K=1 rules."""
    moduli, offsets = [], []
    for p, q, unused in assignments():
        moduli.extend([q, unused])
        offsets.extend([-p, np.full_like(unused, T - 2)])
    extras = list(special_congruences(R, 2 * T))
    moduli.append(np.array([q for _, q in extras], dtype=np.int32))
    offsets.append(np.array([d for d, _ in extras], dtype=np.int32))
    fixed = np.concatenate([np.array([3, LABEL_PRIME], np.int32), *primes(HALF, END)])
    moduli.append(fixed)
    offsets.append(np.zeros_like(fixed))
    return np.concatenate(moduli), np.concatenate(offsets)


def combine(a, b):
    """Add two CRT fractions with coprime denominators."""
    x, y = a
    u, v = b
    return x * v + y * u, y * v


def reduce_pairs(pairs):
    while len(pairs) > 1:
        pairs = [combine(a, b) for a, b in zip(pairs[::2], pairs[1::2])] + (
            pairs[-1:] if len(pairs) % 2 else []
        )
    return pairs[0]


def tree(moduli):
    """Keep the tree of chunk products, then expand just one chunk at a time."""
    levels = [moduli]
    while len(moduli) > 1:
        moduli = [a * b for a, b in zip(moduli[::2], moduli[1::2])] + (
            moduli[-1:] if len(moduli) % 2 else []
        )
        levels.append(moduli)
    return levels


def reduce_moduli(levels, number, squared=False):
    values = [number]
    for moduli in reversed(levels[:-1]):
        if squared:
            values = [values[i // 2] % (q * q) for i, q in enumerate(moduli)]
        else:
            values = [values[i // 2] % q for i, q in enumerate(moduli)]
    return values


def packets(moduli):
    for first in range(0, len(moduli), CHUNK):
        yield [gmp.mpz(p) for p in moduli[first : first + CHUNK].tolist()]


def lift(residue, period):
    """Choose the least nonnegative z with 1 + z*2^q congruent to the CRT residue."""
    inverse = gmp.mpz(1)
    width = 1
    while width < Q_BITS:
        width = min(2 * width, Q_BITS)
        error = gmp.f_mod_2exp(2 - gmp.f_mod_2exp(period, width) * inverse, width)
        inverse = gmp.f_mod_2exp(inverse * error, width)
    shift = gmp.f_mod_2exp((1 - residue) * inverse, Q_BITS)
    z, rem = divmod(residue - 1 + period * shift, gmp.mpz(1) << Q_BITS)
    assert rem == 0 and 0 <= z < period
    return 1 + (z << Q_BITS)


def build():
    start = process_time()
    moduli, offsets = coefficients()
    blocks = tree([tree(group)[-1][0] for group in packets(moduli)])
    small = gmp.primorial(T) // 6
    period = small * blocks[-1][0]
    extras = list(special_congruences(R, 2 * T))
    assert period == gmp.primorial(END) // 2 * LABEL_PRIME * prod(q for _, q in extras)
    print(
        "Moduli above the primary wheel plus 3, period bits, setup CPU",
        len(moduli),
        period.bit_length(),
        process_time() - start,
    )

    # Each leaf gives (period / q) mod q without one giant division per prime.
    parts = reduce_moduli(blocks, period, True)
    fractions = []
    for block, primes_here in enumerate(packets(moduli)):
        first = block * CHUNK
        remainders = reduce_moduli(tree(primes_here), parts[block], True)
        terms = []
        for q, remainder, d in zip(
            primes_here, remainders, offsets[first : first + CHUNK].tolist(), strict=True
        ):
            power = gmp.powmod(2, M, q)
            target = d * power if d else 1 + R * power
            weight = (target * gmp.invert(remainder // q, q)) % q
            terms.append((weight, q))
        fractions.append(reduce_pairs(terms))
    numerator, denominator = reduce_pairs(fractions)
    assert denominator == blocks[-1][0]
    power = gmp.mpz(1) << M
    residue = ((numerator % denominator) * small - R * power) % period
    print("CRT residue CPU", process_time() - start)
    k = lift(residue, period)
    assert 0 < k < power and (k - 1) % (3 * LABEL_PRIME << Q_BITS) == 0
    assert (k + R * power) % small == 0
    print("Built K, bits, CPU", k.bit_length(), process_time() - start)

    # Audit each assignment by forward residues, separately from recombination.
    parts = reduce_moduli(blocks, k)
    for block, primes_here in enumerate(packets(moduli)):
        first = block * CHUNK
        residues = reduce_moduli(tree(primes_here), parts[block])
        for q, value, d in zip(
            primes_here, residues, offsets[first : first + CHUNK].tolist(), strict=True
        ):
            expected = 1 if not d else (d - R) * pow(2, M, int(q))
            assert value == expected % int(q)
    first_hit = k + (2 + 3 * 25_221_999) * power
    assert first_hit % 100_663_439 == 0
    digest = sha256(k.to_bytes((k.bit_length() + 7) // 8, "little")).hexdigest()
    assert period.bit_length() == 148_239_116 and k.bit_length() == 328_239_115
    assert digest == "359c56629429b637c4b875d54a05e987d0b041804f800f3f6c31292e746d92c4"
    print("K little-endian digest", digest)
    print("All assignments and the first exclusion checked, CPU", process_time() - start)
    return k


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    build()

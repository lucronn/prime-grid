"""Test prescribed fourth-root witnesses with a shared power-residue table."""

import sys
from collections import Counter
from functools import lru_cache
from math import prod

from flint import ctx, fmpz, nmod_poly
from gmpy2 import jacobi, powmod

from grid_external_reuse import PATH, read_bases
from grid_parallel_pelldiskmiddensequarter import (
    covered,
    full_order_control,
    order_parts,
    produce,
    verify,
)

DEGREE = 2**24
ORDERS = (4, 8, 16, 32, 64, 128, 256, 512, 1024)


@lru_cache(None)
def cosets(residue, order):
    """Represent the Frobenius orbits of primitive roots in characteristic p."""
    length = 1
    while pow(residue, length, order) != 1:
        length *= 2
    orbit = {pow(residue, j, order) for j in range(length)}
    seen = set()
    representatives = []
    for a in range(1, order, 2):
        if a not in seen:
            representatives.append(a)
            seen.update(a * j % order for j in orbit)
    return length, representatives


def local_index(p, order, coefficient):
    """Return the exponent of the aggregate symbol in the chosen embedding."""
    if not coefficient:
        return 0
    length, representatives = cosets(p % order, order)
    degree = order // 2
    x = nmod_poly([0, 1], p)
    modulus = x**degree + 1
    value = nmod_poly([1], p)
    for a in representatives:
        term = (1 - coefficient * x**a).pow_mod(pow(a, -1, order), modulus)
        value = (value * term) % modulus
    symbol = value.pow_mod((p**length - 1) // order, modulus)
    index = symbol.degree()
    assert index >= 0
    sign = int(symbol[index])
    assert sign in (1, p - 1) and symbol == sign * x**index
    return index + degree * (sign == p - 1)


@lru_cache(None)
def shared_index(p, order):
    # Every tested polynomial divides B^4 - 3^4 at its argument.
    assert (2 * DEGREE // order) % 4 == 0
    assert (pow(3, DEGREE, p) + 1) % p != 0
    return local_index(p, order, pow(3, 2 * DEGREE // order, p))


def inputs(b):
    return b - 3, b + 3, b**2 - 9, b**2 + 9


def factors(y):
    return [(int(p), e) for p, e in fmpz(y).factor()]


def scan(bases):
    best_level = {b: 0 for b in bases}
    unresolved = set()
    remaining = []
    for j, name in enumerate(("B-3", "B+3", "B²-9", "B²+9")):
        candidates = {}
        for b in bases:
            y = inputs(b)[j]
            if jacobi(pow(3, DEGREE, y) + 1, y) == 1:
                candidates[b] = factors(y)
            else:
                best_level[b] = max(best_level[b], 1)
        counts = [len(candidates)]
        orders = ORDERS + (2048,) if j == 2 else ORDERS
        for order in orders:
            survivors = {}
            for b, fac in candidates.items():
                value = sum(e * shared_index(p, order) for p, e in fac) % order
                if value:
                    assert value == order // 2
                    best_level[b] = max(best_level[b], order.bit_length() - 1)
                else:
                    survivors[b] = fac
            candidates = survivors
            counts.append(len(candidates))
        print(name, counts, sorted(candidates))
        remaining.append(len(candidates))
        unresolved.update(candidates)
    assert remaining == [5, 9, 0, 10] and len(unresolved) == 24
    assert best_level[1088**2] == 5 and max(best_level.values()) == 11
    print("Shared table", shared_index.cache_info())
    print("Unresolved bases", len(unresolved), "1088² best level", best_level[1088**2])
    print(
        "Best exponent shifts",
        sorted(Counter(r - 1 for r in best_level.values()).items()),
    )


def controls():
    count = rejected = corrected = 0
    for b, length in ((278, 64), (614, 64), (892, 64), (898, 64), (46, 128)):
        assert full_order_control(b, length)
        degree = 4 * length
        n = b**degree + 1
        y = produce(b, length, 1)
        assert verify(b, length, y)
        assert powmod(y, (n - 1) // 128, n) == 1
        radical, parts = order_parts(b)
        base_exponent = b ** (3 * length) // (2 * prod(parts) // radical)
        values = {b + c for c in range(-11, 12, 2)} | set(inputs(b))
        for y in values:
            fac = factors(y)
            first = 1 if jacobi(y, n) == -1 else None
            for order in ORDERS[:6]:
                step = 2 * degree // order
                assert step % 4 == 0
                actual = powmod(y, (n - 1) // order, n)
                seed = 3 if y in inputs(b) else b
                assert pow(seed, step, y) == pow(b, step, y)
                index = sum(
                    e * local_index(p, order, pow(seed, step, p)) for p, e in fac
                )
                assert actual == pow(b, (-step * index) % (2 * degree), n)
                if first is None and index % order:
                    first = order.bit_length() - 1
                count += 1
            if y in inputs(b):
                assert not verify(b, length, y)
                rejected += 1
                assert first is not None
                adjusted = powmod(y, base_exponent >> (first - 1), n)
                assert verify(b, length, adjusted)
                corrected += 1
    print(
        "Reduced character checks, invalid raw, valid adjusted",
        count,
        rejected,
        corrected,
    )


def archive_bases():
    sys.path.insert(0, str(PATH.parent))
    import run as archive

    ordinary = archive.reference.history()[1]
    products = read_bases()[1]
    bases = set(ordinary) | products
    assert len(bases) == 6688 and all(
        b < 2**21 and covered(b, DEGREE // 4) for b in bases
    )
    return sorted(bases)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    scan(archive_bases())

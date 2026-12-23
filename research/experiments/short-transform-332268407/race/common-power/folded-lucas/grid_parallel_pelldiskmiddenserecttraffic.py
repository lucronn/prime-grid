"""Count the repeated information in full-width modular grid computations."""

from itertools import combinations, product
from math import lcm, prod
from random import Random

from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B

SCALE = 10**18
ALPHA = 1_584_962_500_721_156_182
LABEL_BITS = 332_192_812
DEPTH = LABEL_BITS - 97
YEAR = 8 * 320 * 10**9 * (365 * 86400 + 21600)


def displacement_sum(side):
    """Upper bound on the sum over displacements up to simultaneous sign."""
    d = side - 1
    triangular = d * (d + 1) // 2
    total = (SCALE + ALPHA) * side * triangular
    for y in range(1, side):
        k = min(d, ALPHA * y // SCALE)
        total += ALPHA * y * k + SCALE * (triangular - k * (k + 1) // 2)
    return (4 * total + SCALE - 1) // SCALE


def width(side, count):
    pair_cap = 4 * (SCALE + ALPHA) * (side - 1) * (count**2 // 4)
    return min(displacement_sum(side), (pair_cap + SCALE - 1) // SCALE)


def shift(u, v):
    return abs((16**u) * 81 ** max(0, v) - 81 ** max(0, -v))


def verify_displacements():
    for side in range(2, 41):
        directions = [
            (u, v) for u in range(side) for v in range(1 - side, side) if u or v > 0
        ]
        exact = sum(
            max(SCALE * u + ALPHA * max(0, v), ALPHA * max(0, -v))
            for u, v in directions
        )
        assert displacement_sum(side) == (4 * exact + SCALE - 1) // SCALE
    # Test every subset of the 3 by 3, then larger masks.
    rng = Random(571)
    cases = repeated = prime_count = entries = 0
    for a, b, side in [(4, 3, 3), (10, 5, 6), (20, 11, 8), (36, 19, 10)]:
        d = (3**b) << a
        positions = list(product(range(side), repeat=2))
        labels = [1 + d * 16**i * 81**j for i, j in positions]
        is_prime = [bool(fmpz(n).is_prime()) for n in labels]
        if side == 3:
            masks = range(1, 1 << len(labels))
        else:
            masks = [(1 << len(labels)) - 1] + [
                rng.getrandbits(len(labels)) for _ in range(32)
            ]
        for mask in masks:
            ids = [idx for idx in range(len(labels)) if mask >> idx & 1]
            selected = [labels[i] for i in ids]
            common = lcm(*selected)
            loss = prod(selected) // common
            deltas = {
                (positions[j][0] - positions[i][0], positions[j][1] - positions[i][1])
                for i, j in combinations(ids, 2)
            }
            distinct = prod(shift(u, v) for u, v in deltas)
            assert distinct % loss == 0
            assert loss.bit_length() - 1 <= width(side, len(selected))
            if loss > 1:
                repeated += 1
            seed = powmod(5, d // 6, common)
            for idx in ids:
                i, j = positions[idx]
                n = labels[idx]
                z = powmod(seed, 16**i * 81**j, n)
                assert z == pow(5, (n - 1) // 6, n)
                assert ((z * z - z + 1) % n == 0) == is_prime[idx]
                prime_count += int(is_prime[idx])
            cases += 1
            entries += len(ids)
    print(
        "masks, repeated, label decisions, prime occurrences",
        cases,
        repeated,
        entries,
        prime_count,
    )


def limits():
    ctx.prec = 160
    alpha = arb(3).log() / arb(2).log()
    assert ALPHA - 1 < alpha * SCALE < ALPHA
    assert LABEL_BITS - 2 < (A - 1) + (B - 1) * alpha < LABEL_BITS - 1
    assert A + B * alpha > LABEL_BITS
    print("displacement allowance", displacement_sum(SIDE))
    for k in (4_972_941, 5_997_837):
        loss = width(SIDE, k)
        bits = k * LABEL_BITS - loss
        print(
            "labels, bits, max loss percent, annual writes per component",
            k,
            bits,
            100 * loss / (k * LABEL_BITS),
            YEAR // bits,
        )
        for interval in (1, 64, 1024, 4096):
            print(
                "write interval and years", interval, bits * (DEPTH // interval) / YEAR
            )
    for k in (769, 770):
        workload = (k * LABEL_BITS - width(SIDE, k)) * DEPTH
        assert (workload > YEAR) == (k == 770)
        print("labels, years", k, workload / YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify_displacements()
    limits()

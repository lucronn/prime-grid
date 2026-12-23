"""One randomized low-degree sum over neighboring addresses of the folded row."""

import resource
from math import comb
from random import Random
from time import process_time

from flint import fmpz, fq_default_ctx

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_moments import column, moments
from grid_inspector_mersenne_subset import square_row

FIELD = fq_default_ctx(2, 50, "z")
INDEX_PRIME = 125_000_077


def random_weights(m, rng):
    return [FIELD([rng.getrandbits(1) for _ in range(50)]) for _ in range(m)]


def weight_sum(u, weights, degree):
    """Sum all nonempty elementary symmetric functions up to the degree cap."""
    coeff = [FIELD.one()] + [FIELD.zero()] * degree
    active = 0
    while u:
        index = (u & -u).bit_length() - 1
        u &= u - 1
        active = min(active + 1, degree)
        for k in range(active, 0, -1):
            coeff[k] += coeff[k - 1] * weights[index]
    return sum(coeff[1:], FIELD.zero())


def direct(p, weights, degree):
    """Stream the two signs without a row or a table of moment indices."""
    modulus = (1 << p) - 1
    upper_mask = (1 << len(weights)) - 1
    parity = 0
    score = FIELD.zero()
    for x in range(1, modulus // 2 + 1):
        r = x * x % modulus
        if not r:
            continue
        # The low three bits determine whether the increment changes the upper bits.
        parity ^= 1
        odd = r if r & 1 else modulus - r
        if odd & 7 == 7:
            u = (odd >> 3) & upper_mask
            score += weight_sum(u, weights, degree)
            score += weight_sum((u + 1) & upper_mask, weights, degree)
    if parity:
        score += weight_sum(upper_mask, weights, degree)
    return score


def active_indices(bits, h):
    """Explicit moments, used only for small independent checks."""
    jet = moments(bits, h)
    sign = (jet >> 1) & 1
    return [j for j in range(1, 1 << (h - 3)) if ((jet >> (8 * j - 1)) & 1) ^ sign]


def explicit(bits, h, weights, degree):
    total = FIELD.zero()
    for j in active_indices(bits, h):
        if j.bit_count() <= degree:
            term = FIELD.one()
            for i, z in enumerate(weights):
                if j >> i & 1:
                    term *= z
            total += term
    return total


def support_checks():
    """All even supports containing zero on 16 signed classes."""
    h = 7
    size = 1 << (h - 3)
    steps = [1 + 8 * i for i in range(size)]
    rows = [column(g if i % 2 == 0 else -g, h) for i, g in enumerate(steps)]
    checks = sharp = 0
    for support in range(1, 1 << size, 2):
        count = support.bit_count()
        if count & 1:
            continue
        # Add the columns, independently varying signs and a top lift.
        bits = 0
        for t, row in enumerate(rows):
            if support >> t & 1:
                bits ^= row
        if support & 2:
            bits ^= (1 << (1 << h)) - 1
        first = active_indices(bits, h)[0]
        transformed = moments(support, h - 3)
        assert first == (transformed & -transformed).bit_length() - 1
        assert 1 << first.bit_count() <= count
        sharp += (1 << first.bit_count()) == count
        checks += 1
    print("Support checks, exact weight equalities", checks, sharp)


def degree_controls():
    """A support on all submasks of a leading block needs the full degree."""
    checks = 0
    for h in range(5, 11):
        size = 1 << (h - 3)
        for degree in range(1, h - 2):
            stride = size >> degree
            bits = 0
            for t in range(0, size, stride):
                bits ^= column(1 + 8 * t, h)
            assert active_indices(bits, h) == [size - stride]
            checks += 1
    print("Sharp degree controls", checks)


def small():
    rng = Random(81473)
    checks = 0
    for p in range(9, 20, 2):
        modulus = (1 << p) - 1
        prime = bool(fmpz(modulus).is_prime())
        assert prime == bool(ll(p))
        row = square_row(modulus)
        for h in sorted({depth(p), min(13, p - 1)}):
            m = h - 3
            weights = random_weights(m, rng)
            # Each contributing prime power comes from a prime at least seven.
            degree = min(m, (1 + p // 2).bit_length() - 1)
            bins = fold_bins(row, p, h)
            expected = explicit(bins, h, weights, degree)
            start = process_time()
            result = direct(p, weights, degree)
            elapsed = process_time() - start
            assert result == expected
            assert bool(result == 0) == prime
            print(
                "p, h, degree, pass, direct ms",
                p,
                h,
                degree,
                prime,
                round(1000 * elapsed, 3),
            )
            checks += 1
    print("Neighbor and moment comparisons", checks)


def compact_check():
    """Compare 22 power-sum coordinates with literal products of the weights."""
    assert fmpz(INDEX_PRIME).is_prime() and INDEX_PRIME > depth(500000117) - 3
    field = fq_default_ctx(2, 82, "z")
    rng = Random(94001)
    seeds = [field([rng.getrandbits(1) for _ in range(82)]) for _ in range(22)]
    positions = (1, 2, 3, 9, 23, 401, 71003, 83048205, 83606097, 125000027)
    exponents = [[pow(i, k, INDEX_PRIME) for k in range(1, 23)] for i in positions]
    weights = []
    for powers in exponents:
        weight = field.one()
        for seed, power in zip(seeds, powers, strict=True):
            weight *= seed**power
        weights.append(weight)
    seen = set()
    for mask in range(1 << len(positions)):
        selected = [i for i in range(len(positions)) if mask >> i & 1]
        powers = tuple(sum(exponents[i][k] for i in selected) for k in range(22))
        assert powers not in seen
        seen.add(powers)
        actual = field.one()
        for i in selected:
            actual *= weights[i]
        expected = field.one()
        for seed, power in zip(seeds, powers, strict=True):
            expected *= seed**power
        assert expected == actual
    degree = 22**2 * (INDEX_PRIME - 1)
    union = degree * 2_032_620 / int(field.order())
    assert union < 2.55e-8
    print(
        "Compact comparisons, degree, union, discovery floor",
        len(seen),
        degree,
        union,
        0.500000124861 - union,
    )


def target():
    for p in (332192831, 332237683, 334424399, 500000117):
        m = depth(p) - 3
        degree = (1 + p // 76).bit_length() - 1
        assert degree == 22
        terms = sum(comb(m, k) for k in range(1, degree + 1))
        print(
            "p, variables, degree, possible terms, packed bytes",
            p,
            m,
            degree,
            float(terms),
            (m * 50 + 7) // 8,
        )
    bound = 22 * 2_032_620 / int(FIELD.order())
    assert bound < 4e-8
    print("Campaign union, modeled discovery floor", bound, 0.500000124861 - bound)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
    start = process_time()
    support_checks()
    degree_controls()
    small()
    target()
    compact_check()
    print("CPU seconds", process_time() - start)

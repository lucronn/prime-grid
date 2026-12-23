"""Three-state neighbor screen, folded square blocks and digit-cut rank checks."""

import resource
from math import prod
from random import Random
from time import process_time

from flint import fmpz, fq_default_ctx

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_neighbors import INDEX_PRIME, active_indices
from grid_inspector_mersenne_subset import square_row
from principal_mersenne_parity_blocks import thresholds
from proth_diffusion_auxtrace import rank


def seeds(field, bits, count, rng):
    return [field([rng.getrandbits(1) for _ in range(bits)]) for _ in range(count)]


def compressed(i, values):
    """One-based position, one degree marker, then 22 power-sum coordinates."""
    result = values[0]
    for k, value in enumerate(values[1:], 1):
        result = result * value ** pow(i, k, INDEX_PRIME)
    return result


def neighbors(u, weights):
    """Compute P(u)+P((u+1) mod L) with a two-register carry transition."""
    total = carry = weights[0] ** 0
    for w in weights:
        if u & 1:
            total *= w
        else:
            total += w * carry
            carry = 0
        u >>= 1
    return total + carry


def direct(p, weights):
    modulus = (1 << p) - 1
    mask = (1 << len(weights)) - 1
    score = 0
    parity = 0
    for x in range(1, modulus // 2 + 1):
        square = x * x % modulus
        if square:
            parity ^= 1
            odd = square if square & 1 else modulus - square
            if odd & 7 == 7:
                score += neighbors((odd >> 3) & mask, weights)
    if parity:
        score += 1 + prod(weights)
    return score


def block_bins(p, h):
    """Read the odd correction and just the dyadic bins ending in 111."""
    width = 1 << h
    starts = range(7, width, 8)
    endpoints = {width // 2, *starts, *(a + 1 for a in starts if a + 1 < width)}
    ends = sorted(endpoints)
    counts = thresholds(p, [(b, h) for b in ends])
    prefix = {b: (count + 1) & 1 for b, count in zip(ends, counts, strict=True)}
    prefix[width] = 1
    return prefix[width // 2] ^ 1, [prefix[a] ^ prefix[a + 1] for a in starts]


def from_blocks(bins, weights):
    odd, selected = bins
    score = 1 + prod(weights) if odd else 0
    for u, active in enumerate(selected):
        if active:
            score += neighbors(u, weights)
    return score


def comparison():
    rng = Random(813740)
    independent = fq_default_ctx(2, 72, "z")
    compact = fq_default_ctx(2, 104, "v")
    seed = seeds(compact, 104, 23, rng)
    checks = 0
    for p in range(9, 20, 2):
        modulus = (1 << p) - 1
        row = square_row(modulus)
        prime = bool(fmpz(modulus).is_prime())
        assert prime == bool(ll(p))
        h = depth(p)
        m = h - 3
        start = process_time()
        bins = block_bins(p, h)
        block_ms = 1000 * (process_time() - start)
        folded = fold_bins(row, p, h)
        assert bins[0] == sum(folded >> i & 1 for i in range(1, 1 << h, 2)) % 2
        assert bins[1] == [folded >> i & 1 for i in range(7, 1 << h, 8)]
        active = active_indices(folded, h)
        for z in (
            seeds(independent, 72, m, rng),
            [compressed(i, seed) for i in range(1, m + 1)],
        ):
            weights = [1 + value for value in z]
            expected = sum(
                prod(value for i, value in enumerate(z) if j >> i & 1) for j in active
            )
            assert (expected == 0) == prime
            assert from_blocks(bins, weights) == expected
            start = process_time()
            assert direct(p, weights) == expected
            direct_ms = 1000 * (process_time() - start)
            checks += 1
        print(
            "p, h, block bin ms, last direct ms",
            p,
            h,
            round(block_ms, 3),
            round(direct_ms, 3),
        )
    for m in (5, 9, 12):
        weights = [1 + compressed(i, seed) for i in range(1, m + 1)]
        table = [
            prod(w for i, w in enumerate(weights) if u >> i & 1) for u in range(1 << m)
        ]
        for u, value in enumerate(table):
            assert neighbors(u, weights) == value + table[(u + 1) % len(table)]
    print("Two field constructions vs folded moments", checks)


def cut_ranks():
    checks = 0
    for m in range(3, 11):
        h = m + 3
        size = 1 << m
        z_mask = (size >> 1) + 1
        group = [pow(5, i, size) for i in range(size // 4)]
        for p in (4 * h - 3, 4 * h - 1):
            modulus = (1 << p) - 1
            rows = []
            for a in group:
                row = 0
                for i, b in enumerate(group):
                    x = (a << h) + (b << (p - h + 2))
                    assert 1 <= x <= modulus // 2
                    odd = modulus - x * x % modulus
                    assert 0 < odd < modulus and odd & 7 == 7
                    u = (odd >> 3) % size
                    # At z_0=z_top=1 alone, P(v) is the indicator v & z_mask == 0.
                    bit = 1 ^ int(u & z_mask == 0) ^ int(((u + 1) % size) & z_mask == 0)
                    assert bit == int(a * b % size < size // 2)
                    row |= bit << i
                    checks += 1
                rows.append(row)
            assert rank(rows) == 1 + size // 8
            assert rank(row ^ rows[0] for row in rows) == size // 8
    print("Signed-pair cells and maximum cut rank", checks, rank(rows))


def target():
    m = depth(500_000_117) - 3
    for degree, bits in ((22, 50), (m, 72), (m * (1 + 22 * (INDEX_PRIME - 1)), 104)):
        union = degree * 2_032_620 / 2**bits
        assert union < 6e-8
        print(
            "Degree, field bits, campaign bound, rank exception",
            degree,
            bits,
            union,
            2 * degree / 2**bits,
        )
    for p in (332_192_831, 334_424_399, 500_000_117):
        h = depth(p)
        print(
            "p, log2 rank floor, log2 block-bin pairs", p, h - 7, p - 1 - p // 3 + h - 3
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    start = process_time()
    comparison()
    cut_ranks()
    target()
    print("CPU seconds", process_time() - start)

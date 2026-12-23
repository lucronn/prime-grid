"""Finite harmonic sieve and pooled sampling for eight simultaneous prime-grid norms."""

from math import comb, isqrt, prod

import numpy as np
from flint import arb, ctx

from grid_sphere_aligned import HIGH, LIMIT, LOW, RESIDUE_BITS, START_BITS, WIDTH
from grid_sphere_plain import wheel_product

ODD = (7, 11, 19, 43, 67, 163)
FORMS = (1, 2, *ODD)
GROUP = 1 << len(FORMS)
CUTOFF_BITS = 104_680_000
SCALE = 1 << 48
SMOOTH_LIMIT = 4 * LIMIT


def signatures(smooth=False):
    """Integral harmonic bins and local factors used in the product of L-values."""
    primes = np.ones(LIMIT // 2, dtype=bool)
    primes[0] = False
    for p in range(3, isqrt(LIMIT) + 1, 2):
        if primes[p // 2]:
            primes[p * p // 2 :: p] = False
    assert primes.sum() + 1 == 564_163
    tables = {}
    for p in ODD:
        table = np.ones(p, dtype=np.int64)
        table[np.arange(1, p) ** 2 % p] = 0
        tables[p] = table

    # Keep every split factor, and enough inert square factors for a tight bound.
    bins = np.zeros(GROUP, dtype=np.int64)
    split = []
    other = []
    block = 1 << 16
    end = SMOOTH_LIMIT if smooth else LIMIT
    scale = end**2 if smooth else SCALE
    assert scale * 20 < 1 << 63 and end % (2 * block) == 0
    for start in range(0, end // 2, block):
        n = 2 * np.arange(start, start + block) + 1
        codes = (n % 4 == 3).astype(np.int64) + 2 * np.isin(n % 8, [5, 7])
        units = np.ones(block, dtype=bool)
        for j, (p, table) in enumerate(tables.items(), 2):
            r = n % p
            units &= r != 0
            codes += table[r] << j
        weights = scale // n
        if smooth:
            weights -= n
        np.add.at(bins, codes[units], weights[units])
        if start >= len(primes):
            continue
        keep = primes[start : start + block] & units
        split.extend(n[keep & (codes == 0)].tolist())
        other.extend(n[keep & (codes != 0) & (n < 65536)].tolist())
    assert len(split) == 2003
    return bins.tolist(), split, other


def character_sums(bins):
    """Return the signed sum, primitive conductor and number of removed primes."""
    for j in range(1, GROUP):
        # The first two characters have conductors 4 and 8. Their product has 8.
        conductor = (1, 4, 8, 8)[j % 4] * prod(
            p for i, p in enumerate(ODD, 2) if j & (1 << i)
        )
        extra = sum(conductor % p != 0 for p in (2, *ODD))
        partial = sum((-1) ** ((j & i).bit_count()) * b for i, b in enumerate(bins))
        yield partial, conductor, extra


def local_product(split, other):
    """Included factors at s=1 for the product of all characters."""
    correction = arb(1)
    for p in (2, *ODD):
        correction *= 1 - arb(1) / p
    for p in split:
        correction *= (1 - arb(1) / p) ** GROUP
    for p in other:
        correction *= (1 - arb(1) / (p * p)) ** (GROUP // 2)
    return correction


def split_bound(log_z):
    """Upper bound for the Rankin-weighted Euler product over totally split primes."""
    bins, split, other = signatures()
    delta = 1 / (GROUP * log_z)
    assert arb(LIMIT).log() * (1 + arb(LIMIT).log()) < 300
    rounding = arb(LIMIT) / (2 * SCALE)
    upper = 1 + 1 / delta
    for partial, conductor, extra in character_sums(bins):
        error = arb(conductor).sqrt() * (1 + arb(conductor).log()) * (1 << extra)
        value = arb(partial) / SCALE + rounding + 300 * delta + error / LIMIT
        assert value > 0
        upper *= value
    correction = local_product(split, other)
    return (upper * correction).root(GROUP) * (300 * delta + arb(1) / GROUP).exp()


def check_sampling(lines, tests, linear, cost, divisor, prime_low, mean):
    """Prove a pointwise minorant of the success probability without replacement."""
    assert linear**2 < 4 * 91 * cost * 38
    for m in range(38):
        size = min(m, tests)
        total = comb(m, size)
        for z in range(m + 1):
            favorable = total - comb(m - z, size)
            assert favorable * divisor >= total * (linear * z - 91 * z**2 - cost * m)
    return (
        linear * lines * prime_low - 91 * lines * (lines + 1) - cost * lines * mean
    ) / divisor


def bounds():
    ctx.prec = 160
    _, _, wheel = wheel_product(LIMIT)
    log_z = CUTOFF_BITS * arb(2).log()
    split = split_bound(log_z)
    print("Split factor with Rankin weight", split)
    assert split < arb("1.105")
    assert WIDTH < LIMIT
    assert 2 * CUTOFF_BITS + 23 < RESIDUE_BITS + START_BITS - 1 - 4000
    mean = WIDTH * wheel * split / log_z + arb(2) ** -4000
    print("Joint support mean ceiling", mean)
    assert mean < arb("3.504")
    # Conditional prime moments from the aligned progression estimate.
    low = arb("28.3950646877") / (HIGH * arb(2).log())
    high = arb("28.3950646982") / (LOW * arb(2).log())
    assert WIDTH * low - arb(2) ** -100 > arb(".9999998")
    assert WIDTH * high + arb(2) ** -100 < 1
    assert WIDTH * high * (1 + (WIDTH - 1) * high) + arb(2) ** -100 < 2
    for lines, tests, linear, cost, divisor, floor in [
        (3, 3, 879, 60, 1820, ".502"),
        (2, 4, 670, 33, 1092, ".515"),
    ]:
        bound = check_sampling(
            lines, tests, linear, cost, divisor, arb(".9999998"), arb("3.504")
        )
        print("Lines, samples, conditional probability floor", lines, tests, bound)
        assert bound > arb(floor)


def select(pools, tests, sample):
    """Sample occurrences uniformly without replacement across the supplied lines."""
    positions = [(j, i) for j, row in enumerate(pools) for i in row]
    return sample(positions, min(tests, len(positions)))


if __name__ == "__main__":
    bounds()

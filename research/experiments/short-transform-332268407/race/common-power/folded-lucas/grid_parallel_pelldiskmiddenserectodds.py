"""Prime selection by overlapping binary parity tests, with an exact sieve bound."""

from math import factorial, gcd, sqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import primorial

WIDTH = 166_096_402
SHIFT = WIDTH + 4
CASES = (
    # degree, equations, inverse transition loss, log2 sieve level
    (1, 4096, 6, 4_150_000),
    (2, 768, 42, 325_000),
    (3, 256, 172, 80_000),
    (4, 64, 699, 19_000),
    (5, 20, 2820, 4900),
)


def budget(degree, equations, loss, level):
    log2 = arb(2).log()
    pi = arb.pi()
    assert (WIDTH + SHIFT) * log2 + arb(6).log() > 100_000_000 * arb(10).log()
    assert (WIDTH + SHIFT) * log2 + arb(12).log() < 100_000_001 * arb(10).log()
    assert (5 * pi / 32).cos() ** 6 < arb(1) / 2
    assert ((pi / 8).cos() * (3 * pi / 16).cos()) ** 3 < arb(1) / 2
    if degree == 1:
        penalty, overhead = arb(5) / 6, 1160
        split = 200_000
        assert loss == 6 and 3**729 < 2**1160
    else:
        penalty, overhead = arb(1) / 2, 7
        split = WIDTH // (40 * loss)
        vertices = 2 ** (degree + 1)
        assert (1 - arb(1) / vertices) ** loss < arb(2) ** -vertices
        assert 3**4 < 2**7

    def transition(blocks):
        return (-blocks * log2 / loss).exp()

    # Pointwise upper bounds on the binary logarithm of one dyadic bin.
    assert 8 * split < 2**21 and (loss == 6 or penalty + arb(1) / loss < 1)
    assert 2 * split * transition(WIDTH // (2 * split)) < arb(1) / 2
    overhead += degree * equations
    short = overhead + 1 + 21 - 2 * (penalty * WIDTH / (2 * loss)).sqrt()
    blocks = WIDTH // (4 * level)
    rate = 2 * (1 + transition(blocks)).log() / log2
    assert rate < penalty
    long = overhead + 2 - (penalty - rate) * split

    log_z = level * log2
    cost = (2 * level * (1 + log_z) ** 3).log() / log2
    assert short + cost < -50 and long + cost < -50 and 28 * 64 < level
    log_cutoff = 28 * log2
    upper = arb.const_euler().exp() * (log_cutoff + arb("0.2") / log_cutoff)
    assert upper < 35 and upper.log() < 4
    assert 4**64 * 2**160 < factorial(64)
    lower_screen = 3 / upper - arb(2) ** -49
    prime = 1 / (log_z / 3 - 1) + arb(2) ** -50
    conditional = prime / lower_screen
    assert lower_screen > arb("0.08674124")
    print(
        degree,
        split,
        (short + cost).str(8),
        (long + cost).str(8),
        conditional.str(12),
        (14 * conditional).str(12),
    )


def residue_checks():
    """Count all 768-bit words by syndrome and ordinary residue."""
    width, rank = 768, 3
    rng = Random(271828)
    columns = [1 << j for j in range(rank)]
    columns.extend(rng.randrange(1 << rank) for _ in range(width - rank))
    total = 1 << (width - rank)
    checks = 0
    for modulus in (3, 5, 7, 9, 11, 13, 15, 17, 19, 27, 31, 45, 63):
        counts = [[0] * modulus for _ in range(1 << rank)]
        counts[0][0] = 1
        step = 1
        for column in columns:
            new = []
            for syndrome, row in enumerate(counts):
                neighbor = counts[syndrome ^ column]
                rotated = neighbor[-step:] + neighbor[:-step]
                new.append([a + b for a, b in zip(row, rotated, strict=True)])
            counts = new
            step = step * 2 % modulus
        bits = modulus.bit_length()
        factor = (-(width // bits) * arb(2).log() / 6).exp()
        bound = 2 ** (rank + 1) * ((1 + factor) ** (bits - 1) - 1)
        for row in counts:
            assert sum(row) == total
            delta = max(abs(modulus * c - total) for c in row)
            assert arb(delta) / total < bound
            checks += 1
    print("Exact 768-bit syndrome and modulus checks", checks)


def walsh(values):
    result = values.copy()
    half = 1
    while half < len(result):
        blocks = result.reshape(-1, 2 * half)
        left = blocks[:, :half].copy()
        right = blocks[:, half:].copy()
        blocks[:, :half] = left + right
        blocks[:, half:] = left - right
        half *= 2
    return result


def labels(shift, size):
    wheel = int(primorial(31))
    live = np.zeros(size, dtype=np.int32)
    prime = np.zeros(size, dtype=np.int32)
    for x in range(size):
        n = 1 + ((6 * (size + x) + 1) << shift)
        assert n % 12 == 5 and 6 * (size + x) + 1 < 1 << shift
        if gcd(n, wheel) > 1:
            continue
        live[x] = 1
        prime[x] = fmpz(n).is_prime()
        assert prime[x] == (pow(3, (n - 1) // 2, n) == n - 1)
    return live, prime


def optimize(live, primes, u, v):
    """Search each affine subset of codimension two exactly once."""

    def four_counts(transform, s, t):
        return (
            transform[0]
            + s * transform[u]
            + t * transform[v]
            + s * t * transform[u ^ v]
        )

    fw = walsh(live)
    fp = walsh(primes)
    best_num, best_den = -1, 1
    winner = None
    for s in (1, -1):
        for t in (1, -1):
            num = four_counts(fp, s, t)
            den = four_counts(fw, s, t)
            assert np.all(den > 0)
            idx = np.argmax(num / den)
            if num[idx] * best_den > den[idx] * best_num:
                best_num, best_den = int(num[idx]), int(den[idx])
                winner = int(u[idx]), int(v[idx]), s, t
    a, b, s, t = winner
    selected = np.array(
        [
            (-1) ** (x & a).bit_count() == s and (-1) ** (x & b).bit_count() == t
            for x in range(len(live))
        ]
    )
    assert 4 * sum(primes[selected]) == best_num
    assert 4 * sum(live[selected]) == best_den
    return selected


def transfer(degree):
    size = 1024
    u, v = np.triu_indices(size, 1)
    unique = v < (u ^ v)
    u, v = u[unique], v[unique]
    assert 6 * len(u) == (size - 1) * (size - 2)
    order = np.arange(size)
    if degree > 1:
        # y_i = x_i XOR the product of its degree preceding bits.
        lower = np.full(size, size - 1)
        for offset in range(1, degree + 1):
            lower &= np.arange(size) << offset
        order = np.argsort(np.arange(size) ^ lower)
        assert np.unique(np.arange(size) ^ lower).size == size
    print("Degree, distinct slices per training panel", degree, 4 * len(u))
    totals = np.zeros((2, 4), dtype=np.int64)
    expected = [0.0, 0.0]
    variance = 0.0
    for shift in range(14, 78, 4):
        train = labels(shift, size)
        chosen = optimize(train[0][order], train[1][order], u, v)
        selected = order[chosen]
        for i, (live, prime) in enumerate((train, labels(shift + 2, size))):
            count = live[selected].sum()
            totals[i] += live.sum(), prime.sum(), count, prime[selected].sum()
            expected[i] += count * prime.sum() / live.sum()
            if i == 1:
                fraction = prime.sum() / live.sum()
                finite = (live.sum() - count) / (live.sum() - 1)
                variance += count * fraction * (1 - fraction) * finite
    print("Survivors, primes, selected survivors, selected primes, matched expectation")
    for row, baseline in zip(totals, expected, strict=True):
        print(row.tolist(), round(baseline, 4), "ratio", round(row[-1] / baseline, 5))
    print("Held-out matched standard deviation", round(sqrt(variance), 5))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    print("Degree, split, log2 error bounds, prime fraction, 14-draw ceiling")
    for settings in CASES:
        budget(*settings)
    residue_checks()
    for degree in range(1, 6):
        transfer(degree)
    print("CPU seconds", round(process_time() - start, 3))

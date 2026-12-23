"""Verify a reveal of the 2,3 components above the common sieve."""

import resource
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, gcd, log, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectsign import MASK, ROWS, A, D, M

COLUMNS = [s for s in range(18, 36) if s % 5]
PRIME_ROWS = [q for q in range(36, 72) if fmpz(q).is_prime()]
PAIRS = [
    (12 * k + 1, k) for k in range(1, 8192 // 12 + 1) if fmpz(12 * k + 1).is_prime()
]
CAP = 512
NOPEN = 4_734_622
K = (2**40 - 1) // M


def roots(a, p, k):
    if a % p == 0:
        return 0
    z = pow(a, 2 * k, p)
    if pow(z, 3, p) != (-1) ** k % p or (pow(z, 2, p) == 1) != (k % 3 == 0):
        return 0
    return 2 if k % 3 == 0 else 1


def reduced_strip():
    residual = []
    for p, k in PAIRS:
        if p <= CAP:
            continue
        j = k
        for ell in (2, 3):
            while j % ell == 0:
                j //= ell
        if j > 1 and j != k:
            residual.append((p, k, j))
    return residual


def panel():
    # Keep the 169 coefficients beyond the initial 160 for this comparison.
    controls = [
        c
        for c in range(257, 8192)
        if fmpz(c).is_prime()
        and pow(c << 164, 2, 5) == 4
        and roots(c << 164, 13, 1) == 0
    ]
    assert len(controls) == 329
    cutoff = prod(p for p, k in PAIRS if p <= CAP)
    inverse = prod(p / (p - 1) for p in range(2, CAP + 1) if fmpz(p).is_prime())
    extra = reduced_strip()
    print("Holdout", controls[160], controls[-1], len(extra))
    values = [s * q for s in COLUMNS for q in PRIME_ROWS]
    assert len(set(values)) == len(values) == 126
    assert 2 * (8192 * max(values) ** 6) ** 2 < 2**164
    moduli = np.array([p for p, k, j in extra], dtype=np.int64)
    ordinary = np.array([k for p, k, j in extra], dtype=np.int64)
    residual = np.array([j for p, k, j in extra], dtype=np.int64)
    v_roots = np.array(
        [[pow(v, 12 * j, p) for p, k, j in extra] for v in values], dtype=np.int64
    )
    score_losses = np.log1p(-1 / residual)
    selection = []
    occupancy = []
    for c in controls[160:]:
        a = c << 164
        x = [pow(a * v**6, 2) for v in values]
        numbers = [z * z - z + 1 for z in x]
        live = [i for i, n in enumerate(numbers) if gcd(n, cutoff) == 1]
        if not live:
            occupancy.append((0, 0, 0))
            continue
        h = np.array([roots(a, p, k) for p, k, j in extra])
        coeff = np.array([pow(a, 2 * j, p) for p, k, j in extra])
        y = coeff * v_roots[live] % moduli
        compatible = (y * y - y + 1) % moduli == 0
        assert not np.any(compatible[:, h == 0])
        weight = np.exp(compatible @ score_losses - np.log1p(-h / ordinary).sum())
        # Enumerate all primitive sixth roots independently on the first panel.
        if c == controls[160]:
            for t, (p, k, j) in enumerate(extra):
                sixth = [r for r in range(p) if (r * r - r + 1) % p == 0]
                assert h[t] == sum(pow(r, k, p) == pow(a, 2 * k, p) for r in sixth)
                for i, ix in enumerate(live):
                    observed = sum(pow(r, j, p) == pow(x[ix], j, p) for r in sixth)
                    assert observed == int(compatible[i, t])
        rates = [inverse / log(numbers[i]) for i in live]
        successes = []
        for rank, i in enumerate(live):
            n = numbers[i]
            prime = powmod(5, (n - 1) // 2, n) == n - 1
            if prime:
                # Different witness and exact sign using Python's integer powering.
                witness = next(w for w in range(7, 500) if fmpz(w).jacobi(n) == -1)
                assert pow(witness, (n - 1) // 2, n) == n - 1
            successes.append(int(prime))
            selection.append((weight[rank], c, values[i], rates[rank], int(prime)))
        occupancy.append(
            (
                int(any(successes)),
                1 - prod(1 - r for r in rates),
                1 - prod(1 - r * z for r, z in zip(rates, weight, strict=True)),
            )
        )
    print("Occupancy", np.sum(occupancy, axis=0))
    selection.sort(key=lambda row: (-row[0], row[1], row[2]))
    assert len(selection) == 12691 and sum(row[0] for row in occupancy) == 121
    assert len(extra) == 140
    for size, expect in ((12691, 221), (6345, 119), (1269, 27)):
        group = selection[:size]
        base = sum(r for z, c, v, r, hit in group)
        forecast = sum(r * z for z, c, v, r, hit in group)
        actual = sum(hit for z, c, v, r, hit in group)
        assert actual == expect
        print(
            "Selected",
            size,
            "actual",
            actual,
            "base",
            base,
            "weighted",
            forecast,
            "lift",
            actual / size * len(selection) / sum(row[-1] for row in selection),
        )
    print(
        "Hit count",
        sum(row[-1] for row in selection),
        "maximum weight",
        selection[0][0],
    )


def survival_error(count, r_max, cutoff):
    # Ratios of distinct columns can be exact squares, cubes or fourth powers.
    assert 8**5 > 11999 and 7**5 >= 2 * 6**5
    # At most 33 square partners and 5 cube partners in this interval.
    assert 110**2 > 12000 and 77**2 < 6000 and 23**3 > 12000 and 18**3 < 6000
    mass = count * r_max
    assert mass < Fraction(103, 100)
    joint = Fraction(16, cutoff) * Fraction(cutoff + 1, cutoff + 1 - 32)
    ratio = arb(joint.numerator) / joint.denominator
    assert (120 * ratio).exp() * ratio < arb("0.000025")
    mismatch = Fraction(0)
    for j in range(2, 17):
        pairs = comb(j, 2)
        bad = pairs * Fraction(40, count) + comb(pairs, 2) * Fraction(5977, count) ** 2
        mismatch += mass**j / factorial(j) * bad * pairs * Fraction(25, 10**6)
    mismatch += mass**16 / factorial(16)
    print("Uniform chance error", float(mismatch))
    assert mismatch < Fraction(2, 10**9)


def multiplicative_bounds():
    assert K == 654620
    r_max = Fraction(215, 10**9)
    survival_error(NOPEN, r_max, K)
    # Sum (smooth(k)-1)/k^2 with a sum over smooth divisors instead.
    main = tail = Fraction(0)
    b = 1
    while b <= K:
        a = 1
        wb = Fraction(2, 3) if b > 1 else Fraction(1)
        while a * b <= K:
            wa = Fraction(1, 2) if a > 1 else Fraction(1)
            t = a * b
            if t > 1:
                main += wa * wb / (t * (K // t))
            a *= 2
        tail += wb / (a * b)
        b *= 3
    tail += Fraction(3, 2 * b)
    variance = 4 * (main + Fraction(5, 3) * tail) * Fraction(K + 1, K - 1) ** 2
    x = arb("1.15").log()
    variance_bound = arb(variance.numerator) / variance.denominator
    denominator = 2 * (variance_bound + 2 * x / (3 * (K - 1)))
    probability = NOPEN * (-x * x / denominator).exp()
    print("Variance and chance of a 1.15 boost", float(variance), probability.str(12))
    assert probability < arb("0.000221")
    assert Fraction(221, 10**6) + 2_021_350 * r_max * Fraction(115, 100) < Fraction(
        1, 2
    )


def check_threshold():
    data = MASK.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    grid = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").reshape(
        len(ROWS), 6000
    )
    assert int(grid.sum()) == NOPEN
    check_pivot(grid, 234_948_931, 3_256_872, arb(1), arb("2.15e-7"))


def check_pivot(grid, pivot, count, multiplier, rate_limit):
    """Enclose the success probabilities just before and after a proposed pivot."""
    values = np.concatenate(
        [(np.flatnonzero(row) + 6000) * q for q, row in zip(ROWS, grid, strict=True)]
    )
    assert values.min() > 108_000_000 and (values == pivot).sum() == 1
    prefix = values[values < pivot]
    assert len(prefix) == count - 1
    C = multiplier * arb.const_euler().exp() * 40 * arb(2).log() / (2 * D)
    fixed = arb(A).log()
    low = fixed + 6 * arb(108_000_000).log()
    assert low > 400 and C / low < rate_limit
    assert 6 * C / (low * (low - C)) * (1 + 6 / low + 6 / (low - C)) < arb("1e-8")

    def hazard(value):
        return -(1 - C / (fixed + 6 * value.log())).log()

    width = 50_000
    bins = prefix // width
    counts = np.bincount(bins)
    assert len(prefix) * pivot < 2**53
    sums = np.bincount(bins, weights=prefix)
    approx = sum(
        int(n) * hazard(arb(int(total)) / int(n))
        for n, total in zip(counts, sums, strict=True)
        if n
    )
    err = arb("1e-8") * len(prefix) * width**2 / (2 * 108_000_000**2)
    margin = arb("2e-9")
    before = 1 - (-(approx + err)).exp() + margin
    after = 1 - (-(approx + hazard(arb(pivot)))).exp() - margin
    print(
        "Threshold bounds", before.str(15), after.str(15), "hazard error", err.str(10)
    )
    assert before < arb("0.5") and after > arb("0.5")


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    started = process_time()
    ctx.prec = 160
    multiplicative_bounds()
    check_threshold()
    panel()
    print("elapsed CPU", process_time() - started)

"""Offline density controls for the two-exponent prime rectangle."""

from hashlib import sha256
from math import expm1, fsum, gcd, lcm, log, log1p, prod, sqrt
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd as mp_gcd
from gmpy2 import mpz, powmod

from grid_parallel_pelldiskmiddenserectangle import (
    CUTOFF,
    SIDE,
    A,
    B,
    algebraic,
    prime_range,
    strike_masks,
)

DEEP = 131_072
TILE = 12
BLOCKS = 16
PRIMES = prime_range(2, DEEP)


def rough_multiplier(cutoff):
    return prod(p / (p - 1) for p in PRIMES if p <= cutoff)


def log_size(a, b):
    return a * log(2) + b * log(3)


def symbols():
    """Test the two dependent local exclusions on a full 3 by 3 period."""
    for i in range(3):
        for j in range(3):
            a, b = A + 4 * i, B + 4 * j
            for p, condition in ((7, (a - b) % 3 == 0), (13, (a + b) % 3 == 0)):
                assert ((pow(2, a, p) * pow(3, b, p) + 1) % p == 0) == condition
                assert pow(16, 3, p) == pow(81, 3, p) == 1


def order(x, p, factors):
    value = p - 1
    for r in factors:
        while value % r == 0 and pow(x, value // r, p) == 1:
            value //= r
    return value


def local(p):
    """Single-prime strike probabilities on primitive exponent pairs in the two branches."""
    if p % 3 != 1:
        return 0, 0
    factors = [int(r) for r, _ in fmpz(p - 1).factor()]
    col, row = (order(x, p, factors) for x in (16, 81))
    m = lcm(col, row)
    target = -pow(2, A, p) * pow(3, B, p)
    if pow(target, m, p) != 1:
        return 0, 0
    rate = prod(r / (r + 1) for r in factors if r > 3 and m % r == 0) / m
    if m % 3:
        return rate, rate
    # If 3 divides a, the full 3-part must be absent from the order of 81.
    return 3 * rate * (m // row % 3 == 0), 3 * rate * (m // col % 3 == 0)


def local_controls():
    cases = 0
    for p in prime_range(5, 113):
        rates = local(p)
        # A common period for the indices and the primitive-at-r conditions.
        period = lcm(3, (p - 1) // gcd(4, p - 1))
        trials, hits = [0, 0], [0, 0]
        for i in range(period):
            a = 22 + 4 * i
            term = pow(2, a, p)
            for j in range(period):
                b = 13 + 4 * j
                if gcd(a, b, period) != 1 or (a % 3 == 0) == (b % 3 == 0):
                    continue
                branch = int(b % 3 == 0)
                trials[branch] += 1
                hits[branch] += (1 + term * pow(3, b, p)) % p == 0
        assert all(abs(hits[k] / trials[k] - rates[k]) < 1e-12 for k in range(2))
        cases += 2
    print("Local period comparisons", cases)


def prize_grid():
    rows, active = strike_masks()
    trial = sum(row.bit_count() for row in rows)
    algebraic(rows)
    digest = sha256(
        b"".join(row.to_bytes(SIDE // 8, "little") for row in rows)
    ).hexdigest()
    assert digest == "a49a5cec3dfa6e32cba5dc28a1eef90765d3fb065fedf00a070aa43a0eb55ca9"
    split = [0, 0]
    a_div = sum(1 << i for i in range(SIDE) if (A + 4 * i) % 3 == 0)
    for j, row in enumerate(rows):
        b_div = (B + 4 * j) % 3 == 0
        assert (row & a_div) == (0 if b_div else row)
        split[int(b_div)] += row.bit_count()
    count = sum(split)
    assert (active, trial, count) == (345, 12_222_992, 11_799_688)
    assert split == [6_456_058, 5_343_630]
    lo = log_size(A, B)
    hi = log_size(A + 4 * (SIDE - 1), B + 4 * (SIDE - 1))
    mult = rough_multiplier(CUTOFF)
    means = [count * mult / x for x in (hi, (lo + hi) / 2, lo)]
    rates = [-expm1(count * log1p(-m / count)) for m in means]
    # Realize exact pairwise independence by placing at most two hits.
    pairwise = [m - (1 - 1 / count) * m * m / 2 for m in means]
    assert means[-1] < 1 and pairwise[-1] < 0.5
    print("Pairwise-independent scenarios", pairwise)
    print("Prize trial, primitive, branches", trial, count, split)
    print("Rough multiplier, mean range, independent hit range", mult, means, rates)
    print(
        "Break-even multiplier, required count",
        -(count * expm1(-log(2) / count)) / means[1],
        log(0.5) / log1p(-means[1] / count),
    )
    return rows, means[1], split


def deeper(rows):
    """Continue disjoint prize subrectangles, with both axes separated."""
    t = process_time()
    width = 256
    counts = []
    branch_counts = [[0, 0], [0, 0]]
    rates = [(p, local(p)) for p in PRIMES if p > CUTOFF]
    survival = [prod(1 - r[k] for _, r in rates) for k in range(2)]
    active = [p for p, r in rates if any(r)]
    for block in range(8):
        x = 1024 * block + 128
        y = 1024 * ((3 * block + 1) % 8) + 512
        mask = (1 << width) - 1
        live = [(row >> x) & mask for row in rows[y : y + width]]
        start = sum(row.bit_count() for row in live)
        for j, row in enumerate(live):
            branch_counts[int((B + 4 * (y + j)) % 3 == 0)][0] += row.bit_count()
        for p in active:
            # Intersect the row and column residue tables for one more prime.
            columns = {}
            residue = 1
            for i in range(width):
                columns[residue] = columns.get(residue, 0) | (1 << i)
                residue = residue * 16 % p
            residue = -pow(2, -(A + 4 * x), p) * pow(3, -(B + 4 * y), p) % p
            step = pow(81, -1, p)
            for j in range(width):
                live[j] &= ~columns.get(residue, 0)
                residue = residue * step % p
        end = sum(row.bit_count() for row in live)
        for j, row in enumerate(live):
            branch_counts[int((B + 4 * (y + j)) % 3 == 0)][1] += row.bit_count()
        counts.append((start, end))
    before, after = map(sum, zip(*counts))
    expected = rough_multiplier(CUTOFF) / rough_multiplier(DEEP)
    assert (len(rates), len(active)) == (11223, 2052)
    print("Deeper panels", counts)
    assert (before, after) == (92285, 71691)
    weighted = fsum(r * c[0] for r, c in zip(survival, branch_counts)) / before
    print(
        "Active primes, branch totals, model rates, weighted",
        len(active),
        branch_counts,
        survival,
        weighted,
    )
    print(
        "Survival, benchmark, ratio, CPU",
        before,
        after,
        after / before,
        expected,
        after / before / expected,
        process_time() - t,
    )
    return survival, expected


def reduced():
    """Use the same exponent classes and cutoff on disjoint 12 by 12 tiles."""
    start = process_time()
    scale = rough_multiplier(CUTOFF)
    trial_product = mpz(prod(p for p in PRIMES if p <= CUTOFF))
    farther = prod((p for p in PRIMES if p > CUTOFF and p % 3 == 1), start=mpz(1))
    deep_scale = rough_multiplier(DEEP)
    panels = [[] for _ in range(BLOCKS**2)]
    after = [0, 0]
    deep_predictions = [0.0, 0.0]
    eligible = hits = 0
    for j in range(TILE * BLOCKS):
        b = 13 + 4 * j
        multiplier = mpz(3) ** b
        for i in range(TILE * BLOCKS):
            a = 22 + 4 * i
            if gcd(a, b) > 1:
                continue
            n = (multiplier << a) + 1
            if mp_gcd(n, trial_product) > 1:
                continue
            assert (a % 3 == 0) != (b % 3 == 0)
            z = powmod(5, (n - 1) // 6, n)
            prime = (z * z - z + 1) % n == 0
            if prime:
                assert powmod(5, (n - 1) // 2, n) == n - 1
                assert powmod(5, (n - 1) // 3, n) != 1
            elif eligible % 127 == 0:
                assert not fmpz(int(n)).is_probable_prime()
            eligible += 1
            hits += prime
            deep_pass = mp_gcd(n, farther) == 1
            assert not prime or deep_pass
            if deep_pass:
                sample = int(i // TILE + j // TILE >= BLOCKS)
                after[sample] += 1
                deep_predictions[sample] += deep_scale / log_size(a, b)
            panels[BLOCKS * (j // TILE) + i // TILE].append(
                (scale / log_size(a, b), prime, a % 3 == 0)
            )
    assert (eligible, hits) == (6528, 182)
    print("Deep reduced eligible and predictions", after, deep_predictions)
    print(
        "Reduced labels, eligible, hits, CPU",
        (TILE * BLOCKS) ** 2,
        eligible,
        hits,
        process_time() - start,
    )
    early, late = [], []
    for index, panel in enumerate(panels):
        (early if sum(divmod(index, BLOCKS)) < BLOCKS else late).append(panel)
    return early, late


def summarize(name, panels, scale=1.0):
    eligible = hits = occupied = pairs = 0
    expected = probabilities = expected_pairs = variance = 0.0
    branches = [[0, 0, 0.0], [0, 0, 0.0]]
    for panel in panels:
        count = sum(outcome for _, outcome, _ in panel)
        hits += count
        occupied += bool(count)
        pairs += count * (count - 1)
        eligible += len(panel)
        rates = [p * scale for p, _, _ in panel]
        assert all(0 < p < 1 for p in rates)
        mu = fsum(rates)
        expected += mu
        expected_pairs += mu * mu - fsum(p * p for p in rates)
        hit = -expm1(fsum(log1p(-p) for p in rates))
        probabilities += hit
        variance += hit * (1 - hit)
        for p, outcome, a_div in panel:
            stats = branches[int(not a_div)]
            stats[0] += 1
            stats[1] += outcome
            stats[2] += p * scale
    print(
        name,
        "panels, eligible, count and mean, scale",
        len(panels),
        eligible,
        hits,
        expected,
        hits / expected,
    )
    print(
        "Occupied and expected, reference SD, ordered pairs and expected",
        occupied,
        probabilities,
        sqrt(variance),
        pairs,
        expected_pairs,
    )
    print("By divisible exponent", branches)
    return hits / expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    symbols()
    local_controls()
    small, holdout = reduced()
    calibrate = summarize("Lower", small)
    ratio = summarize("Held out", holdout)
    summarize("Held out rescaled", holdout, calibrate)
    masks, mean, split = prize_grid()
    survival, reference = deeper(masks)
    predicted = [rate * count for rate, count in zip(survival, split)]
    generic = reference * sum(split)
    print(
        "Deeper forecasts by branch, total, generic", predicted, sum(predicted), generic
    )
    adjusted = mean * sum(predicted) / generic
    print("Adjusted mean, Poisson hit rate", adjusted, -expm1(-adjusted))
    print(
        "Independent Poisson scenarios",
        [(c, -expm1(-mean * c)) for c in (0.8, 1, 1.2, calibrate, ratio)],
    )

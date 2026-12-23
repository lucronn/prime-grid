"""Rotated prime bands preserving divisor flags via quadratic nonresidue masks."""
from collections import defaultdict
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, pixels
from grid_sphere_bandrotate import B, CUTOFF, E, J, R, original
from grid_sphere_bandtransfer import split_counts

POSITIONS = 12_266_645
DISCLOSED = 100_000
LOSS = 119_300_000


def mask_bounds():
    """Upper bounds on the logarithms of both squarefree products."""
    table = split_counts(1 << 30)
    table[CUTOFF] = split_counts(CUTOFF)[CUTOFF]
    assert table[CUTOFF] == [3_151_128, 3_152_180]
    knots = sorted(x for x in table if x <= CUTOFF)
    logs = [arb(6).log(), arb(0)]
    for lo, hi in zip(knots, knots[1:]):
        for i in range(2):
            count = table[hi][i]-table[lo][i]
            if count:
                logs[i] += count*arb(hi).log()
    split, inert = (x/arb(2).log() for x in logs)
    assert split < 79_440_000 and inert < 79_466_000
    # 4 for normalizing frequencies, 2 for endpoint rounding, then the mask error.
    assert 1+logs[1] < 2**28
    loss = 3+split+inert/2+28+6*arb(CUTOFF).sqrt()/arb(2).log()
    assert loss < LOSS
    print("log2 bounds for fixed step, inert product and discrepancy loss",
          split, inert, loss)
    old = R-2*B-7
    lower_bits = old-79_440_000-1-3_152_179-6-1
    assert lower_bits == 83_504_145
    print("Original-width admissible coefficients exceed 2^", lower_bits)
    return {x: sum(split_counts(x)[x])-sum(table[CUTOFF]) for x in (200_000_000, 4*J)}


def bound(g, bits, cutoff, queries, hits, moment, sieve_bits, ceiling, counts):
    """Check a uniform conditional bound for every allowed probing strategy."""
    assert g != R+1 and max(E, g+bits)+1 <= 3*min(g, R+1)-1
    log_two = arb(2).log()
    low, high = arb(CUTOFF).log(), arb(cutoff).log()
    mean = queries*((high+1/(5*high))/(low-1/(5*low))).log()
    assert moment < hits and (mean/(hits-moment))**moment < arb(2)**-220
    n = counts[cutoff]
    assert hits < n
    costs = ((hits+1)*arb(1)).log()/log_two
    costs += hits*(1+(arb(n)*queries/hits).log())/log_two
    normalizer = mean/(1-arb(queries)/CUTOFF)/log_two
    slack = bits-LOSS-DISCLOSED-hits*cutoff.bit_length()-normalizer-2*(costs+sieve_bits)
    assert slack > 1000

    mertens = arb.const_euler().exp()*(high+1/(5*high))
    extra = (arb(DISCLOSED)/(27*cutoff)).exp()
    fixed = mertens*extra/(sieve_bits*log_two)
    conditional = (fixed/(1-arb(2)**-220)+arb(2)**-1000)/(1-arb(2)**-108)
    chance = 13*conditional+arb(2)**-109
    assert 100*chance < arb(ceiling)
    print("g, coefficient bits, prime cutoff, query cap", g, bits, cutoff, queries)
    print("mean upper bound, slack bits, conditional per pick, 13 picks in percent",
          mean, slack, conditional, 100*chance)


def proof(n, exponent):
    """Base-three Euler test with a possible two-factor discriminant check."""
    d = 1 << exponent
    assert n % 24 == 17 and (n-1) % (2*d) == d and 2*n < d**3
    if pow(3, n//2, n) != n-1:
        return False
    pair_product, pair_sum = divmod((n-1)//d, d)
    discriminant = pair_sum**2-4*pair_product
    return not (pair_product and discriminant >= 0 and isqrt(discriminant)**2 == discriminant)


def holdout(samples, values):
    """Fit each report on alternating bands, excluding leaked integer values."""
    seen = {n for _, row in samples[1::2] for n in row}
    training = defaultdict(list)
    for report, row in samples[::2]:
        if all(n not in seen for n in row):
            training[report].append(row)
    hits = picks = 0
    expected = 0.0
    for report, row in samples[1::2]:
        allowed = [i for i in range(len(row)) if all(i not in struck for struck in report)]
        if not allowed:
            continue
        score = [sum(values[t[i]] for t in training[report]) for i in range(len(row))]
        selected = max(allowed, key=score.__getitem__)
        picks += 1
        hits += values[row[selected]]
        expected += sum(values[row[i]] for i in allowed)/len(allowed)
    print("Held-out picks, prime hits, uniform survivor expectation", picks, hits, expected)


def controls(r, b, g, bits, visible=False):
    """Y=13. Compare the universal mask with all divisor flags and then rank by reports."""
    scale = 2 << (2*(r+b))
    height = 1 << bits
    start = next(c for c in range(1, 42, 2)
                 if ((c << g)+1) % 3 == 0 and ((c << g)+2) % 7 == 0)
    inert = (5, 11, 13)
    small = (5, 7, 11, 13)
    eligible = {}
    limit = isqrt(2 << (2*b))
    for j in range(-limit | 1, limit+1, 2):
        if not (1+(j << r)) % 3:
            continue
        source = original(r, b, j)
        if gcd(source, prod(small)) == 1 and (not visible or source+2+(height << g) <= LAST):
            eligible[j] = source

    def flags_match(top, p):
        return {u for u in range(p) if (top-u*u) % p == 0} == {
            u for u in range(p) if (scale-u*u) % p == 0}

    reports = defaultdict(list)
    samples = []
    values = {}
    retained = exact = 0
    for c in range(start, height, 42):
        delta = 2+(c << g)
        top = scale+delta
        use = all(pow(top, (p-1)//2, p) == p-1 for p in inert)
        assert use == all(flags_match(top, p) for p in small)
        if not use:
            continue
        retained += 1
        exact += int(delta % prod(small) == 0)
        row = tuple(n+delta for n in eligible.values())
        report = tuple(tuple(i for i, n in enumerate(row) if n % p == 0) for p in (17, 23))
        decisions = []
        for n in row:
            prime = proof(n, min(r+1, g))
            assert prime == bool(fmpz(n).is_prime()) and gcd(n, prod(small)) == 1
            values[n] = int(prime)
            decisions.append(int(prime))
        reports[report].append(decisions)
        samples.append((report, row))

    if visible:
        assert pixels(values) == values
    prime_positions = sum(sum(row) for rows in reports.values() for row in rows)
    oracle = sum(max(map(sum, zip(*rows))) for rows in reports.values())
    print("r b g bits, labels, exact transfers, masks, distinct values, prime positions",
          r, b, g, bits, len(eligible), exact, retained, len(values), prime_positions)
    print("Distinct reports and best in-sample one-pick hits", len(reports), oracle)
    holdout(samples, values)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start_time = process_time()
    controls(10, 4, 10, 16, visible=True)
    controls(30, 3, 42, 17)
    controls(24, 3, 20, 17)
    counts = mask_bounds()
    print("Additional prime counts", counts)
    bound(R+60, R-61, 200_000_000, POSITIONS, 420_000, 8000, 5_100_000, "0.01253", counts)
    bound(R+60, R-61, 4*J, 4_000_000, 420_000, 9000, 4_200_000, "0.01628", counts)
    bound(110_730_948, 221_461_893, 4*J, 10_000_000, 1_040_000, 22_000,
          2_800_000, "0.02441", counts)
    bound(125_000_000, 249_000_000, 4*J, POSITIONS, 1_280_000, 24_000,
          6_200_000, "0.01103", counts)
    print("CPU seconds", process_time()-start_time)

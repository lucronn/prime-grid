"""One-coordinate Eisenstein coefficient and post-sieve arithmetic prices."""

from collections import Counter
from fractions import Fraction
from math import ceil, comb, exp, expm1, fsum, log, log1p

from bank_prefix import supply
from binary_rank import timed
from binomial_bounds import RATE, UPPER
from conic_divisor import ceiling_ratio, sufficient
from cubic_sign_price import PROOF
from dyadic import N_BITS
from dyadic_mass import all_divisors
from eta import BOUND
from inert_cube import POPULATION, inert_pool
from jacobi_band import RECORD, SLOTS, STEP, proposals
from primitive import divisors
from probe import YEAR
from signed_root import factors, run_controls


MERSENNE = 136_279_841
CUTOFF = 83_065_262
ONE = (1, 0)
ZERO = (0, 0)


def mul(x, y, q):
    a, b = x
    c, d = y
    return (a*c-b*d) % q, (a*d+b*c) % q


def total(values, q):
    a = b = 0
    for x, y in values:
        a += x
        b += y
    return a % q, b % q


def table(m):
    q = (1 << m)-1
    modulus = 1 << (m+2)
    # (a+bi)/(a−bi) has order q+1 when a²+b² is a nonsquare.
    a, b = (3, 2) if m == 5 else (1, 1)
    if pow(a*a+b*b, (q-1)//2, q) != q-1:
        a = next(x for x in range(1, q) if pow(x*x+1, (q-1)//2, q) == q-1)
        b = 1
    inv = pow(a*a+b*b, -1, q)
    root = ((a*a-b*b)*inv % q, 2*a*b*inv % q)
    chi = {}
    z = ONE
    for i in range(q+1):
        if i == (q+1)//2:
            assert z == (q-1, 0)
        residue = pow(5, i, modulus)
        chi[residue] = z
        chi[-residue % modulus] = (-z[0] % q, -z[1] % q)
        z = mul(z, root, q)
    assert z == ONE and len(chi) == modulus//2
    return q, modulus, chi


def local(parts, q, modulus, chi):
    result = ONE
    for p, e in parts:
        z = chi[p % modulus]
        term = ONE
        row = [ONE]
        for _ in range(e):
            term = mul(term, z, q)
            row.append(term)
        value = total(row, q)
        zero = (e+1) % q == 0 if z == ONE else mul(term, z, q) == ONE
        assert (value == ZERO) == zero
        result = mul(result, value, q)
    return result


def grid():
    counts = Counter()
    for m in (3, 5, 7):
        q, modulus, chi = table(m)
        for n in range(1, 2048, 2):
            d = total((chi[k % modulus] for k in divisors(n)), q)
            assert d == local(factors(n), q, modulus, chi)
            assert mul((d[0], -d[1] % q), chi[n % modulus], q) == d
            counts["inputs"] += 1
            counts["zero"] += d == ZERO
            if n % modulus in (1, modulus-1):
                assert d[int(n % modulus == 1)] == 0
                assert ((d[0]-d[1]) % q == 0) == (d == ZERO)
                counts["one coordinate"] += 1
    print("direct and local characters", dict(counts))


def subsets():
    costs = Counter()
    with timed(costs, "setup"):
        cases = inert_pool()
        values = list(cases)
        q, modulus, chi = table(5)
    hits = {n for n in values if factors(n) == [(n, 1)]}
    counts = Counter()
    for mask in range(1 << len(values)):
        selected = [n for j, n in enumerate(values) if mask >> j & 1]
        d = total((chi[k % modulus] for k in all_divisors(selected)), q)
        assert d[len(selected) % 2 ^ 1] == 0
        assert ((d[0]-d[1]) % q == 0) == bool(hits.intersection(selected))
        counts["subsets"] += 1
        counts["empty of primes"] += d != ZERO
    print("joint checks", dict(counts))
    with timed(costs, "select"):
        remaining = values
        calls = 0
        visits = 0

        def present(part):
            nonlocal calls, visits
            ds = all_divisors(part)
            calls += 1
            visits += len(ds)
            x, y = total((chi[k % modulus] for k in ds), q)
            return (x-y) % q == 0

        assert present(remaining)
        while len(remaining) > 1:
            half = len(remaining)//2
            remaining = remaining[:half] if present(remaining[:half]) else remaining[half:]
        assert remaining[0] == values[0]
    print("calls and divisors", calls, visits)
    run_controls(cases, "character selection", lambda n, c: n == remaining[0],
                 costs["setup"]+costs["select"])


def targets():
    assert sufficient(N_BITS+28, 28, CUTOFF)
    assert (pow(2, MERSENNE, 13)-1) % 13 == 5
    assert pow(5, 6, 13) == 12 and MERSENNE % 2 == 1
    assert MERSENNE+2 < N_BITS and MERSENNE+2-CUTOFF > 24
    assert (N_BITS+28)//28+1 < 2**24
    assert 4*(CUTOFF-17_000-1) > N_BITS+28
    print("character bits, one coordinate bytes, minimum order exponent",
          MERSENNE+2, ceiling_ratio(MERSENNE, 8), MERSENNE+2-(CUTOFF-1))


def retained(sample, size, *, preserve_count=True, low=RATE, high=UPPER):
    """Thin old total moments, or apply local moments directly to a new sample."""
    lower = 0
    for j in range(1, 21):
        placements = comb(sample, j)
        if preserve_count:
            placements *= Fraction(comb(POPULATION, j), comb(size, j))
        if j % 2:
            loss = Fraction(j*j, 2*(BOUND-j)) if j > 1 else 0
            lower += placements*low**j*(1-loss)
        else:
            lower -= placements*high**j
    return lower


def band_enrichment():
    """Bound the reciprocal Euler product over the union of the two complete bands."""
    scale = 10**21
    count = overlap = reciprocal = 0

    def log_terms():
        nonlocal count, overlap, reciprocal
        for sparse in (False, True):
            for p in proposals(sparse):
                if sparse and p < BOUND+2*SLOTS:
                    overlap += 1
                    continue
                count += 1
                reciprocal += scale//p
                yield -log1p(-1/p)

    estimate = exp(fsum(log_terms()))
    # For p > B the logarithm after 1/p is at most 1/(2pB).
    lower = Fraction(reciprocal, scale)
    upper = Fraction(reciprocal+count, scale)*(1+Fraction(1, 2*BOUND))
    assert 0 < lower < upper < 1

    def cubic(x):
        return 1+x+x*x/2+x**3/6

    low = cubic(lower)
    high = cubic(upper)+upper**4/(24*(1-upper))
    assert low < estimate < high
    print("unique moduli, overlap, Euler factor, interval width, predicted removals",
          count, overlap, estimate, float(high-low), POPULATION*(1-1/estimate))
    return low, high


def local_price(size):
    low, high = band_enrichment()
    median = ceil(log(.5)/log1p(-float(RATE*low)))
    assert median == ceil(log(.5)/log1p(-float(RATE*high)))

    def chance(sample):
        return retained(sample, size, preserve_count=False, low=RATE*low, high=UPPER*high)

    threshold = median
    while chance(threshold) < Fraction(1, 2):
        threshold += 1
    assert chance(threshold-1) < Fraction(1, 2) <= chance(threshold)
    print("Euler median, moment crossing, T4-years, full-mask lower",
          median, threshold, float((median+1)*PROOF/(YEAR*86400)), float(chance(size)))


def price():
    rows = [tuple(map(int, line.split())) for line in RECORD.read_text().splitlines()]
    sparse = {k for k, p in rows if p % STEP in (1, STEP-1)}
    near = {k for k, p in rows if p < BOUND+2*SLOTS}
    old = ceil(log(.5)/log1p(-float(RATE)))
    for name, removed in (("original", set()), ("sparse", sparse), ("near", near),
                          ("combined", sparse | near)):
        size = POPULATION-len(removed)
        assert retained(size, size) == supply(POPULATION)
        rate = RATE*Fraction(POPULATION, size)
        median = ceil(log(.5)/log1p(-float(rate)))
        threshold = median
        while retained(threshold, size) < Fraction(1, 2):
            threshold += 1
        assert retained(threshold-1, size) < Fraction(1, 2) <= retained(threshold, size)
        years = float((median+1)*PROOF/(YEAR*86400))
        print(name, "size, modeled enrichment, median, moment crossing, T4-years, saved",
              size, POPULATION/size, median, threshold, years, float((old-median)*PROOF/(YEAR*86400)))
    for width in (0, .25, .5, 1):
        probability = sum(-expm1(median*log1p(-float(rate)*(1+sign*width)))
                          for sign in (-1, 1))/2
        print("median sensitivity", width, probability)
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-Fraction(size, 1000)
        assert (size-1).bit_length()+1 == 24
        print("price ratio, seconds per position, days per block query, median years", ratio,
              float(room/size), float(room/(24*86400)), years*ratio)
    local_price(size)


if __name__ == "__main__":
    grid()
    subsets()
    targets()
    price()


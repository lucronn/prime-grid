"""Two states bound external writes even when every square can regroup its labels."""
from fractions import Fraction
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz

from grid_affine_depth import D_BITS, FACTORS, N, T4_YEAR_BYTES, TWO
from grid_affine_two_buckets import sieve_constants
from grid_parallel_regroup import shortest
from grid_strip_holdout import small_primes

STATES = 4 * ((N - 1) // 4)
GAP = 48
BUDGET = 8 * T4_YEAR_BYTES
Y = 1 << 22
FACTOR_LIMIT = 512
WITNESS_BITS = 50_000
SHORT_ROWS = 262_144


def assumptions():
    assert N == 332_192_810 and STATES == 332_192_808 and D_BITS == 221_243_867
    assert N - 512 * 216_697 - (128 * prod(FACTORS)).bit_length() == 221_243_915
    assert 221_243_915 - 18 - 17 > D_BITS
    # Numbers with at least 512 prime factors have a small divisor with 256.
    # The zeta bound is uniform for every eligible q and every stride.
    exceptional = 4 * TWO**26 * (N + 1)**3 * TWO**-(FACTOR_LIMIT // 2)
    assert exceptional < TWO**-143 and N // 2 + 1 < D_BITS
    # 48 bits per length, a sign bit, at most two rounding bits per fraction.
    assert 2 * 223 * BUDGET < (STATES - GAP) * (1 << 47)
    assert ((1 << GAP) + 1) * (1 << 47) + 1 < 1 << 96
    assert 96 * FACTOR_LIMIT + 17 + 2 * 20 + 2 * 100 < WITNESS_BITS
    assert 2 * 48 + 3 < 100
    print("Entire-grid large factor count risk, log2", (exceptional.log()/TWO.log()).str(10))


def required_bits(rows, width, lines, years):
    """Minimum excess of start/stride entropy over the two-state description."""
    assert 0 < lines <= rows and 2 * rows < 2**20
    assert width <= 2**17 and rows * width < 2**26 and 1 <= years <= 223
    pair_charge = 2 * years * BUDGET // (STATES - GAP)
    code = pair_charge + rows + 100 + 2 * lines * WITNESS_BITS
    margin = 2 * lines * D_BITS - code
    assert margin > 1_000_000
    print("Lines drawn, width, lines covered, charged years, spare bits",
          rows, width, lines, years, margin)


def line_bound(width, density, gap_average):
    """One-sided second moment for at least two guaranteed active positions."""
    relative_one = 1 / (width * density)
    variance = relative_one + gap_average - 1
    return variance / (variance + (1-relative_one)**2) + TWO**-1000


def too_few(rows, minimum, bad_probability):
    """Upper tail for the number of lines with fewer than two active positions."""
    bad = rows - minimum + 1
    p = bad_probability
    assert bad > rows * p
    if rows > 10_000:
        u = arb(bad) / rows
        rate = u * (u/p).log() + (1-u) * ((1-u)/(1-p)).log()
        return (-rows * rate).exp()
    term = (1-p)**rows
    cdf = term
    for j in range(1, bad):
        term *= (rows - j + 1) * p / (j * (1-p))
        cdf += term
    return 1 - cdf


def bounds():
    assumptions()
    low, high, gap = sieve_constants()
    assert (3**(1 << 14) - 1).bit_length() < 26_000
    assert 26_000 < 1182 * 22
    assert 22 * Y + 26_000 + 7 + 1002 < D_BITS
    density = low * arb(127)/128 * (1-arb(1181)/Y)
    gap_average = gap * (1 + arb(7)/(2*127**2))
    assert density > arb("0.21352") and gap_average < arb("1.01086")
    for rows, width, lines, years, limit in (
            (1120, 32768, 1099, 1, arb("0.00694")),
            (1200, 128, 1099, 1, arb("0.00000007")),
            (2400, 128, 2198, 2, TWO**-40),
            (SHORT_ROWS, 128, 246000, 223, TWO**-140)):
        required_bits(rows, width, lines, years)
        bad = line_bound(width, density, gap_average)
        tail = too_few(rows, lines, bad)
        assert tail + TWO**-142 < limit
        print("Bad line upper, tail upper", bad.str(12), tail.str(12))
    required_bits(SHORT_ROWS, 128, 1099, 1)
    required_bits(SHORT_ROWS, 128, 2198, 2)

    # Sieve-adaptive order. Reveal the stride and start modulo the full mask.
    assert 221_243_915 - 2 * Y - 26_000 - 7 - 1 > 212_800_000
    wheel = prod(arb(p)/(p-1) for p in FACTORS)
    ratio = wheel * (1 + TWO**-492) / (low * (1-arb(1181)/Y))
    single = 2 * ratio / (212_800_000 * TWO.log())
    assert ratio < arb("27.17") and single < arb("3.684e-7")
    bad = line_bound(128, density, gap_average)
    free = SHORT_ROWS * (bad + high + TWO**-990)
    print("Per-label upper after public mask, expected free labels", single.str(10), free.str(10))
    for lines, limit in ((1099, "0.0774"), (2198, "0.1292")):
        chance = single * (free + 128*(lines-1)) + TWO**-142
        assert chance < arb(limit)
        print("First excluded line, adaptive upper", lines, chance.str(10))
    prime_upper = wheel * (1 + TWO**-58)/(N*TWO.log())
    for prefix, tail, limit in ((1200, arb("7e-8"), "0.00391"), (2400, TWO**-40, "0.00781")):
        chance = prefix * 128 * prime_upper + tail + TWO**-60
        assert chance < arb(limit)
        print("Fixed prefix, success upper on fresh q", prefix, chance.str(11))


def reduced():
    """Encode and recover small lines whose two pairs of groups cross."""
    primes = tuple(small_primes(2000))
    recovered = repeated = overlap = 0
    for start in range(40, 64):
        for stride in range(1, 7):
            labels = [17 + 24*(start + stride*i) for i in range(4)]
            assert max(labels) < 2000
            positions = {}
            for i, n in enumerate(labels):
                group = lcm(n, labels[i ^ 1])
                other = lcm(n, labels[i ^ 2])
                a, b = Fraction(*shortest(pow(3, 1 << 8, group), group)).as_integer_ratio()
                c, d = Fraction(*shortest(pow(3, 1 << 13, other), other)).as_integer_ratio()
                if abs(a) == b:
                    continue
                assert max(abs(c), d) < 2**32 and gcd(b*d, n) == 1
                cross = a**32*d - c*b**32
                assert cross and cross % n == 0
                # All possible factors of these toy labels are in the first 2,000.
                dictionary = [p for p in primes if cross % p == 0]
                indices = [dictionary.index(int(p)) for p, e in fmpz(n).factor()
                           for _ in range(e)]
                positions[i] = prod(dictionary[j] for j in indices)
                assert positions[i] == n
                repeated += len(indices) > len(set(indices))
                overlap += gcd(n, labels[i ^ 1]) > 1
            assert len(positions) >= 2
            i, j = list(positions)[:2]
            delta, rest = divmod(positions[j]-positions[i], 24*(j-i))
            base = (positions[i]-17)//24 - i*delta
            assert rest == 0 and (base, delta) == (start, stride)
            recovered += 1
    assert recovered == 144 and repeated and overlap
    print("Recovered lines, labels with repeated factors, shared factors", recovered, repeated, overlap)
    for gap in range(1, 129):
        observed = sum(a and (a + gap*b) % 128 != 0
                       for a in range(128) for b in range(128))
        assert observed == 127**2 + gcd(gap, 128) - 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    reduced()

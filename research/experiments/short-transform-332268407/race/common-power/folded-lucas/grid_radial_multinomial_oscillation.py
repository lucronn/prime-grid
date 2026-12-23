"""Cross-pair bounds and sign changes of the rounded full multinomial reading."""
from fractions import Fraction
from math import gcd, prod

from flint import arb, ctx, fmpz

from grid_radial_common_budget import WIDTH
from grid_radial_common_density import (
    BATCHES, CAP, N, PERIOD, SCALE, STEP_BITS, divisor_histogram, pair_sum,
)
from grid_radial_multinomial import common
from grid_radial_multinomial_bounds import coverage
from grid_strip_holdout import small_primes
from proth_interval_budget import mertens


SCREEN = 65536
FREE_BITS = 150_000_000
FACTORS = 216_697
UPPER = 512*FACTORS


def finite_sums():
    primes = list(small_primes(SCREEN))
    wheel = prod(primes)
    phi = prod(p - 1 for p in primes)
    assert len(primes) == 6542 and wheel.bit_length() == 94_027
    assert 79*phi < 4*wheel < 80*phi
    print("Screen primes, bits and wheel ratio", len(primes), wheel.bit_length(), arb(wheel)/phi)
    bins, count, total = divisor_histogram(CAP, PERIOD)
    single = arb(sum(map(sum, bins)))/SCALE
    pairs = arb(pair_sum(bins, CAP, PERIOD))/SCALE**3
    assert count == WIDTH and single < arb("3587255.404") and pairs < 16_900_089_223_688
    return single, pairs, total


def detection_error():
    """Apply the isolated-term argument to just the variable batch."""
    two = arb(2)
    assert BATCHES*WIDTH < 2**26
    assert 511*FACTORS >= STEP_BITS and UPPER == 110_948_864
    assert STEP_BITS - 452 > arb("0.85")*(STEP_BITS + 1)
    assert 650084*511 > N + 44
    assert 255*(1 - two**-492) > 2
    bits = 2*(N + 44)
    tenth = arb("0.1")
    entropy = -(tenth*tenth.log() + (1-tenth)*(1-tenth).log())/two.log()
    exception = 1 + bits*entropy + 26 + 650083 - N + arb("0.15")*UPPER
    assert exception < -3_306_400
    bias = (1 - tenth*(1 - 1/two.sqrt()))**1024
    phase = two**-16 + 2*(1 - two**-16)*(two**-29 + bias)
    isolation = arb("0.005772")/128**2
    losses = isolation + phase + 2*coverage() + two**-3_306_400
    assert losses < arb("0.000016")
    print("Log2 low-change exception upper bound, detection losses", exception, losses)
    return losses


def changes(upper, single, pairs, total, losses):
    """Use 2^upper as the strict upper bound on the step q."""
    two = arb(2)
    length_bits = N - upper - 1
    assert upper + 72 + FREE_BITS + 94_027 < N
    assert FACTORS*(two**-511 + two**(-length_bits)) < two**-492
    # exp(x) <= 1 + 2x for 0 <= x <= 1/2.
    assert 2*FACTORS/(two**511 - 1) < two**-492
    assert two**(FREE_BITS - length_bits) < two**-500
    # Same discrepancy proof for either step distribution, with E_m <= 2^-100.
    assert 2*two**44*two**-100/255 < two**-60
    w = (N - 1)*two.log()
    v = (N + 44)*two.log()
    lower = ((single - 2)*(1 - two**-60) - arb(257)/255*2*(total - 1)/(160*w))/v
    log_z = arb("0.499")*length_bits*two.log()
    assert WIDTH**2*(1 + v)**2*two**(-arb("0.002")*length_bits) < two**-400_000
    correction = (1 + two**-492)**2/(1 - two**-492)
    same = 2*pairs*correction/log_z**2 + two**-399_999
    hit = lower - same/2 - two**-492
    assert same < arb("0.005772") and hit > arb("0.0112032")

    cutoff = 2**28
    ratio = mertens(cutoff, 1)*(arb(N)/(28*(cutoff-1))).exp()
    assert ratio < arb("36.149")
    cross = 2*(pairs + 200*single)*arb("36.149")/arb("19.75")*correction/log_z**2
    cross += two**-399_999
    assert cross < arb("0.010566")
    valid = hit - cross - two**-490 - two**-39 - losses
    assert valid > arb("0.00062")
    probability = valid - 2*arb("0.00005")
    assert probability > arb("0.0005")
    print("Step exponent upper bound, same and shifted pairs", upper, same, cross)
    print("One-batch hit, separated readings, forced changes", hit, valid, probability)
    assert arb("0.0005")*255*(1 - two**-492) > two**-3
    assert 2*(2*2**28 + 4) < 2**31
    for bits in (94_027, FREE_BITS):
        exponent = length_bits - bits - 3
        minimum = exponent - 30
        assert minimum < 2**28
        print("Free period bits, log2 change lower bound, gate minimum", bits, exponent, minimum)


def forbidden_residues():
    """Check the shifted determinant formula, including primes dividing q."""
    checks = 0
    for q in (7, 11, 35):
        for step in (6, 30, 42):
            for a in (1, 2, 3, 6):
                for b in (1, 2, 3, 6):
                    delta = b - a - 2*q*a*b*step
                    for p in small_primes(53):
                        roots = sum((1 + 2*q*a*k)*(1 + 2*q*b*(k + step)) % p == 0
                                    for k in range(p))
                        expected = int(2*q*a % p != 0) + int(2*q*b % p != 0)
                        if expected == 2 and delta % p == 0:
                            expected = 1
                        assert roots == expected
                        checks += 1
    print("Forbidden residue checks", checks)


def toy_readings():
    """A fixed offset models the contribution of all the other batches."""
    offset = Fraction(1, 7)
    scales = (1, 2, 3, 6)
    period = 6
    base = 1 << 13
    constants = {a: common(a//2, 1) for a in (base, 2*base, 4*base, 8*base)}
    total = edges = 0
    for q in (7, 11, 35):
        start = (base + 2*q - 1)//(2*q)
        data = {}
        for k in range(start, 2*start):
            if gcd(k, q) != 1:
                continue
            full = offset
            hits = 0
            for i, a in enumerate(scales):
                n = 1 + 2*q*k*a
                if gcd(n, period) != 1:
                    continue
                prime = bool(fmpz(n).is_prime())
                residue = int(constants[1 << (n.bit_length() - 1)] % n)
                assert (residue != 0) == prime
                hits += prime
                full += (i + 1)*Fraction(residue, n)
            word = ((full.numerator << 64)//full.denominator) % (1 << 64)
            delta = (Fraction(word, 1 << 64) - offset) % 1
            high = min(delta, 1 - delta) > Fraction(1, 1 << 33)
            assert high == (hits > 0)
            data[k] = high
        total += len(data)
        edges += sum(data[k] and not data[k + period] for k in data if k + period in data)
    assert (total, edges) == (921, 139)
    print("Small rounded readings, hit-to-empty transitions", total, edges)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    forbidden_residues()
    toy_readings()
    sums = finite_sums()
    losses = detection_error()
    for limit in (STEP_BITS + 1, UPPER):
        changes(limit, *sums, losses)

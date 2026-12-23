"""Rational certificate for the arbitrary digit order proof in prime_order.md."""

from fractions import Fraction

from structure import primes_through


WIDTHS = (330_000_000, 332_192_830)
SIDE = (WIDTHS[0]-1)//2
STAGES = 150
LOG2_LOWER = Fraction(693147, 10**6)
LOG2_UPPER = Fraction(693148, 10**6)
PRIME_DEDUCTION = Fraction(82, 10)
INFLATION = Fraction(1022, 1000)
MIN_BLOCKS = 7000


def log_upper(n):
    """Bound log(n) using n^128 < 2^bit_length(n^128)."""
    return LOG2_UPPER * (n**128).bit_length() / 128


def prime_budget():
    # log(2) = 2 atanh(1/3). Bound the omitted terms by a geometric series.
    partial = sum(Fraction(2, k*3**k) for k in range(1, 17, 2))
    assert LOG2_LOWER < partial
    assert partial + Fraction(9, 8)*Fraction(2, 17*3**17) < LOG2_UPPER

    primes = primes_through(5000)
    excluded = sum(p < 1000 for p in primes) + STAGES-1
    assert len(primes) >= excluded
    removed = sum(log_upper(p)/p for p in primes[:excluded])
    correction = sum(log_upper(p)/(p*(p-1)) for p in primes)
    correction += 2*(log_upper(5000)+1)/5000
    assert 1 + correction + removed < PRIME_DEDUCTION
    print("largest removed prime, deduction upper bound",
          primes[excluded-1], float(1 + correction + removed))


def schedule():
    bits = 0
    min_blocks = SIDE
    max_width = 0
    for stage in range(1, STAGES+1):
        for width in range(12, 2001):
            h = bits + width + 10
            blocks = SIDE//h
            budget = (bits + 2*width + 21 + Fraction(2*h, blocks))*LOG2_UPPER
            budget += Fraction(2, 1000)
            mass = width*LOG2_LOWER - PRIME_DEDUCTION
            assert mass > 0
            k = max(30, 2*budget/mass)
            if k <= 200 and 10*blocks >= 67*k*k:
                break
        else:
            raise AssertionError(f"No prime width certified at stage {stage}")
        bits += width
        min_blocks = min(min_blocks, blocks)
        max_width = max(max_width, width)
        if stage % 25 == 0:
            print("stage, product bits, prime bits, blocks, K",
                  stage, bits, width, blocks, round(float(k), 4))
    assert bits < 30_000 and min_blocks >= MIN_BLOCKS
    for width in WIDTHS:
        side = (width-1)//2
        assert width-1 <= 2*side+1 and side >= SIDE
        assert side-bits > 100
        print("interval bits, minimum side, blocks at final bit ceiling",
              width, side, side//(bits+10))
    print("maximum prime bits, minimum blocks", max_width, min_blocks)


def exp_negative_upper(x):
    """Invert a lower Taylor bound on exp(x), for positive rational x."""
    assert x > 0
    term = total = Fraction(1)
    for degree in range(1, 121):
        term *= x/degree
        total += term
    return 1/total


def error_bounds():
    score = Fraction(84, 100)
    exponent = 2*(1-score)**2*MIN_BLOCKS/9
    # Flooring the final residue bucket masses costs at most 2^-100 per side.
    lost = 2*STAGES*exp_negative_upper(exponent) + Fraction(2, 2**100)
    assert lost < Fraction(1, 2**40)

    ratio = Fraction(67, 10)
    first = Fraction(8, 9)*score*ratio / Fraction(31, 30)**3
    tail = Fraction(32, 9)*score*(ratio-Fraction(8, 30**2)) / Fraction(33, 30)**3
    excess = 2*exp_negative_upper(first) + 300*exp_negative_upper(tail)
    assert 1+excess < INFLATION

    prime_mass = Fraction(1, 2**28) - lost
    orientations = prime_mass * 2**STAGES / INFLATION**(2*STAGES)
    assert orientations/2 > 2**111
    print("discarded mass, Fourier excess upper bounds", float(lost), float(excess))
    print("combined density multiplier upper bound", float(INFLATION**(2*STAGES)))
    print("rank after orientation parity exceeds 2^111")


if __name__ == "__main__":
    prime_budget()
    schedule()
    error_bounds()

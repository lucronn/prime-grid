"""GRH upper bounds for adaptive selection from complete local TF32 strike lists."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler_cubic import BLOCKS, START_BITS, WIDTH, pi, polynomial

SMALL = 2**22
LIMIT = 2**32
PRIMES = 203_280_221  # pi(2**32) in the cubic replay, including the small primes
PLANS = (
    # rows, mean upper bound, cutoff, extra bits of context
    (1, 12_382, 16_000, 46_500_000),
    (10, 123_814, 134_000, 35_500_000),
    (20, 247_628, 262_000, 24_000_000),
    (30, 371_442, 389_000, 12_000_000),
    (40, 495_256, 515_000, 500_000),
)


def physical_bounds():
    two = arb(2)
    ln2 = two.log()
    low, high = 22*ln2, 32*ln2
    reciprocal = ((high+1/(2*high))/(low-1/(2*low))).log()
    small_bits = 22*(pi(SMALL)-pi(2**20))
    assert small_bits == 4_706_284
    assert BLOCKS < 2**9 and BLOCKS*WIDTH < 2**24
    # Two endpoints in the cyclotomic estimate. The modulus is below 2**H.
    log_limit = H*ln2
    log_min = (H-34)*ln2
    bracket = (log_limit/(8*arb.pi())+1/(4*arb.pi())+6/log_min
               +(1/(2*arb.pi())+3/log_min)*log_limit)
    assert 2*bracket < 2**30
    error_bits = START_BITS-1-H//2-30
    assert error_bits == 52_903_549
    plain = arb.const_euler().exp()*(high+1/(2*high))/log_min
    lower_product = (20*ln2-1/(40*ln2))/(high+1/(2*high))
    assert lower_product > arb(".61") and -lower_product.log() < arb(".5")
    assert two**(-200)/factorial(200)+two**(32*200+1-START_BITS) < two**-1000
    assert two**-error_bits*BLOCKS*log_limit < two**-1000
    eta = two**-560
    print("small modulus bits, AP margin, base cap", small_bits, error_bits, float(plain))
    for rows, mean, h, bits in PLANS:
        s = rows*WIDTH
        assert s < SMALL and s*reciprocal*(1+1/arb(SMALL)) < mean
        assert mean < h < 2*mean
        exponent = (h*(arb(h)/mean).log()+mean-h)/ln2
        assert exponent > 560
        # Charge the labelled positive support and two copies of the blank kernel.
        c = arb(SMALL+1)/(SMALL-s)
        count = h*(1+(arb(PRIMES)*s/h).log())/ln2
        weighted = count+h*c.log()/ln2
        total = small_bits+bits+9+BLOCKS+24+count+2*weighted
        assert total < error_bits-100_000
        assert 113_000_000+small_bits+bits+3*32*h < H
        assert small_bits+bits+9 < START_BITS-100_000_001
        bonus = (arb(bits)/(32*(LIMIT-1))).exp()
        cap = plain*bonus/(1-eta)
        print("rows, exponent, endpoint slack, cap", rows,
              float(exponent), float(error_bits-total), float(cap))
        assert cap < arb("1.719e-7")
        if rows == 40:
            reserve = two**-234
            assert cap+reserve < arb("1.71744984e-7")
            assert 3*cap+reserve < arb("5.15234950e-7")
            assert 2_911_293*cap+reserve < arb(".5")
            # Compare against a fixed slot given survival, using a relative
            # allowance for the finite prime count and survival endpoints.
            ratio = H*bonus/((H-34)*(1-eta))
            assert ratio*(1+two**-100)+two**-200 < arb("1.000003741")
            print("three guesses, relative to survival, 50% necessary guesses",
                  float(3*cap), float(ratio), (1/(2*cap)).floor().unique_fmpz()+1)


def blank_kernel():
    """Sum the square over exact, non-identical Bernoulli variables."""
    checked = 0
    for rates in ((F(0), F(3, 4), F(1, 6), F(3, 10), F(1, 3)),
                  (F(1, 4), F(1, 6), F(1, 10), F(1, 12), F(1, 16))):
        n = len(rates)
        blank = prod(1-r for r in rates)
        for h in range(n+1):
            support = [j for k in range(h+1) for j in combinations(range(n), k)]
            norm = sum(prod(rates[i]/(1-rates[i]) for i in j) for j in support)
            moment = cdf = 0
            for bits in product((0, 1), repeat=n):
                prob = prod(r if bit else 1-r for r, bit in zip(rates, bits))
                values = [(r-bit)/(1-r) for r, bit in zip(rates, bits)]
                kernel = sum(prod(values[i] for i in j) for j in support)
                square = F(kernel, norm)**2
                assert square >= (sum(bits) == 0)
                moment += prob*square
                if sum(bits) <= h:
                    cdf += prob
                t = F(1, 5)
                tail = sum(comb(sum(bits), k)*t**k for k in range(h+1))
                assert tail >= (sum(bits) >= h)*(1+t)**h
                checked += 1
            assert moment*norm == 1 and norm*blank == cdf
    print("blank kernel and tail checks", checked)


def adaptive_paths():
    """Compare enumeration to one cylinder per leaf for a two-query cubic toy."""
    primes = (7, 11, 13)
    counts = leaves = repeated = simultaneous = 0
    modulus = 61
    for start in (0, 10, 23, 37, 55, 60):
        # Each row uses the same frozen wrap as at this seed.
        shifts = []
        for j in range(5):
            x = polynomial([start, 3, 5, 7], j) % modulus
            y = polynomial([7, 2, 1, 4], j) % modulus
            shifts.append([5+6*(x-start+i*y) for i in range(3)])

        def hits(p, value, j):
            return tuple(i for i, shift in enumerate(shifts[j]) if (shift+6*value) % p == 0)

        first = start % 2
        paths = Counter()
        admissible = Counter()
        for word in product(*(range(p) for p in primes)):
            head = tuple(hits(p, a, first) for p, a in zip(primes, word))
            second = 2+sum(i+1 for group in head for i in group) % 3
            tail = tuple(hits(p, a, second) for p, a in zip(primes, word))
            path = second, head, tail
            paths[path] += 1
            counts += 1
            repeated += any(sum(i in group for group in head) > 1 for i in range(3))
            simultaneous += any(len(group) > 1 for group in head+tail)
            # The selected target may lie outside both observed rows.
            target = shifts[(second+2) % 5][sum(map(len, tail)) % 3]
            admissible[path] += all((target+6*a) % p for p, a in zip(primes, word))
        for path, weight in paths.items():
            second, head, tail = path
            target = shifts[(second+2) % 5][sum(map(len, tail)) % 3]
            original = conditioned = 1
            for p, one, other in zip(primes, head, tail):
                allowed = [a for a in range(p) if hits(p, a, first) == one
                           and hits(p, a, second) == other]
                assert len(allowed) == 1 or not (one or other)
                original *= len(allowed)
                conditioned *= sum((target+6*a) % p != 0 for a in allowed)
            assert original == weight and conditioned == admissible[path]
            leaves += 1
    assert repeated and simultaneous
    print("words, paths, repeated hits, simultaneous hits", counts, leaves, repeated, simultaneous)


if __name__ == "__main__":
    ctx.prec = 192
    physical_bounds()
    blank_kernel()
    adaptive_paths()

"""Price weighted-prime and translated cubic probes, with finite sampling controls."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import comb, expm1, log1p
from random import Random
from time import perf_counter

from binomial_bounds import RATE
from cubic_price import ROUNDS, TINY, overrun_bound, retained_lower
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI, LO, YEAR
from structure import primes_through


BITS = 192
X = 1 << BITS
SCALE = 1 << 128
TICKETS = 1 << 96
LIMIT = 1 << 21
SMALL = primes_through(257)
TV = Q(1, 10**13)


def log_series(a, b):
    """Lower fixed-point approximation to log((b+a)/(b-a)) for 0 <= a/b <= 1/3."""
    assert 0 <= 3*a <= b
    term = SCALE*a//b
    result = 0
    for j in range(1, 80, 2):
        result += term//j
        term = term*a*a//(b*b)
    return 2*result


LOG_TWO = log_series(1, 3)


def threshold(n, x):
    shift = n.bit_length()-1
    base = 1 << shift
    log_n = shift*LOG_TWO+log_series(n-base, n+base)
    return TICKETS*n*(x*x-n*n)*log_n//(134*x**3*SCALE)


def strong_filter(n, rng, counts):
    if n <= SMALL[-1]:
        return n in SMALL
    if any(n % p == 0 for p in SMALL):
        return False
    power = n-1
    steps = (power & -power).bit_length()-1
    power >>= steps
    for _ in range(64):
        counts["strong tests"] += 1
        witness = rng.randrange(2, n-1)
        value = pow(witness, power, n)
        if value in (1, n-1):
            continue
        for _ in range(steps-1):
            value = value*value % n
            if value == n-1:
                break
        else:
            return False
    return True


def draw_bank(length, rng, counts):
    """Sample up to length weighted short arguments within the original attempt cap."""
    bank = []
    for _ in range(LIMIT):
        counts["proposals"] += 1
        n = rng.getrandbits(BITS)
        ticket = rng.getrandbits(96)
        if ticket*X**3 >= TICKETS*n*(X*X-n*n):
            continue
        if strong_filter(n, rng, counts) and ticket < threshold(n, X):
            bank.append(n)
            if len(bank) == length:
                break
    return bank


def sampling():
    with localcontext() as context:
        context.prec = 70
        for x in (256, 4096):
            for p in primes_through(x):
                weight = Decimal(p)*(x*x-p*p)*Decimal(p).ln()/(134*x**3)
                assert 0 <= weight*TICKETS-threshold(p, x) < 2
    counts = Counter()
    rng = Random(20261216)
    start = perf_counter()
    bank = draw_bank(ROUNDS+1, rng, counts)
    assert len(bank) == ROUNDS+1
    products = [bank[0]**j*b for b in bank[1:] for j in range(3)]
    assert max(products) < X**3
    print("diagnostic bank", dict(counts), "largest bits", max(products).bit_length(),
          "seconds", perf_counter()-start)


def bias():
    root = 1 << (BITS//2)
    log_x = BITS*HI
    log_f = 4*(N_BITS+28)*HI
    assert log_x < 134
    mass = Q(3, 32)*((X//4)*LO-log_x)-root*log_x
    assert mass > Q(16, 1000)*X
    # GRH explicit formula for a primitive even cubic character, then drop prime powers.
    error = (Q(2, 3)*log_f+2+log_x)*root+2
    assert error*100/X < Q(1, 10**15)
    missing = 100*log_f/X
    assert missing < Q(1, 2**150)
    # Ticket rounding, normalization, and the missing mass at zero labels.
    roundoff = Q(2*13400, TICKETS)
    assert roundoff < Q(1, 2**80)
    assert 81*(error*100/X+missing)+missing+roundoff < TV
    assert Q(LIMIT, 13400)-Q(2*LIMIT, TICKETS) > 150
    assert Q(129**2, 300) > 79*HI
    assert LIMIT*Q(1, 4**64) <= Q(1, 2**107)
    print("weighted mass/X, GRH bias, missing mass, sampler TV",
          float(mass/X), float(error*100/X), float(missing), float(roundoff))


def price(name, mean, overrun, composite, failure, lower):
    risk = overrun+SUPPLY*composite+failure
    chance = lower-risk
    print(name, "mean, cap risk, any false, other failure, conditional chance",
          *map(float, (mean, overrun, SUPPLY*composite, failure, chance)))
    assert chance > Q(1, 2)
    for half in (0, Q(1, 4), Q(1, 2), 1):
        sensitivity = sum(-expm1(SUPPLY*log1p(-float(RATE*Q(2, 3)*(1+sign*half))))
                          for sign in (-1, 1))/2
        print("rate half-width, charged sensitivity", float(half), sensitivity-float(risk))


def weighted():
    # The chosen pair forces two initial zeros in two of nine cases per round.
    mean = 1+Q(4, 9)*Q(25, 9)*Q(3, 2)
    overrun = overrun_bound(mean, 61, 3, ROUNDS+1, per_word=TV)
    composite = (Q(1, 3)+TV)**ROUNDS
    price("weighted GRH", mean, overrun, composite, Q(1, 2**78), retained_lower(TV))


def translated():
    pairs = comb(ROUNDS+1, 2)
    exceptional = pairs*BITS//28
    collision = Q(pairs, X)
    # At fixed distinct offsets pay for every position meeting a shift difference.
    saving = 8*(Q(1, 9)-Q(1, 2**14)-Q(2, BOUND))**2
    mean = 1+3*sum(Q(4, 9*3**r)+Q(4*r*r, BOUND) for r in range(ROUNDS))-saving
    overrun = overrun_bound(mean, 61, 3, 1, extra=61*exceptional)
    assert 1+200*HI < 2**8
    small = (Q(1, 3)+Q(1, 2**84))**ROUNDS
    large = Q(4, 9*3**ROUNDS)+Q(4*ROUNDS, 3*2**50)+pairs*(Q(1, 2**100)+Q(1, X))
    composite = max(small, large)+TINY
    # Every prime challenge is nonzero apart from at most 20 specified origins.
    failure = collision+SUPPLY*(ROUNDS*TINY+TINY)
    print("translated exceptional slots, saving, small and large", exceptional,
          *map(float, (saving, small, large)))
    price("translated", mean, overrun, composite, failure, retained_lower())
    print("translated bytes", (4*(N_BITS+28)+128+7)//8+ROUNDS*(BITS//8))


def allowance():
    proof = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*proof
        print("product ratio, seconds per call before and after three products",
              ratio, float(room/(3*SUPPLY)), float(room/(3*SUPPLY)-3*ratio*SQUARE_SECONDS))


if __name__ == "__main__":
    bias()
    weighted()
    translated()
    allowance()
    sampling()

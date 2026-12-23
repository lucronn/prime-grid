"""Cost of short return filters and bounds for arbitrary sets of exponent primes."""
from math import gcd, lcm
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_proth_diagonal import CENTER, STRIDE, refined_mask
from grid_proth_rising import STOP, remaining_mask
from proth_binary_interval import LIMIT
from proth_interval_budget import (
    ARCHIVE, SLOTS, TEST, YEAR, error, eta, fallback, initial_product, mertens,
)


def diagonal(start, stop):
    """The same diagonal and extension as the trit experiment."""
    values = []
    for k in range(start, stop):
        odd = k // (k & -k)
        if odd % 6 == 5 and (k & -k).bit_length() % 2 == 1:
            values.append(1 + STRIDE*k)
    return values


def direct(numbers):
    return [n for n in numbers if pow(3, (n-1)//2, n) == n-1]


def screen(numbers, bound):
    """Keep labels whose base-three return has no common divisor with n."""
    exponent = lcm(*range(1, bound+1))
    assert exponent % STRIDE
    return [n for n in numbers if gcd(pow(3, exponent, n)-1, n) == 1]


def timing(numbers, truth):
    bounds = (0, 2, 3, 4, 5, 7, 10, 16, 32, 64)
    durations = {bound: [] for bound in bounds}
    survivors = {}
    for first in range(len(bounds)):
        for bound in bounds[first:] + bounds[:first]:
            start = process_time()
            remaining = screen(numbers, bound) if bound else numbers
            proven = direct(remaining)
            durations[bound].append(process_time()-start)
            assert proven == truth
            survivors[bound] = len(remaining)
    for bound in bounds:
        print("Bound, survivors, median ms including proof", bound,
              survivors[bound], round(1000*median(durations[bound]), 4))


def controls():
    train = diagonal(1, CENTER+1)
    test = diagonal(CENTER+1, 2*CENTER+2)
    for numbers in (train, test):
        truth = [n for n in numbers if fmpz(n).is_prime()]
        assert (len(numbers), len(truth)) in [(3636, 558), (3643, 525)]
        print("Diagonal controls", len(numbers), "prime", len(truth))
        timing(numbers, truth)
        # A second check identifies the complete set of usable small divisors.
        # Beyond the tested n, any prime in the product is irrelevant.
        for bound in (4, 5, 7, 10):
            power = 3**lcm(*range(1, bound+1))-1
            expected = [n for n in numbers if gcd(n, power) == 1]
            assert screen(numbers, bound) == expected


def log_product(a, z):
    """Bound the tilted Euler product on any set of at most 2^a primes."""
    assert a >= 78
    log_y = (a+(2*a).bit_length())*arb(2).log()
    assert log_y < 2*a
    delta = z/log_y
    assert 0 < delta < arb("0.1")
    integral = arb(0)
    term = arb(1)
    for k in range(1, 81):
        term *= z/k
        integral += term/k
    assert z < 8
    integral += 2*term*z/(81*81)
    moment = (integral + 4*(z.exp()-1)/log_y)/(2-arb(2)**delta)
    upper = arb.const_euler()+log_y.log()+arb("0.2")/log_y**2 + moment
    return delta/2, upper


def tail(a, c, b, tilt):
    """An upper bound on sum 1/(q-1), including primes dividing either base limb."""
    assert c < b
    s, log_z = log_product(a, arb(tilt))
    constant = 1/(arb(1).exp()*s)+arb(2).log()
    ratio = arb(2)**(c-b)/b
    return constant*log_z.exp()*(2*ratio)**s + 2*ratio


def coverage(a, c, b, tilt):
    """Fraction of primes between X and 2X, X=2^b, covered by the returns."""
    s, log_z = log_product(a, arb(tilt))
    ratio = arb(2)**(c-b)/b
    return 2*(b+1)*(arb(2)**(1-s)*log_z.exp()*ratio**s+2*ratio)


def character_ratio(x):
    """No GRH. Use a positive Euler product at 1+1/(2 log x)."""
    ell = x.log()
    period_sum = arb(300_000).log()
    assert 1 + period_sum + period_sum**2/2 < 100
    assert 5*arb.pi()/101 > arb("0.155")
    L_correction = 1 + arb(100)/(2*ell*arb("0.155"))
    numerator = (1+2*ell)*(1+3/ell).exp()*L_correction
    denominator = 1 + (25*x/arb(LIMIT)).log()
    return numerator / mertens(x, -1) * mertens(x, 1)/denominator * (4/(x-2)).exp()


def union_cap(p, trials):
    return 1 - (1-p)**trials + error(trials*p)


def threshold(p):
    trials = int((arb("0.5").log()/(1-p).log()).ceil().unique_fmpz())
    while union_cap(p, trials-1) >= arb("0.5"):
        trials -= 1
    assert union_cap(p, trials-1) < arb("0.5") <= union_cap(p, trials)
    return float(100*union_cap(p, SLOTS)), trials, (trials*TEST)//YEAR


def cost(b, reciprocal, lower):
    x = arb(2)**b
    rate = arb("1.20e-7") * mertens(x, 1) / lower
    rate *= (arb(1)/(LIMIT-2) + 2*reciprocal*x/(x-2)).exp()
    return [threshold(rate*ratio) for ratio in (character_ratio(x), eta(x).exp())]


def bounds():
    before = refined_mask()
    after = remaining_mask()
    assert int(before.sum()) == 7_382_624 and (before | ~after).all()
    count = int(after.sum())
    assert count == 7_152_386
    lower, upper = initial_product()
    low = arb("1.20e-7")*mertens(STOP, -1)/upper * (-eta(STOP)).exp()
    high = arb("1.20e-7")*mertens(STOP, 1)/lower
    high *= (arb(1)/(LIMIT-2) + arb(2*ARCHIVE)/(STOP-3) + eta(STOP)).exp()
    print("Rising mask, lower and upper rate under GRH", low, high)
    print("Rising mask, whole list range", 1-(1-low)**count-error(count*high),
          union_cap(high, count))
    print("Rising mask, percent ceiling in 13, tests, T4-years", threshold(high))
    fallback()  # Check the reused character sum and small class number bounds.
    assert SLOTS == 13 and arb(260*10**12)*YEAR < arb(2)**78
    for a, c, b, tilt in (
        (78, 78, 1270, "2.85"),
        (236, 78, 3670, "3.15"),
        (88_000, 88_000, 1_970_000, "3.73"),
        (440_000, 440_000, 10_600_000, "3.85"),
    ):
        weight = tail(a, c, b, tilt)
        print("Budgets, cutoff, reciprocal upper", a, c, b, float(weight))
        print("No GRH, GRH (percent in 13, tests, T4-years)", cost(b, weight, lower))
    for b, weight in [(224, "0.00546"), (288, "0.00988")]:
        print("Grid smooth bounds", b, cost(b, arb(weight), lower))
    for a, c, b, tilt, bits in (
        (78, 78, 2048, "3.45", 17),
        (78, 78, 4096, "3.9", 81),
        (236, 78, 8192, "4.15", 44),
        (78, 78, 10_000_000, "3.9", 327_000),
        (300_000, 300_000, 10_000_000, "4.25", 24),
    ):
        fraction = coverage(a, c, b, tilt)
        assert fraction < arb(2)**(-bits)
        print("Covered prime log2 fraction <", a, b, float(fraction.log()/arb(2).log()))


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    begin = process_time()
    bounds()
    controls()
    print("CPU s", process_time()-begin)

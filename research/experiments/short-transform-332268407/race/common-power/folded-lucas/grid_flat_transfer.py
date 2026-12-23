"""A two-sided probability bound for arbitrary prechosen divisibility screens."""
from fractions import Fraction
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_reciprocal_wide import BITS, HEIGHT, LEAVES, LOWER, N, UPPER

SIEVE_BITS = 9_700_000
DIVISOR_BITS = 105_700_000
BUDGET_EXP = 9_684_211
LENGTH_BITS = N-UPPER-1
PROPOSALS = 2**30


def moment_tail(bits):
    """Exponential bound for the missing part of the Selberg weight sum."""
    v = bits*arb(2).log()
    x = 27*arb(2).log()
    bounds = (arb("1.001"), arb("0.501"), arb("0.335"))
    assert 2**27 > 122_568_683 and arb("0.05")/x**2 < arb("0.0002")
    for j, bound in enumerate(bounds, 1):
        small = (1+x)*(x/v)**j
        large = arb("1.0002")*(1/v+arb(1)/j)
        assert small+large < bound
    t = arb("3.5")
    exponent = (t*bounds[0] + t*t/2*bounds[1]
                + (t.exp()-1-t-t*t/2)*bounds[2] - t*DIVISOR_BITS/bits)
    return exponent.exp()


def mertens(log_x, sign):
    return arb.const_euler().exp()*log_x*(1 + sign*arb("0.2")/log_x**2)


def bounds():
    two = arb(2)
    alpha = arb("0.85")
    assert discrepancy(alpha)+step_distribution(alpha) < two**-38
    assert N == 332_192_810 and HEIGHT == N+44 and 3*LOWER > HEIGHT
    assert N*two.log() > 100_000_000*arb(10).log()
    assert (N+1)*two.log() < 100_000_001*arb(10).log()
    assert two*LEAVES/(two**(BITS-1)-1) < two**-492
    assert PROPOSALS*LEAVES*two**(1-BITS) < two**-460
    error = 6*arb("0.05")/((N-1)*two.log())**2 + two**-54
    assert error < two**-50
    assert LENGTH_BITS == 221_243_945
    assert SIEVE_BITS + 2*DIVISOR_BITS - LENGTH_BITS < -140_000
    assert BUDGET_EXP - SIEVE_BITS + 1 < -15_000
    tail, early = moment_tail(SIEVE_BITS), moment_tail(SIEVE_BITS//2)
    v = SIEVE_BITS*two.log()
    full = mertens(v, 1)
    assert full < 12_000_000 and full/mertens(v/2, -1) < arb("2.001")
    upper = tail/(1-tail) + full*two**-140_000
    lower = (full*early/(1-early) + arb("1.001")*tail/(1-tail)
             + full*(two**-140_000+two**-15_000))
    assert max(upper, lower) < arb("4e-11")
    assert arb("0.693")*arb("1.0002") < two.log() < arb("0.694")*arb("0.9998")
    assert 250_000_000*(2*HEIGHT+1) < 2**58
    print("Selberg tails, relative errors", tail, early, upper, lower)


def rates(bits, product_budget):
    """Lower via a primorial. Upper also covers arbitrary products at that budget."""
    assert 28 <= bits <= BUDGET_EXP-2
    two = arb(2)
    low = high = bits*two.log()
    if product_budget:
        low += arb("0.693").log()
        high += arb("0.694").log()
    assert low > 27*two.log() and high < SIEVE_BITS*two.log()
    slack = arb("4e-11")
    a = mertens(low, -1)*(1-two**-50)/((N+1)*two.log()*(1+slack))
    b = mertens(high, 1)*(1+two**-50)*(1+two**-492)/(N*two.log()*(1-slack))
    expected = PROPOSALS*(1-slack)/mertens(high, 1)
    return a, b, expected


def campaign(bits, trials, product_budget):
    a, b, expected = rates(bits, product_budget)
    assert expected > trials
    exhaustion = (-(expected-trials)**2/(2*expected)).exp()
    assert exhaustion < arb(2)**-40
    loss = arb(2)**-37
    return 1-(1-a)**trials-loss, 1-(1-b)**trials+loss


def crossings():
    half = arb("0.5")
    for trials, depth in [(13, 9_684_209), (14, 9_009_473), (365, 353_858)]:
        for budget in (False, True):
            bits = depth + int(budget and trials == 365)
            before = campaign(bits-1, trials, budget)[1]
            after = campaign(bits, trials, budget)[0]
            assert before < half < after
            print("Product" if budget else "Cutoff", trials, bits, before, after)
    for budget, bits in [(True, 58), (False, 28), (False, 64), (False, 84),
                         (False, 128), (False, 1024), (False, 100_000)]:
        a, b, _ = rates(bits, budget)
        loss = arb(2)**-37
        least = int(((half+loss).log()/(1-b).log()).ceil().unique_fmpz())
        enough = int(((half-loss).log()/(1-a).log()).ceil().unique_fmpz())
        assert campaign(bits, least-1, budget)[1] < half
        assert campaign(bits, enough, budget)[0] > half
        print("Budget" if budget else "Cutoff", bits, least, enough,
              "14-pick upper", campaign(bits, 14, budget)[1])


def small():
    """Exhaust a reduced interval and compare both directions of the sieve."""
    factors = (29, 31)
    q = prod(factors)
    x = 2**22
    start = (x-1)//q + 1
    length = x//q
    labels = [1+q*h for h in range(start, start+length)]
    assert x < min(labels) < max(labels) <= 2*x < q**3
    prime = {n for n in labels if fmpz(n).is_prime()}
    for n in labels:
        assert (n in prime) == any(verify(n, factors, b) for b in range(2, 8))
    lines = ((2, 7), (q, 1+q*6), (-11, 123_457), (0, 3*13*19))
    screen = prod(abs(q*b-a) for a, b in lines)
    for h, n in enumerate(labels, start):
        assert all(gcd(n, a*h+b) == 1 for a, b in lines) == (gcd(n, screen) == 1)

    pool = (2, 3, 5, 7, 11, 13, 17, 19)
    level = 12
    for mask in range(1 << len(pool)):
        chosen = [p for i, p in enumerate(pool) if mask >> i & 1]
        divisors = {1: Fraction(1)}
        lower = Fraction(1)
        ideal = Fraction(1)
        for p in chosen:
            # A union over first exclusions, each majorized by the preceding sieve.
            lower -= 1/(p*sum(divisors.values())) + Fraction(level**2, length)
            divisors.update({p*d: mass/(p-1) for d, mass in divisors.items() if p*d <= level})
            ideal *= Fraction(p-1, p)
        upper = 1/sum(divisors.values()) + Fraction(level**2, length)
        probability = Fraction(sum(gcd(n, prod(chosen)) == 1 for n in labels), length)
        assert lower <= probability <= upper and lower <= ideal <= upper
    print("Small labels, certified primes, masks", length, len(prime), 1 << len(pool))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    start = process_time()
    bounds()
    crossings()
    small()
    print("CPU seconds", process_time()-start)

"""Finite-pool and staged budgets for a hypothetical perfect divisor filter."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
import json
from math import comb, perm
from pathlib import Path


HERE = Path(__file__).resolve().parent
N = 5_262_516
DEPTH = 31
EXPONENT = 332_192_807
YEAR = 365*86_400 - 1_000
TEST = json.loads((HERE/"shift_budget.json").read_bytes())["result"]["seconds_per_proof_slot"]
CHECK = 564_000
LOW, HIGH = Decimal("165e-9"), Decimal("167e-9")
GAMMA = Decimal("0.57721566490153286060651209008240243104215933593992")
HALF = Decimal("0.5")
RISK = Decimal("0.005")


def success(bits, p, trials, price=Decimal(0), check=CHECK, pool=N):
    """IID chance with immediate proof attempts. A price of zero preloads the pool."""
    survival = Decimal(DEPTH)/bits
    rate = p/survival
    if not 0 < rate <= 1 or not 0 < survival < 1 or price < 0:
        raise ValueError("inconsistent rates or price")
    result = Decimal(0)
    failed = Decimal(1)
    for j in range(1, trials+1):
        available = YEAR-check-j*TEST
        if available < 0:
            break
        n = min(pool, int(available//price)) if price else pool
        if n < j:
            break
        # Binomial CDF through j-1.
        weight = (1-survival)**n
        cdf = weight
        for i in range(1, j):
            weight *= (n-i+1)*survival/(i*(1-survival))
            cdf += weight
        result += rate*failed*(1-cdf)
        failed *= 1-rate
    return result


def crossing(p, trials=13, price=Decimal(0), check=CHECK):
    """First integral cutoff at fixed price. Deeper filtering only removes composites."""
    left, right = DEPTH+1, 60_000_000
    if not success(left, p, trials, price, check) < HALF <= success(right, p, trials, price, check):
        raise ValueError("cutoff outside search bracket")
    while right-left > 1:
        middle = (left+right)//2
        if success(middle, p, trials, price, check) >= HALF:
            right = middle
        else:
            left = middle
    return right


def by_count(bits, p, trials):
    """Independent calculation by conditioning on the exact survivor count."""
    survival = Decimal(DEPTH)/bits
    miss = 1-p/survival
    # Charge every draw for all slots, then correct the short draws.
    result = 1-miss**trials
    for j in range(trials):
        weight = comb(N, j)*survival**j*(1-survival)**(N-j)
        result -= weight*(miss**j-miss**trials)
    return result


def stage_cost(cutoffs, prices, risk=RISK):
    """Charge a nonnegative price per input at each depth, all in the same units."""
    cutoffs = tuple(cutoffs)
    prices = tuple(Decimal(str(value)) for value in prices)
    risk = Decimal(str(risk))
    if not cutoffs or len(cutoffs) != len(prices) or any(value < 0 for value in prices):
        raise ValueError("one nonnegative price per cutoff required")
    if not 0 < risk < 1 or any(b <= a for a, b in zip((DEPTH,)+cutoffs, cutoffs)):
        raise ValueError("require a risk in (0,1) and increasing cutoffs above 31")
    means = [Decimal(N)]
    caps = [N]
    logtail = (Decimal(max(1, len(cutoffs)-1))/risk).ln()
    for depth in cutoffs[:-1]:
        mean = Decimal(N*DEPTH)/depth
        means.append(mean)
        margin = logtail/3 + (2*mean*logtail+logtail**2/9).sqrt()
        cap = min(N, int(mean+margin))
        excess = cap+1-mean
        if excess**2 < 2*logtail*(mean+excess/3) and cap < N:
            raise ArithmeticError("Bernstein cap")
        caps.append(cap)
    average = sum(a*b for a, b in zip(prices, means))
    budget = sum(a*b for a, b in zip(prices, caps))
    return caps, average, budget


def prime_floor():
    # Independent lower comparison through degree 12, with two error charges.
    low, high = Fraction(LOW), Fraction(HIGH)
    independent = sum((-1)**(i-1)*comb(N, i)*low**i for i in range(1, 13))
    tail = comb(N, 13)*high**13
    loss = sum(comb(N, i)*high**i*comb(i, 2)/(2**28-i-1) for i in range(1, 13, 2))
    return independent-tail-loss


def shuffled_floor(bits, slots, order):
    """Use a survivor factorial moment to charge primes missed by a random shuffle."""
    if not 1 <= order <= slots:
        raise ValueError("invalid moment order")
    d = slots+1
    # Stop at the peak of (1-slots/d)/(d)_order. See the adjacent-ratio proof.
    while order*d*d + (order-slots-order*slots)*d - slots < 0:
        d += 1
    factor = Fraction(d-slots, d*perm(d, order))
    return prime_floor() - factor*perm(N, order)*Fraction(DEPTH, bits)**order


def controls():
    # For depth 62 each of four equiprobable outcomes is either a prime,
    # a surviving composite, or one of two outcomes discarded by the filter.
    for slots in (1, 2, 3):
        for price in (0, 4_000_000):
            hits = 0
            for labels in product(range(4), repeat=7):
                tests = 0
                for i, state in enumerate(labels, 1):
                    if state > 1:
                        continue
                    tests += 1
                    if tests > slots or i*price+tests*TEST+CHECK > YEAR:
                        break
                    if state == 0:
                        hits += 1
                        break
            assert success(62, Decimal("0.25"), slots, Decimal(price), pool=7) == Decimal(hits)/4**7


def replay():
    controls()
    p = GAMMA.exp()*DEPTH/EXPONENT
    unlimited = DEPTH*(1-Decimal(2)**(-Decimal(1)/13))/p
    print("Unlimited-pool cutoff", float(unlimited))
    for rate, expected in ((LOW, 10_135_566), (p, 10_037_461), (HIGH, 9_974_899)):
        b = crossing(rate)
        assert b == expected
        for a in (b-1, b):
            assert abs(success(a, rate, 13)-by_count(a, rate, 13)) < Decimal("1e-40")
        print("13 tests", float(rate), b, float(Decimal(N*DEPTH)/b), float(success(b, rate, 13)))
    assert crossing(p, 12, check=TEST) == 10_897_520
    print("Filter seconds per input", (YEAR-CHECK-13*TEST)/N, (YEAR-13*TEST)/N)
    price = Decimal("3.742")
    print("Streaming cutoffs", crossing(p, price=price), crossing(LOW, price=price))
    print("Joint model", float(prime_floor()), float(shuffled_floor(14_000_000, 13, 4)))

    depths = [DEPTH*3**j for j in range(1, 14)]
    caps, average, budget = stage_cost(depths, depths)
    assert int(average.to_integral_value()) == 6_362_381_844 and budget == 7_994_582_622
    assert stage_cost(depths, [1]*len(depths))[2] == sum(caps) == 7_906_142
    print("Stage caps", caps, "nominal and capped bit costs", float(average), int(budget))
    print("Five-slot limit in seconds per call", (YEAR-CHECK-5*TEST)/sum(caps))
    for slots in (3, 4, 5):
        chance = success(depths[-1], LOW, slots)-RISK
        rates = [float(1000*(YEAR-check-slots*TEST)/budget) for check in (CHECK, TEST)]
        print("Slots, IID floor, ms per bit", slots, float(chance), *rates)
    weak = shuffled_floor(depths[-1], 5, 3)-Fraction(RISK)
    assert weak > Fraction(525, 1000)
    print("Five-slot joint floor", float(weak))


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 55
        replay()

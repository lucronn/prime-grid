"""First-moment ceiling for coarse ranking and optimistic full-sieve prices."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import product
from math import comb

from prime_norm_window_wheel_exponentfold import PRICE, R, YEAR
from prime_norm_window_wheel_unitsieve import EULER, LOSS, END, LINK, RAW, WEIGHTS


SIZES = (2695948, 3325774, 2437957, 2467161, 4025278, 3785879, 2081384, 2000077)
TARGET = 138000*YEAR
RESERVE = 75*86400
TF19_PRIMES = 43390


def chances(n, h, k):
    return Fraction(comb(n-h, k), comb(n, k))


def check_sampling():
    tested = tight = 0
    for n, m in product(range(1, 8), repeat=2):
        for h, j in product(range(n+1), range(m+1)):
            for k, l in product(range(n+1), range(m+1)):
                hit = 1-chances(n, h, k)*chances(m, j, l)
                bound = Fraction((h+j)*(k+l), min(m, n))
                assert hit <= bound
                tested += 1
                tight += 0 < hit == bound
    print("sampling tests, positive ties", tested, tight)


def required(n):
    return 1-((D(".5")-LOSS).ln()/n).exp()


def tests(rate):
    threshold = (D(".5")-LOSS).ln()/(1-rate).ln()
    n = int(threshold.to_integral_value(rounding=ROUND_CEILING))
    assert (1-rate)**n <= D(".5")-LOSS < (1-rate)**(n-1)
    return n


def annual(step, fixed):
    fastest = (2*R-1)*step
    slowest = (2*(END-1)-1)*step
    budget = YEAR-RESERVE
    cap = int(budget/fastest)-1
    replay = slowest+1+D(".003")*max(WEIGHTS)
    primary = slowest+1+D(".002")*max(WEIGHTS)+D(8)/LINK
    actual = int((budget-fixed-replay)/primary)
    assert fixed+replay+actual*primary <= budget < fixed+replay+(actual+1)*primary
    assert (cap+1)*fastest <= budget < (cap+2)*fastest
    p = 19*EULER/(2*R+1)
    count = sum(SIZES)
    assert count == 22819458
    mean = count*p
    limit = mean*cap/min(SIZES)
    needed = (D(".5")+LOSS)*min(SIZES)/cap
    print("setup, fastest days, slowest days, caps", float(fixed), float(fastest/86400),
          float(slowest/86400), cap, actual)
    print("rate, required rate, enrichment, one in", float(p), float(required(cap)),
          float(required(cap)/p), float(1/required(cap)))
    print("mean, oracle upper, mean needed, ratio, max cell size", float(mean), float(limit),
          float(needed), float(needed/mean), float(mean*cap/(D(".5")+LOSS)))
    print("oracle primary lower bound",
          int(((D(".5")+LOSS)*min(SIZES)/mean).to_integral_value(rounding=ROUND_CEILING)))


def optimistic(step, fixed):
    per_power = (2*R-1)*step
    unit_rate = EULER/(2*R+1)
    fixed_cost = RESERVE+fixed
    log2 = D(2).ln()

    def proof(j):
        return fixed_cost+(1+tests(j*unit_rate))*per_power

    for budget in (TARGET, YEAR):
        count = int((budget-fixed_cost)/per_power)-1
        j = int((required(count)/unit_rate).to_integral_value(rounding=ROUND_CEILING))
        assert proof(j) <= budget < proof(j-1)
        print("budget, max primaries, depth, adjacent values in years",
              budget//YEAR, count, j, float(proof(j-1)/YEAR), float(proof(j)/YEAR))

    best = {}
    ceiling = D(0)
    best_depth = 0
    for j in range(19, 160):
        work = proof(j)
        visits = max(D(0), D(2)**j/(j*log2)-TF19_PRIMES)
        extra = {"phase": D(4**j-4**19)/4_000_000, "ns": visits/D(10)**9,
                 "us": visits/D(10)**6}
        for name, price in extra.items():
            value = (work+price, j)
            if name not in best or value < best[name]:
                best[name] = value
        if visits > 0 and (TARGET-work)/visits > ceiling:
            best_depth = j
            ceiling = (TARGET-work)/visits
        if (all(price > best[name][0] for name, price in extra.items())
                and ceiling and TARGET/visits < ceiling):
            break
    else:
        raise AssertionError("depth sweep did not close")
    print("depth cutoff", j, "price ceiling ns, depth", float(ceiling*10**9), best_depth)
    # All possible winning cutoffs have j >= 62, even granting free enumeration.
    assert proof(61) > TARGET >= proof(62)
    minimum = D(2)**62/(62*log2)-TF19_PRIMES
    for step_ns, t in ((D(1), 12800000), (D(".001"), 128000000)):
        short = D(2**36)+D(t*(t+1))/72
        limit = short/minimum+ceiling*10**9/(step_ns*t)
        print("step ns, short threshold, active fraction limit", step_ns, t,
              float(limit), "last band fraction", 4603/20390)
    for name, (price, depth) in best.items():
        print(name, "best floor years, depth, tests", float(price/YEAR), depth,
              tests(depth*unit_rate))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 65
        step = PRICE*128*96/(9*16*92)
        fixed = D(1000)+D(RAW)/1000+D(4**19)/4_000_000+D(8*RAW)/LINK
        check_sampling()
        annual(step, fixed)
        optimistic(step, fixed)

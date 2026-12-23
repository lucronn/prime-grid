"""Pairwise CRT sampling and one-year budgets for the free comparison."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import ceil, factorial, gcd
import sys

from flint import arb, ctx

from quantum import lower_bound
from shift_budget import HERE, M, PPB, SCALE, Rule, walk, walk_controls

WIDTH = M+31
SEED_BITS = 2*WIDTH+160
SECONDS_PER_SQUARE = 10
COMPOSITE_PPB = 750_000_001
PRIME_LIMIT = 16
DENSITY_UPPER = Fraction(161, 10**9)


def small_crt():
    """Enumerate scaled root pairs from a full short binary seed interval."""
    m = 2
    scale = 1 << (m//2)
    size = 1 << 15
    words = {}
    for k in (3, 5, 7, 9):
        n = (k << m)-1
        unit = k*k*scale
        assert gcd(unit, n) == 1 and unit**2 % n == k**3 % n
        words[n] = [unit*seed % n for seed in range(size)]
    checked = 0
    for a, b in combinations(words, 2):
        assert gcd(a, b) == 1
        counts = Counter(zip(words[a], words[b]))
        base, extra = divmod(size, a*b)
        assert len(counts) == a*b
        assert Counter(counts.values()) == {base: a*b-extra, base+1: extra}
        variation = Fraction(sum(abs(a*b*c-size) for c in counts.values()), 2*size*a*b)
        assert variation == Fraction(extra*(a*b-extra), size*a*b)
        assert variation < Fraction(a*b, size)
        checked += size
    return checked


def retention_bounds(keep):
    """Lower bounds on a hit among k primes knowing only two moments."""
    bounds = [Fraction(0)]
    for k in range(1, PRIME_LIMIT+1):
        options = []
        for m in range(1, k+1):
            # 1_{y>0} dominates this quadratic on every integer y.
            for y in range(k+1):
                assert 2*m*y-y*(y-1) <= m*(m+1)*int(y > 0)
            options.append((2*m*k*keep-k*(k-1)*keep**2)/(m*(m+1)))
        bounds.append(max(options))
    assert bounds == sorted(bounds) and bounds[-1] <= 1
    return bounds


def interval(value):
    return arb(value.numerator)/value.denominator


def hit_chance(n, density, bounds):
    """Sum monotone increments by binomial tails, crediting at most 16 primes."""
    d = interval(density)
    mass = (1-d)**n
    tail = arb(1)
    hit = arb(0)
    for k in range(1, len(bounds)):
        tail -= mass
        hit += tail*interval(bounds[k]-bounds[k-1])
        mass *= (n-k+1)*d/(k*(1-d))
    return hit


def campaign(plan, prime_rate, base):
    rule = Rule(**plan["rule"])
    n, cap, rounds = plan["count"], plan["cap"], rule.rounds
    assert n <= base["available_positions"]
    density = Fraction(base["density_per_quadrillion_floor"], 10**15)
    false, first, second, _ = walk(rule, COMPOSITE_PPB, True)
    keep_ppb = walk(rule, prime_rate, False)[0]*PPB//SCALE
    assert keep_ppb == plan["keep_ppb"]
    keep = Fraction(keep_ppb, PPB)
    bounds = retention_bounds(keep)
    hit = hit_chance(n, density, bounds)
    two_only = hit_chance(n, density, bounds[:3])
    # For two roots at each step the full pair of tapes has TV <= delta.
    delta = Fraction(2*rounds, 2**160)
    hit_loss = 2*PRIME_LIMIT**2*delta
    tail = (n*DENSITY_UPPER)**(PRIME_LIMIT+1)/factorial(PRIME_LIMIT+1)
    mean = Fraction(first, SCALE)
    m2 = Fraction(second, SCALE)
    margin = cap-PRIME_LIMIT*rounds-n*(mean+rounds*delta)
    variance = n*m2+3*(n*rounds)**2*delta
    assert margin > 0
    overrun = variance/margin**2
    false_risk = n*(Fraction(false, SCALE)+delta)
    assert false_risk < Fraction(1, 2**115)
    success = hit-interval(tail+hit_loss+overrun+false_risk)
    assert success > arb("0.5")
    squares = 2*rounds
    shared_seconds = SECONDS_PER_SQUARE*squares
    available = base["screening_seconds"]-shared_seconds
    return dict(rule=rule._asdict(), candidates=n, trial_cap=cap, keep_ppb=keep_ppb,
                first_two_hit_ppb_floor=lower_bound(two_only, PPB),
                pairwise_hit_ppb_floor=lower_bound(hit, PPB),
                prime_count_tail_per_quadrillion_ceiling=ceil(tail*10**15),
                composite_mean_millionths_ceiling=ceil(mean*10**6),
                composite_second_moment_millionths_ceiling=ceil(m2*10**6),
                overrun_ppb_ceiling=ceil(overrun*PPB),
                success_ppb_floor=lower_bound(success, PPB),
                shared_squares=squares, shared_square_seconds=shared_seconds,
                random_bytes=squares*ceil(Fraction(SEED_BITS, 8)),
                remaining_seconds=available,
                microseconds_per_trial_floor=available*10**6//cap)


def evaluate():
    base = json.loads((HERE/"screen_band.json").read_bytes())
    plans = json.loads((HERE/"adjacent_mirror.json").read_bytes())["result"]["campaigns"]
    assert M == 332192808 and 6*(2**27-1) < 2**30
    assert Fraction(3, 4)+Fraction(1, 2**59) < Fraction(COMPOSITE_PPB, PPB)
    density = Fraction(base["density_per_quadrillion_floor"], 10**15)
    assert interval(density) < arb.const_euler().exp()*30/(M+31)
    assert arb.const_euler().exp()*30/(M+30) < interval(DENSITY_UPPER)
    return dict(crt_seed_pair_checks=small_crt(), walk_checks=walk_controls(),
                width=WIDTH, seed_bits=SEED_BITS, composite_ppb=COMPOSITE_PPB,
                density_per_quadrillion_floor=base["density_per_quadrillion_floor"],
                screening_seconds=base["screening_seconds"],
                seconds_per_double_width_square=SECONDS_PER_SQUARE,
                exact=campaign(plans["exact"], PPB, base),
                noisy=campaign(plans["noisy"], 949_999_999, base))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and run with no arguments to replay")
    ctx.threads = 1
    ctx.prec = 192
    result = evaluate()
    path = HERE/"crt_cost.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

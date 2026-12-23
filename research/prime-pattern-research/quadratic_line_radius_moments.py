"""Joint upper sieve, sparse decoding probabilities and finite seed check."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, factorial, prod
from time import process_time

from flint import arb, ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_radius import ALLOWANCE, EXCEPTION_MASS, H, K_BITS, LOW, W, to_ball
from quadratic_line_radius_code import Decoder, LOW as MODULUS_LOW, Q, tag_checks
from structure import primes_through
from theta_check import shift_power

LEVEL = 41_146_000
WHEEL = 2**20
PAIR = Fraction("1.5e-12")
TRIPLE = Fraction("3.897e-18")
FOUR = Fraction("1.35e-23")


def finite_ideals():
    """Compare exact coefficient sums before and after simultaneous collapse."""
    limit = 2048
    coefficients = [0]*(limit+1)
    for q in range(1, limit+1, 2):
        sign = 1 if q % 8 in (1, 7) else -1
        for multiple in range(q, limit+1, 2*q):
            coefficients[multiple] += sign
    factors = {}
    for n in range(1, limit+1, 2):
        factors[n] = {int(p): int(e) for p, e in fmpz(n).factor()}
        local = prod(e+1 if p % 8 in (1, 7) else int(e % 2 == 0)
                     for p, e in factors[n].items())
        assert local == coefficients[n]
    ideals = {n: Fraction(count, n) for n, count in enumerate(coefficients) if count}
    primes = primes_through(limit)
    collisions = powers = failures = 0
    for z in (32, 128, 512, 2048):
        convolution = defaultdict(Fraction)
        rectangle = Fraction()
        for d, a in ideals.items():
            for e, b in ideals.items():
                if d*e > z:
                    break
                convolution[d*e] += a*b
                if d*d <= z and e*e <= z:
                    rectangle += a*b
                collisions += bool(factors[d].keys() & factors[e].keys())
        single = sum(a for d, a in ideals.items() if d*d <= z)
        mass = sum(convolution.values())
        assert mass > rectangle == single**2
        assert mass > sum(v for n, v in convolution.items() if max(factors[n].values(), default=1) == 1)
        for extra in (None, 17):
            active = {q for q in primes if 7 < q <= z and q % 8 in (1, 7) and q != extra}
            removed = Fraction(1)
            for q in primes:
                if q > z:
                    break
                if q != 2 and q not in active:
                    if q % 8 in (1, 7):
                        removed *= Fraction(q, q-1)**4
                    else:
                        removed *= Fraction(q*q, q*q-1)**2
            by_radical = defaultdict(Fraction)
            for n, weight in convolution.items():
                radical = prod(q for q in factors[n] if q in active)
                by_radical[radical] += weight
                powers += any(e > 1 for q, e in factors[n].items() if q in active)
            total = Fraction()
            for radical, weight in by_radical.items():
                primes_here = factors[radical]
                local_sum = prod(Fraction(q, q-1)**4-1 for q in primes_here)
                selberg = prod(Fraction(4, q-4) for q in primes_here)
                assert weight <= removed*local_sum <= removed*selberg
                failures += local_sum > prod(Fraction(2, q-2) for q in primes_here)
                total += selberg
            assert mass <= removed*total
        print("Level, full convolution, square cutoff", z, float(mass), float(rectangle))
    assert collisions and powers and failures
    print("Shared-prime pairs, repeated active powers, wrong root weights",
          collisions, powers, failures)


def joint_bound():
    log_two = arb(2).log()
    root = arb(2).sqrt()
    ell = (1+root).log()/root
    slope = ell/2-arb(2)**-20
    correction = (2*to_ball(EXCEPTION_MASS)*WHEEL/(WHEEL-1)).exp()
    deletion = ell*arb("24.69559772896267")/2*correction
    bits = K_BITS-H-2*14-10
    assert bits == 82_292_720 and 4*2**14 < WHEEL
    assert 1+LEVEL*log_two < 2**25
    print("Harmonic slope, deletion", slope.str(15), deletion.str(15))
    for order, cap in ((2, PAIR), (3, TRIPLE), (4, FOUR)):
        g_lower = (slope*(LEVEL-20*order)*log_two/deletion)**order/factorial(order)
        end_bits = bits-2*LEVEL-2*(2*order-1)*25
        bound = 1/g_lower+arb(2)**-end_bits
        assert end_bits >= 370 and bound < to_ball(cap)
        print("Order, G lower, endpoint bits, upper", order, g_lower.str(15),
              end_bits, bound.str(15))


def seed_survival():
    bits = K_BITS-H-2*13-10
    cutoff = 262_144
    mass = 2*(1+(5+2*cutoff*arb(2).log()).log())
    assert mass < 28
    tail = arb(28)**256/factorial(256)
    remaining = bits-256*(cutoff+1)-9
    assert remaining > 15_000_000
    floor = (-arb(28)*WHEEL/(WHEEL-2)).exp()
    assert floor > arb(2)**-41 and tail < arb(2)**-450
    relative = (tail+arb(2)**-500)/floor
    assert relative < arb(2)**-408
    print("Mass, truncation, endpoint bits, relative error",
          mass.str(10), tail.str(10), remaining, relative.str(10))


def categorical_check():
    # Empty, singleton, pair, bad pair, bad singleton.
    checks = 0
    for weights in ((4, 1, 2, 1, 1), (2, 2, 1, 1, 0), (1, 2, 0, 1, 1)):
        empty, single, pair, false_pair, false_single = weights
        total = sum(weights)
        for count in range(2, 6):
            spoiled = 0
            for labels in product(range(5), repeat=count):
                checks += 1
                if 1 in labels or 4 in labels or 2 not in labels:
                    continue
                if next(v for v in labels if v) == 3:
                    spoiled += prod(weights[v] for v in labels)
            upper = comb(count, 2)*pair*false_pair*(total-single)**(count-2)
            assert spoiled <= upper
    print("Categorical comparison words", checks)


def schedule(n, draws, method, mean=LOW*W):
    lam = n*mean/W
    beta = comb(n, 2)*PAIR
    gamma = comb(n, 3)*TRIPLE
    success = lam-(2 if method == "parity" else 1)*beta
    result = 1-(1-to_ball(success))**draws-to_ball(ALLOWANCE*n*draws/W)
    if method in ("list", "parity"):
        return result
    worst = beta/6
    end = 1-to_ball(success+2*worst)
    derivative = 2*to_ball(1-draws*worst)*end**(draws-1)-(1-end**draws)
    assert derivative > 0
    old = to_ball(comb(draws, 2)*beta**2/12)
    if method == "old":
        return result-old
    assert method == "word"
    extra = to_ball(comb(draws, 2)*gamma*beta)*(1-to_ball(lam-2*beta))**max(0, draws-2)
    assert extra <= old
    return result-extra


def critical_mean(n, method):
    # Adjacent steps of a millionth in W times the common per-slot mean.
    lo, hi = 600_000, 950_000
    while hi-lo > 1:
        mid = (hi+lo)//2
        if schedule(n, W//n, method, Fraction(mid, 10**6)) > arb(".5"):
            hi = mid
        else:
            lo = mid
    assert schedule(n, W//n, method, Fraction(lo, 10**6)) < arb(".5")
    assert schedule(n, W//n, method, Fraction(hi, 10**6)) > arb(".5")
    return hi


def response_prices(slots, calls):
    costs = []
    for doubling in (Fraction(), Fraction(1, 1000), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*doubling
        spare = 290*86400-2*path-Fraction(slots, 1000)
        costs.append(int(spare//calls))
    return costs


def budgets(n, draws, extra_calls):
    return response_prices(n*draws, draws+extra_calls)


def schedules():
    for r in (12, 13, 14):
        n = 2**r
        for method in ("list", "old", "word", "parity"):
            at_w = W//n
            floor = schedule(n, at_w, method)
            lo, hi = 1, at_w+32
            while hi-lo > 1:
                middle = (lo+hi)//2
                if schedule(n, middle, method) > arb(".5"):
                    hi = middle
                else:
                    lo = middle
            before, after = schedule(n, lo, method), schedule(n, hi, method)
            assert before < arb(".5") < after
            assert (floor > arb(".5")) == (r != 14 or method != "parity")
            extra = r if method == "parity" else 0
            print("Width, mode, W floor, crossing, before, after, critical millionths, seconds",
                  n, method, floor.str(13), hi, before.str(11), after.str(11),
                  critical_mean(n, method), budgets(n, hi, extra))
        print("Width, W word budgets", n, budgets(n, at_w, 0))


def wider_decoder():
    start = process_time()
    decoder = Decoder(16384)
    generated = process_time()-start
    pairs = [(j, 16383-j) for j in range(512)]
    answers = [decoder.encode(pair) for pair in pairs]
    start = process_time()
    assert [decoder.decode(word) for word in answers] == pairs
    seconds = process_time()-start
    tag_checks(decoder)
    for j in [*range(8192, 16384, 131), 16383]:
        assert decoder.tags[j] == shift_power(32, MODULUS_LOW, (Q-1)*((2*j+1)**2 % (Q+1)))
    print("Tags, mirrored reports, setup CPU, decode CPU", len(decoder.tags), len(pairs),
          generated, seconds)


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(160):
        finite_ideals()
        joint_bound()
        seed_survival()
        categorical_check()
        schedules()
        wider_decoder()

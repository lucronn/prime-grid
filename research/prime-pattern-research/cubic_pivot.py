"""Prime-ideal probes, local root certificates and conservative price bounds."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random
from time import perf_counter

from binomial_bounds import probability
from cubic_price import TINY, overrun_bound
from cubic_resolvent import jacobi, local, norm, primary, product_eis, remainder
from cubic_short import BITS, LIMIT, TICKETS, X, strong_filter, threshold
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI, YEAR
from structure import primes_through


LENGTH = 21
TV = Q(1, 10**16)


def generator(ell, w):
    """A primary generator of the prime ideal (ell, omega-w)."""
    a, b = (ell, 0), (-w, 1)
    while b != (0, 0):
        a, b = b, remainder(a, b)
    pi = primary(a)[1]
    assert norm(pi) == ell and (pi[0]+w*pi[1]) % ell == 0
    return pi


def conj(a):
    return a[0]-a[1], -a[1]


def symbol(value, ell, w):
    if value % ell == 0:
        return None
    return (1, w, w*w % ell).index(pow(value, (ell-1)//3, ell))


def polynomial(a):
    # 2A = x + y sqrt(-3). Return the denominator and numerator of h.
    x, y = 2*a[0]-a[1], a[1]
    return x*x+3*y*y, 2*(x*x-3*y*y)


def root_controls():
    counts = Counter()
    for p in primes_through(31)[2:]:
        sites = [(1+t, 2*t) for t in range(p) if (1+3*t*t) % p]
        labels = [local(a, p) for a in sites]
        expected = (p-(1 if p % 3 == 1 else -1))//3
        assert [labels.count(i) for i in range(3)] == [expected-1, expected, expected]
        for a, b in product(sites, repeat=2):
            for direction in (-1, 0, 1):
                pivot = {0: (1, 0), 1: b, -1: conj(b)}[direction]
                u = product_eis(a, pivot)
                label = (local(a, p)+direction*local(b, p)) % 3
                assert label == local(u, p)
                den, num = polynomial(u)
                assert den % p
                roots = [x for x in range(p) if (den*(x**3-3*x)-num) % p == 0]
                assert bool(roots) == (label == 0)
                if roots:
                    assert any((x*x-1) % p for x in roots)
                counts["pairs with direction"] += 1
                counts["degenerate with simple root"] += len(roots) == 2
    print("local pivot", dict(counts))


def split_controls():
    counts = Counter()
    primes = primes_through(127)[2:]
    for ell in primes:
        if ell % 3 != 1:
            continue
        for w in range(ell):
            if (w*w+w+1) % ell:
                continue
            pi = generator(ell, w)
            for p in primes:
                expected = symbol(p, ell, w)
                assert expected == local(pi, p) == jacobi(pi, p)
                counts[expected] += 1
    print("rational primes and oriented prime ideals", dict(counts))


def uncovered(n, bound, primes):
    """Only multipliers with nonzero cubic residues at all selected moduli."""
    period = 3
    states = [1]
    for ell in primes:
        cubes = {x**3 % ell for x in range(1, ell)}
        forward = pow(2, -n, ell)
        targets = [(1+c)*forward % ell for c in cubes]
        inverse = pow(period, -1, ell)
        states = [k+period*((v-k)*inverse % ell) for k in states for v in targets]
        period *= ell
    return [v for k in states for v in range(k, bound+1, period)]


def coverage():
    primes = [p for p in primes_through(257) if p % 3 == 1]
    for n in (7, 9, 11):
        for length in (1, 2, 3, 6):
            prefix = primes[:length]
            direct = [k for k in range(1, 65, 3)
                      if all(pow((k << n)-1, (p-1)//3, p) == 1 for p in prefix)]
            assert sorted(uncovered(n, 64, prefix)) == direct
    remaining = uncovered(N_BITS, BOUND, primes[:6])
    assert all(k % 3 == 1 and all(pow(k*pow(2, N_BITS, p)-1, (p-1)//3, p) == 1
                                    for p in primes[:6]) for k in remaining)
    census = [(primes[5], len(remaining))]
    for p in primes[6:]:
        step = pow(2, N_BITS, p)
        remaining = [k for k in remaining if pow(k*step-1, (p-1)//3, p) == 1]
        census.append((p, len(remaining)))
        if not remaining:
            break
    print("pivot uncovered after each prime from 43", census)
    assert not remaining
    exponent = 1
    while pow(2, 1-N_BITS, 3**exponent) <= BOUND:
        exponent += 1
    print("max v3(N-1), last possible k", exponent-1, pow(2, 1-N_BITS, 3**(exponent-1)))


def sample():
    counts = Counter()
    rng = Random(20261216)
    bank = []
    start = perf_counter()
    for _ in range(LIMIT):
        counts["proposals"] += 1
        ell, ticket = rng.getrandbits(BITS), rng.getrandbits(96)
        if ell % 3 != 1 or ticket*X**3 >= TICKETS*ell*(X*X-ell*ell):
            continue
        if not strong_filter(ell, rng, counts) or ticket >= threshold(ell, X):
            continue
        for _ in range(100):
            counts["root trials"] += 1
            w = pow(rng.randrange(1, ell), (ell-1)//3, ell)
            if w != 1:
                break
        else:
            raise AssertionError("failed to obtain a cubic root of unity")
        bank.append((ell, w, generator(ell, w)))
        if len(bank) == LENGTH:
            break
    assert len(bank) == LENGTH
    polys = [polynomial(pi) for ell, w, pi in bank]
    for i, (_, _, a) in enumerate(bank):
        for _, _, b in bank[:i]:
            polys.extend((polynomial(product_eis(a, b)), polynomial(product_eis(a, conj(b)))))
    bits = max(abs(x).bit_length() for pair in polys for x in pair)
    assert bits <= 387 and len(polys) == LENGTH**2
    seconds = perf_counter()-start
    begin = perf_counter()
    for k in (1, 4, 7, BOUND):
        for ell, w, pi in bank:
            code = symbol(k*pow(2, N_BITS, ell)-1, ell, w)
            assert code in (0, 1, 2, None)
    print("seeded ideal bank", dict(counts), "table, bits, setup s, 84 labels ms",
          len(polys), bits, seconds, 1000*(perf_counter()-begin))
    return bank


def bias():
    log_a = 4+4*(N_BITS+28)*HI
    log_x = BITS*HI
    root = 1 << (BITS//2)
    # Completed Hecke L function, gamma factor Gamma(s). Include degree-two ideals.
    tail = 100*(log_a+100)/root
    assert tail < 1
    error = Q(4, 3)*root*(log_a/2+5)+2+2*root*log_x+log_a
    assert X//4-error > X//5
    missing = 10*log_a/X
    rounded = Q(2*1340, TICKETS)
    tv = 3**6*(5*error/X+missing)+missing+rounded
    assert tv < TV
    assert Q(LIMIT, 1340)-Q(2*LIMIT, TICKETS) > 150
    assert Q(LENGTH, 3**100)+Q(LIMIT, 4**64)+Q(1, 2**79) < Q(1, 2**78)
    print("GRH bias, joint TV upper", float(5*error/X), float(tv))


def centered_tail(mean, second, cap, error):
    """Use the centered second moment of the dominating variable on {1,2,...}."""
    delta = LENGTH*error
    centered = second-3*mean+Q(9, 4)
    variance = SUPPLY*(centered+delta*LENGTH**2)+3*delta*LENGTH**2*SUPPLY**2
    slack = SUPPLY*(cap-mean-LENGTH*delta)-LENGTH
    assert slack > 0
    return variance/(variance+slack**2)


def fixed_prices(lower, proof):
    cap = Q(151, 100)
    rounds = 20
    rate = Q(1, 3)*(1+Q(1, BOUND))**2
    mean = 1/(1-rate)
    second = (1+rate)*mean**2
    for mode, error, extra in (("full", TINY, 2*rounds*TINY), ("short", TV, Q(1, 2**78))):
        over = centered_tail(mean, second, cap, error)
        false = SUPPLY*(rate**rounds+rounds*error)
        chance = lower-over-false-extra
        assert chance > Q(685, 1000)
        print(mode, "fixed cap, false, overrun, lower", int(SUPPLY*cap),
              float(false), float(over), float(chance))
    for ratio in (1, 2, 3):
        room = ((YEAR-76)*86400-2*ratio*proof)/SUPPLY
        # Illustrative 1 ms per position for the deterministic lookup.
        call = (room-Q(1, 1000))/cap
        print("fixed multiple, combined call, after 3 products, per try if three separate",
              ratio, float(call), float(call-3*ratio*SQUARE_SECONDS),
              float(call/3-3*ratio*SQUARE_SECONDS))


def prices():
    lower = probability()
    proof = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    budget = ((YEAR-76)*86400-2*proof)/SUPPLY
    print("seconds per position", float(budget))
    fixed_prices(lower, proof)
    for name, rounds, cap, rate, degree, guard in (
            ("joint", 56, Q(13, 4), Q(2, 3), 2, 3),
            ("disjoint", 96, Q(5), Q(7, 9), 3, 5)):
        limit = rate*(1+Q(1, BOUND))**degree+Q(guard, BOUND)**2
        mean = 1/(1-limit)
        over = overrun_bound(mean, rounds, cap, rounds)
        risk = SUPPLY*(limit**rounds+rounds*TINY)
        chances = lower-risk-over
        assert chances > Q(68, 100)
        print(name, "mean, any false, exhaustion, lower, s/draw, bytes",
              *map(float, (mean, risk, over, chances, budget/cap)),
              rounds*((2*(N_BITS+28)+128+7)//8))
    # Full-width t may omit a point of the torus. The ideal label law has no defect.
    a = (1+Q(1, BOUND))**2/9
    rho = Q(1, 3)*Q(BOUND+1, BOUND-4)**2
    after = 1/(1-3*a)
    after_second = (1+3*a)*after**2
    draws = (1+6*a*after)/(1-a)
    draws_second = (1+2*a*draws+6*a*(2*after+after_second))/(1-a)
    queries = 1/(1-rho)
    queries_second = (1+rho)*queries**2
    draw_cap = Q(2265, 1000)
    root_cap = Q(151, 100)
    for schedule, error, extra in (("full", TINY, 2*LENGTH*TINY), ("short", TV, Q(1, 2**78))):
        over_d = centered_tail(draws, draws_second, draw_cap, error)
        over_q = centered_tail(queries, queries_second, root_cap, error)
        false = SUPPLY*(rho**(LENGTH-1)+LENGTH*error)
        four = SUPPLY*((1+Q(1, BOUND))**(2*LENGTH)*(4*Q(1, 3**LENGTH)-3*Q(1, 9**LENGTH))
                       +LENGTH*error)
        bound = lower-false-over_d-over_q-extra
        assert bound > Q(68, 100)
        print(schedule, "pivot means, cap risks, four-line, sharper, lower",
              *map(float, (draws, queries, over_d, over_q, four, false, bound)))
    for ratio in (1, 2, 3):
        per_slot = ((YEAR-76)*86400-2*ratio*proof)/SUPPLY
        print("product multiple, s/root at draw prices 0, 0.1, 0.5, after 3 products",
              ratio, [float((per_slot-draw_cap*cost)/root_cap-3*ratio*SQUARE_SECONDS)
                      for cost in (0, Q(1, 10), Q(1, 2))])


if __name__ == "__main__":
    root_controls()
    split_controls()
    coverage()
    sample()
    bias()
    prices()

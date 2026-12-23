"""Prime support and forward-square ceilings for suffix zero signs."""

from bisect import bisect_right
from collections import Counter
from itertools import accumulate
from math import gcd, log, log1p, prod

from flint import arb, ctx, fmpz

from character import jacobi
from gfn_conjugate_spin import small_prime_proof
from gfn_shift_four import axis
from gfn_wave_bisect_price import PLANS, SLOW, YEAR
from structure import primes_through


A = 1 << 24
L = A//2
SCALE = 10**9
COSTS = ("112524.879600", "113642.206628")


def upward(value):
    return int(value.upper().ceil().unique_fmpz())


def control(length):
    small = prod(primes_through(257))
    deeper = prod(primes_through(4095))
    order = 2*length
    steps = order.bit_length()-1
    counts = Counter()
    for d in range(1, 512, 2):
        if d % 3 == 0:
            continue
        base = 16*d
        n = base**length+1
        prime = bool(fmpz(n).is_prime())
        if prime:
            assert small_prime_proof(n, base)
        sides = prod(p for p in primes_through(d) if d % p == 0)
        h = d**length//sides
        sieves = [1]
        if gcd(n, small) == 1:
            sieves.append(257)
        if gcd(n, deeper) == 1:
            sieves.append(4095)
        for bound in sieves:
            counts[bound, "survivors"] += 1
            counts[bound, "primes"] += prime
        current = pow(3, h, n)
        last = (4*length-steps)//2
        found = False
        for j in range(last+1):
            z = current
            for _ in range(order):
                found |= gcd(1-z, n) > 1
                z = z*base % n
                counts["individual"] += 1
            assert z == current
            if j in (0, 4, last):
                direct = pow(3, h << (j+steps), n)
                assert direct == pow(current, order, n)
                single = gcd(1-direct, n) > 1
                assert single == (jacobi(1-direct, n) == 0)
                assert found == single and not (prime and found)
                for bound in sieves:
                    counts[bound, j, "hit"] += single
                    counts[bound, j, "missed"] += single and gcd(1-current, n) == 1
            current = current*current % n
    assert counts[1, 0, "missed"]
    print("Control", length, dict(counts))


def harmonic():
    checks = 0
    for h in range(1, 65):
        for classes in ((0, 3), (0, 1), (0, 5)):
            values = [v for v in range(h, h+400) if v % 6 in classes]
            combined = single = 0.
            for j in range(1, 129):
                combined += 1/values[j-1]
                single += 1/(h+j-1)
                assert combined <= 2/h+log1p(3*j/h)/3+1e-12
                ratio = j/h
                assert single <= (ratio if ratio <= 1 else 1+log(ratio))+1e-12
                checks += 1
    print("Harmonic checks", checks)


def series(alpha, cut, refined):
    """Order sum without the odd primes specific to an input."""
    beta = 1-2*alpha
    coefficient = (alpha-1).exp()/alpha
    geometric = 1/(1-arb(2)**(-beta))
    low = sum(arb(2)**((b-24)*alpha) for b in range(24))
    if not refined:
        c = arb(3).log()/arb(cut).log()
        return coefficient*(c*A*A/cut)**alpha*(low+geometric)
    c = arb(3).log()/(arb(cut).log()-arb(3)/4)
    initial = arb(2)**(-24*alpha)
    dyadic = initial+(low-initial+geometric)*arb(2)**(-alpha)
    main = coefficient*arb(3)**(alpha-1)*(c*A*A/cut)**alpha*dyadic
    endpoints = 2*(arb(A)/cut)**(1-beta)*(24+geometric)
    # The endpoint error lacks the totient discounts on the odd Euler factors.
    assert (arb(5)/4)**(9*alpha) < 3
    return main+3*endpoints


def weights(rows, alpha, refined):
    # Each side carries (4+v2), so their product divided by four dominates s.
    beta = 1-2*alpha
    odd = {p for row in rows for p in row if p != 2}
    factors = {}
    for p in odd:
        numerator = (1-1/arb(p))**alpha if refined else 1
        factors[p] = 1+numerator/(arb(p)**beta-1)
    result = []
    for row in rows:
        growth = prod((factors[p] for p in set(row) if p != 2), start=arb(1))
        result.append(upward(SCALE*(4+row.count(2))*growth))
    return sorted(result)


def upper_sum(left, right, jobs, threshold):
    prefix = list(accumulate(right, initial=0))
    total = jobs*threshold
    for x in left:
        index = bisect_right(right, threshold//x)
        total += x*(prefix[-1]-prefix[index])-(len(right)-index)*threshold
    return total


def positive_parts(left, right, jobs):
    # The sampled quantile only chooses a threshold. Every positive part is paid.
    grid = sorted(x*y for x in left[::40] for y in right[::40])
    threshold = grid[-((jobs+1599)//1600)]
    a, b = left[::144], right[::192]
    actual = sorted((x*y for x in a for y in b), reverse=True)
    for count in (1, 75, len(actual)):
        exact = sum(actual[:count])
        assert upper_sum(a, b, count, actual[count-1]) == exact
        assert upper_sum(a, b, count, threshold) >= exact
    return upper_sum(left, right, jobs, threshold)


def price():
    ctx.prec = 160
    left = axis(237377, 247389)[1]
    right = axis(219468, 228725)[1]
    cuts = (1 << 79, A*((13 << 56)-70383))
    best = {}
    for refined in (False, True):
        for percent in range(20, 45):
            alpha = arb(percent)/100
            x = weights(left, alpha, refined)
            y = weights(right, alpha, refined)
            for plan in PLANS[2:]:
                total = positive_parts(x, y, plan.jobs)
                charge = arb(total)*L*arb(str(SLOW))/(4*SCALE**2*YEAR)
                for cut in cuts:
                    bound = series(alpha, cut, refined)*charge
                    key = refined, cut, plan.case
                    candidate = upward(bound*10**6), percent
                    best[key] = min(best.get(key, candidate), candidate)
    for key, (micro, percent) in best.items():
        index = int(key[-1].endswith(".99"))
        years = arb(micro)/10**6
        baseline = arb(COSTS[index])
        print("Refined, Q, scenario, alpha (%), years, percent, speedup, seconds/job",
              *key, percent, micro/10**6, upward(100*years/baseline*10**7)/10**7,
              upward(baseline/(baseline-years)*10**9)/10**9,
              upward(years*YEAR*100/PLANS[index+2].jobs)/100)


if __name__ == "__main__":
    control(4)
    control(8)
    harmonic()
    price()

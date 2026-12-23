"""Check a shared ordered work budget on the ordinary-parity positives."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, gcd, isqrt, prod
from time import perf_counter, process_time

from flint import fmpz
from gmpy2 import powmod

from structure import progression_primes


STEP = 1 << 23
SIZE = 6_151_504
STOP = 1 << 20
EXTRA = 1 << 20
ALLOWANCE = 30
SCALE = 10**32
FEES = (D("5190747.013"), D("5481887.418"))
YEAR = 31_557_600


def prefix_checks():
    # Negative entries are true hits. Zero denotes a parity rejection.
    # Positive costs 1..3 find a divisor, and 4 exhausts the scan with a false flag.
    checks = missing_queue = missing_tail = 0
    length = 5
    orders = factorial(length)
    for states in combinations_with_replacement(range(-1, 5), length):
        hits = states.count(-1)
        tail = states.count(4)
        spent = sum(x for x in states if 1 <= x <= 3)
        outcomes = Counter()
        for order in permutations(states):
            if not hits:
                continue
            index = order.index(-1)
            before = order[:index]
            outcomes[index, 4 in before, sum(before)] += 1
        for n in range(1, length+1):
            h = hits+1
            # When all rows are true there are no false positions.
            hazard = 0 if hits == length else sum(
                comb(n, r)*comb(length-n, h-r) for r in range(2, h+1))
            divisor = 1 if hits == length else h*comb(length, h)
            for budget in range(1, 7):
                count = sum(t for (index, late, cost), t in outcomes.items()
                            if index < n and (late or cost > budget))
                actual = count*divisor*budget
                queue = orders*hazard*spent
                late = orders*hazard*budget*tail
                assert actual <= queue+late
                missing_tail += actual > queue
                missing_queue += actual > late
                checks += 1
    assert missing_tail and missing_queue
    print("Exact prefix cases, failures without queue or tail", checks, missing_queue, missing_tail)


def examples():
    points = checks = positives = 0
    for b in range(8, 141, 12):
        x = b*b
        n = x*x+1
        count = sum(isqrt(n-a*a)**2 == n-a*a for a in range(2, x+1, 2))
        assert count*2 == prod(e+1 for _, e in fmpz(n).factor())
        points += count
        checks += 1
        positives += count % 2
    print("Full circle rows, points, positives", checks, points, positives)
    for e in (2, 3, 4):
        exponent = 1 << e
        seeds = []
        for p, power in ((1, 0), (97, 1), (97, 2), (193, 2)):
            modulus = p**power
            first = next(b for b in range(8, 12*modulus+8, 12)
                         if (pow(b, exponent, modulus)+1) % modulus == 0)
            for i in range(512):
                base = first+i*12*modulus
                n = base**exponent+1
                q, remainder = divmod(n, modulus)
                assert not remainder
                if q > 193 and fmpz(q).is_prime():
                    break
            else:
                raise AssertionError((e, p, power))
            assert p == 1 or fmpz(p).is_prime()
            assert n % 12 == 5 and all(n % j for j in range(2, 33))
            direct = next((j for j in range(33, 128) if n % j == 0), None)
            tested = next((j for j in range(1+2*exponent, 128, 2*exponent)
                           if j > 32 and pow(base, exponent, j) == j-1), None)
            assert tested == direct == (97 if p == 97 else None)
            bit = (power+1) % 2
            assert bool(bit and not tested) == (p in (1, 193))
            assert bool(fmpz(n).is_prime()) == (p == 1)
            seeds.append((base, i, n.bit_length()))
        print("Exponent and matched (base, offset, bits)", exponent, seeds)


def list_and_times():
    start = perf_counter()
    qs = [q for q in progression_primes(STEP, STEP*STOP) if q > 1 << 32]
    setup = perf_counter()-start
    assert len([q for q in qs if q < 1 << 40]) == 9704
    assert [1+STEP*k for k in range(512, STOP) if fmpz(1+STEP*k).is_prime()] == qs
    print("Q and list setup seconds", len(qs), round(setup, 6))
    rates = []
    for d in ((1 << 31)+3, (1 << 32)-5):
        assert gcd(d, 6) == 1 and not 2_468_413_385 <= d <= 2_911_999_925
        base = d << 48
        start = perf_counter()
        initial = process_time()
        observed = [pow(base, 1 << 22, q) for q in qs]
        cpu = process_time()-initial
        wall = perf_counter()-start
        assert all(x == powmod(base, 1 << 22, q) for q, x in zip(qs, observed, strict=True))
        rates.append(wall/len(qs))
        print("D, scan CPU, elapsed, microseconds per probe",
              d, round(cpu, 6), round(wall, 6), round(1e6*rates[-1], 6))
    prediction = 2*(setup+max(rates)*(EXTRA+len(qs)))
    print("Twice the transfer estimate in s, fits", round(prediction, 6), prediction < ALLOWANCE)
    return qs


def wheel_tail(start):
    wheel = 3*5*7*11*13
    residues = sum(gcd(STEP*t+1, wheel) == 1 for t in range(wheel))
    assert residues == 2*4*6*10*12
    # For each class use the value at start plus an integral with stride wheel.
    denominator = STEP*wheel*start**2
    return D(residues*(start+wheel))/denominator


def tail_and_work(qs):
    tail = wheel_tail(STOP)
    probes = squares = 0
    for rank, q in enumerate(qs, 1):
        div = q*(q >> 23)
        charge = -(-SCALE//div)
        squares += charge
        probes += rank*charge
    expected = D(probes)/SCALE
    coarse = D(squares)*len(qs)/SCALE
    assert D(squares)/SCALE+tail < D("1.919270195e-11")
    print("Square mass, tail, ranked work, flat work", D(squares)/SCALE, tail, expected, coarse)
    count = estimate = 0
    for k in range(STOP, 2*STOP):
        q = STEP*k+1
        if fmpz(q).is_prime():
            count += 1
            estimate += -(-SCALE//(q*k))
    tighter = D(estimate)/SCALE+wheel_tail(2*STOP)
    assert 0 < tighter < tail
    print("Analytic extension, added primes, finite sum, tail", count, D(estimate)/SCALE, tighter)
    return tail+expected/EXTRA, tail+coarse/EXTRA, tighter+expected/EXTRA


def price(ranked, flat, improved):
    target = D(".504091771761")
    execution = D(".0040042001")
    draw = D(SIZE)/(1 << 64)
    for density, word, ordinary in ((D(1), 4100263, 4100570), (D(".99"), 4141680, 4141994)):
        p = 32*D("1.781072417990197")*density/333192839
        assert 4160000*p < D(".712")

        def result(n, charge):
            h = 3
            odds = D(sum(comb(n, j)*comb(SIZE-n, h-j) for j in (2, 3)))/(h*comb(SIZE, h))
            for t in (2, 4):
                numerator = sum(comb(n, j)*comb(SIZE-n, t-j) for j in range(2, t+1))
                assert odds > D(numerator)/(t*comb(SIZE, t))
            assert odds > D(".2")
            gross = 1-(1-p)**n
            dependence = D(".282")*n*(n-1)*p*p/(2*(SIZE-1))+D("1.47e-9")
            lost = SIZE*charge*odds
            return gross-dependence-draw-lost, lost

        def crossing(charge):
            lo, hi = 4090000, 4160000
            while hi-lo > 1:
                mid = (lo+hi)//2
                if result(mid, charge)[0] >= target:
                    hi = mid
                else:
                    lo = mid
            current, lost = result(hi, charge)
            assert result(lo, charge)[0] < target < current < result(hi+1, charge)[0]
            print("Density, rows, loss, net, preceding margin", density, hi, round(lost, 15),
                  round(current-execution, 15), round(result(lo, charge)[0]-target, 15))
            return hi

        ideal = crossing(D(0))
        rows = crossing(ranked)
        coarse = crossing(flat)
        revised = crossing(improved)
        print("Excess rows and pass", rows-ideal, rows-ideal <= 2)
        assert ideal <= rows < coarse < ordinary
        print("Improved excess and pass", revised-ideal, revised-ideal == int(density == 1))
        for fee in FEES:
            cap = (YEAR-fee-ALLOWANCE)/rows
            previous = (YEAR-fee)/word
            prior = (YEAR-fee)/ordinary
            print("Allowed seconds, gain vs field and ordinary, total field seconds saved, passes",
                  round(cap, 10), round(cap-previous, 10), round(cap-prior, 10),
                  round((word-rows)*previous-ALLOWANCE, 6), cap > previous)
            revised_cap = (YEAR-fee-ALLOWANCE)/revised
            saved = (word-revised)*previous-ALLOWANCE
            print("Revised s/row, total seconds saved vs field, % and speedup",
                  round(revised_cap, 10), round(saved, 6), round(100*saved/YEAR, 10),
                  round(YEAR/(YEAR-saved), 11))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as decimal:
        decimal.prec = 54
        prefix_checks()
        examples()
        prices = tail_and_work(list_and_times())
        price(*prices)

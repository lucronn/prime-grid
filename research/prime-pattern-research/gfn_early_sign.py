"""Base-three signatures and an independent base-five decision for shifted GFNs."""

from collections import Counter
from math import ceil, expm1, floor, log, log1p, prod, sqrt
from random import Random
from unittest.mock import patch

from flint import fmpz
from gmpy2 import mpz, powmod

import gfn_bases as base
import gfn_depth_mix as mix
from structure import progression_primes


def residue_exponent(j):
    q = 2 << j
    numerator = pow(3, 1 << (j-1), q*q)-1
    h, rest = divmod(numerator, q)
    assert j >= 2 and not rest and h % 2
    return h


def expected(b, n, j):
    if b % 3 == 0:
        return 1
    epsilon = 1 if b % 3 == 1 else -1
    return pow(-epsilon*pow(b, -1, n), residue_exponent(j), n)


def decide(b, n, j, s, extra):
    """Test only safe earlier signs. A missing minus one does not disprove primality."""
    last = j+1
    first = last+extra
    while first > last and (1 << (2*(s*(1 << j)-first+1))) < n:
        first -= 1
    y = int(powmod(3, (n-1) >> first, n))
    initial = y
    sign = None
    for r in range(first, last, -1):
        if y == n-1:
            assert (1 << (2*(s*(1 << j)-r+1))) >= n
            sign = r
        y = y*y % n
    assert y == pow(3, (n-1) >> last, n)
    if b % 3:
        return "exact" if y == expected(b, n, j) else "rejected", y
    if y != 1:
        return "rejected", y
    if sign is not None:
        return "earlier", y
    return ("fallback" if initial == 1 else "nontrivial root"), y


def pilot():
    counts = Counter()
    for j in range(1, 6):
        for d in range(3, 1000, 6):
            if d % 5 == 0:
                continue
            b = d << 13
            n = b**(1 << j)+1
            # For j=1 the exponent is two, so 5 can divide a composite.
            assert n % 5 in ((0, 2) if j == 1 else (2,)) and n % 12 == 1
            prime = pow(5, (n-1)//2, n) == n-1
            status, y = decide(b, n, j, 13, 1)
            if prime:
                assert y == 1 and status in ("earlier", "fallback")
            assert status != "earlier" or prime
            counts[prime, status] += 1
    assert sum(counts.values()) == 670 and counts[True, "earlier"] == counts[True, "fallback"] == 17
    print("Replication", counts)


def controls():
    counts = Counter()
    reverse = 0
    for s in (12, 15):
        for j in (2, 3, 4):
            for d in range(1, 1500, 2):
                if d % 15 == 0:
                    continue
                b = d << s
                n = b**(1 << j)+1
                assert 2*(j+1) < s and d < 1 << s
                alternative = 5 if d % 3 == 0 else 3
                prime = pow(alternative, (n-1)//2, n) == n-1
                if prime:
                    assert fmpz(n).is_prime()
                if alternative == 5:
                    assert n % 5 == 2 and n % 12 == 1
                    counts["base five", prime] += 1
                for extra in (1, 6):
                    status, y = decide(b, n, j, s, extra)
                    if prime:
                        assert y == expected(b, n, j)
                    if status == "fallback":
                        assert alternative == 5
                    else:
                        assert prime == (status in ("earlier", "exact"))
                    counts[extra, status, prime] += 1
                if prime and alternative == 3:
                    opposite = pow(-1 if b % 3 == 1 else 1, residue_exponent(j), n)
                    opposite = opposite*pow(b, residue_exponent(j), n) % n
                    assert opposite != y and pow(y, 1 << j, n) == n-1
                    reverse += 1
    assert reverse and all(counts["base five", prime] for prime in (True, False))
    print("Fresh decisions and inverse orientation failures", counts, reverse)


def inventory():
    # Three modulo six, except fifteen modulo thirty.
    low = base.LOW-2
    high = base.HIGH+2
    assert low % 6 == high % 6 == 3
    residues = (3, 9, 21, 27)
    runs = [range(low+(r-low) % 30, high+1, 30) for r in residues]
    count = sum(map(len, runs))
    lower, upper = min(r[0] for r in runs), max(r[-1] for r in runs)
    assert count == (high-low)//6+1-len(range(low+(15-low) % 30, high+1, 30))
    assert lower == low and upper == high
    print("New admissible count and extremes", count, lower, upper)
    q = 2*base.L
    h = residue_exponent(22)
    assert h == 6_601_277 and q-h == 1_787_331
    assert (powmod(mpz(3), 1 << 21, q*q)-1)//q == h
    for d in (lower, base.LOW, base.HIGH, upper):
        b = d << base.SHIFT
        assert d % 2 and d < 1 << base.SHIFT
        assert base.digits(b) >= 100_000_000
        assert 2*(base.SHIFT*base.L-64+1) >= base.digits(b, 2)
        assert (b % 3 == 0) == (d in (lower, upper))
        assert (b//2+(1 << 24)+1)*3 < 2*b
        print("D, B mod 3, bits, digits", d, b % 3, base.digits(b, 2), base.digits(b))
    assert all((pow(-epsilon, h, 17)+epsilon) % 17 == 0 for epsilon in (-1, 1))
    base.verify_carries([lower, upper])
    return count, runs


def sample(count, runs):
    # Recover each order statistic by counting union members at or below it.
    def by_rank(i):
        def enough(d):
            return sum(max(0, (d-r.start)//30+1) for r in runs) > i
        d = mix.first_true(min(r[0] for r in runs), max(r[-1] for r in runs), enough)
        assert d % 6 == 3 and d % 5 and enough(d) and not enough(d-1)
        return d

    draws = [by_rank(i) for i in Random(20261220442).sample(range(count), 2048)]
    assert len(set(draws)) == 2048
    primes = progression_primes(2*base.L, 1 << 32)
    assert len(primes) == 44
    live = 0
    for d in draws:
        b = d << base.SHIFT
        mark = next((p for p in primes if pow(b, base.L, p) == p-1), None)
        if mark is None:
            live += 1
        else:
            assert powmod(mpz(b), base.L, mark) == mark-1
    rate = live/len(draws)
    lower = rate-sqrt(log(20)/(2*len(draws)))
    old = base.SURVIVORS32/base.RAW
    local = prod(1-base.L/p for p in primes)
    print("Pilot survivors, fraction, one-sided lower, earlier, local", live, rate, lower, old, local)
    return floor(lower*count)


def partial(archive, additional, more32, charge):
    """Give both lists the same two-stage screen and price every preselected D."""
    assert more32 > 450_000
    prior = mix.GAMMA*32/mix.HEIGHT
    gross = -expm1((base.SURVIVORS32+more32)*log1p(-prior))
    print("Full extended 32-bit chance before and after one debit", gross, gross-float(base.DEBIT))
    for law in (mix.Law(), mix.Law(.80, 200, .99)):
        for bits, multiple in ((67, 4), (64, 16)):
            price = 60*(1 << (bits-61))*(multiple if bits > 64 else 1)
            options = []
            for size in range(0, 450_001, 10_000):
                population = base.SURVIVORS32+size
                raw = base.RAW+(additional if size else 0)
                fees = raw*60+population*price+(82*charge if size else 0)
                with patch.object(base, "SURVIVORS32", population), patch.object(
                        archive, "slot", archive.slot+int(size > 0)):
                    plan = mix.optimize(archive, bits, law)
                assert plan is not None
                options.append((plan.years+fees/base.YEAR, size, plan))
            original = options[0][0]
            years, size, plan = min(options)
            saving = original-years
            print("Matched comparison", law, bits, original, years, size, plan.gfn, plan.mersenne,
                  plan.score, saving, 1-years/original, original/years)
            with patch.object(base, "SURVIVORS32", base.SURVIVORS32+size):
                mix.audit(archive, plan, law)
            if size:
                pairs = ceil(saving*base.YEAR/(2*charge))
                assert years+(pairs-1)*2*charge/base.YEAR < original <= years+pairs*2*charge/base.YEAR
                print("Excess pairs to remove savings, per selected additional survivor", pairs, pairs/size)


def price(additional, more32):
    archive = mix.Archive()
    bits = 67
    m, hazard, full = mix.assumptions(bits, mix.Law())
    m += .90*more32*32/bits
    raw = base.RAW+additional
    screen = raw*60*(1 << (bits-61))*4
    charge = 1.10*((mix.HEIGHT-2)*.006885231+110_894_726*.011020750)+4624
    # Preserve both execution debits and all earlier reserves even on the pure arm.
    fixed = archive.fixed+screen+82*charge
    slot = archive.slot+1
    assert m*hazard > mix.TARGET

    def result(n):
        return -expm1(mix.log_miss(n, m, 100, hazard))-mix.DEBITS

    stop = floor(.90*m)
    assert stop*hazard < 1 and result(stop) > mix.FLOOR
    # On this restricted interval a' <= a'(stop) and the chord is decreasing.
    gap = m-stop
    assert (1-gap/sqrt(gap*gap+100*m))/2 < 1-stop*hazard
    quota = mix.first_true(1, stop, lambda n: result(n) >= mix.FLOOR)
    assert result(quota-1) < mix.FLOOR <= result(quota)
    years = (fixed+slot*quota)/base.YEAR
    print("Mean, count, prior, score, price", m, quota, result(quota-1), result(quota), years)
    print("Wide price, 82 paths years, extra screen years", charge, 82*charge/base.YEAR,
          additional*60*256/base.YEAR)
    print("Extra fallback fractions and years",
          [(f, years+2*charge*ceil(f*quota)/base.YEAR) for f in (.0001, .001, .01, 1)])
    # Affine on each fractional M segment, so a vertex minimizes the bill.
    ideal = archive.price+archive.slot*(mix.TARGET-full*archive.share)/hazard
    k = int(ideal.argmin())
    lower = (ideal[k]+archive.fixed+screen)/base.YEAR
    print("Unlimited perfect-supply mix, k, years, comparison", k, lower, lower-145261.22329)
    partial(archive, additional, more32, charge)


if __name__ == "__main__":
    pilot()
    controls()
    total, ranges = inventory()
    new32 = sample(total, ranges)
    print("Additional pilot lower count", new32)
    price(total, new32)

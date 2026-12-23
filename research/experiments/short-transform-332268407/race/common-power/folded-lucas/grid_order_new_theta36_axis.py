"""Bounds and reduced checks for a sparse prime sample on one progression."""
from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_rowjump import N, TEST_BITS, TWO, YEAR_BITS, prove
from grid_order_new_theta36_screenyield import PLANS, WIDTHS, generation
from grid_radial_smooth_pnt import MAX_SMALL_CONDUCTOR, estimates
from grid_strip_holdout import small_primes


D_BITS = 221_243_946
PROPOSALS = 170_000_000
HALF = arb("0.5")
YEAR = 365*86400


def assumptions():
    for plan in PLANS:
        generation(*plan)
    estimates()
    assert N == 332_192_810
    assert N-max((count+repeat)*sizes[-1] for sizes, count, repeat, _ in PLANS) >= D_BITS
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    assert (1-TWO**-59)*N/(N+2) > 1-TWO**-26
    assert (1+TWO**-59)*(1+TWO**-492) < 1+TWO**-52
    pair_error = 6*TWO**(71-143) + 2*TWO**(44+71-160)
    assert (1+pair_error)*(1+TWO**-492) < 1+TWO**-43
    assert 2*N*(1+TWO**-492)/(D_BITS-71) < arb("3.003")
    assert (1+TWO**-26)*(1+TWO**-52)*arb("3.003") < 4

    # Upper bound E C(V). Beyond 100, use the telescoping sum over integers.
    product = prod(1+arb(1)/(p*(p-1)) for p in small_primes(100))
    assert product*(arb(1)/100).exp() < 2
    peak = mertens(64)[1]
    assert peak < 80 and 2*peak.log() < 10 and arb(10).exp() < TWO**15
    rounding = 3*TWO**(64*256+71+15-D_BITS)
    assert arb(10)**256/factorial(256)+rounding < TWO**-820
    assert 1/peak - TWO**-820 - N*(TWO**-44 + TWO**-D_BITS)/44 > arb(1)/81
    assert (1-arb(1)/81)**4096 < TWO**-72
    assert peak*(TWO**-44+(1+N*TWO.log())*TWO**-D_BITS)/(1-TWO**-800) < TWO**-37

    # Fixed-base bound, allowing for every index, before choosing the sample.
    half = (N+44)//2
    harmonic = 1 + half*TWO.log()
    shared = 79*(harmonic+TWO**(half-D_BITS))*TWO**(1-WIDTHS[-1])
    ordinary = harmonic*TWO**-512 + TWO**(576+8000-2**15) + TWO**(half-D_BITS)
    outside = TWO**(64+2*2**22-D_BITS)
    assert 256*(TWO**(arb(576)/128)-1) < 8000*TWO.log()
    assert 81*TWO**44*(shared+ordinary+outside) < TWO**-430


@dataclass(frozen=True)
class Sample:
    size: int
    low: arb
    high: arb
    prime_mse: arb
    survivor_mse: arb

    def lower(self, cap):
        c = cap*self.low/(N*TWO.log())
        miss = (-c).exp()
        prime_loss = c*miss*TWO**-26 + (1-(1+c)*miss)*self.prime_mse
        scale_loss = c*(self.prime_mse*self.survivor_mse).sqrt()+2*self.survivor_mse
        # Repeats count toward the binomial total. Skipping them can only add chances.
        mean = PROPOSALS*arb("0.95")/self.high
        assert cap < mean
        shortfall = 400*self.survivor_mse + (-((mean-cap)**2)/(2*mean)).exp()
        return 1-miss-prime_loss-scale_loss-shortfall-TWO**-39

    def upper(self, cap):
        # The last draw can see a smaller pool because repeats are skipped.
        assert cap >= 2
        b = self.high/(N*TWO.log())
        rho = (cap-1)*self.high/self.size
        correction = self.survivor_mse + rho**2 + cap*b*(rho+TWO**-51)/(1-b)
        return 1-(1-b)**cap*(1-correction)+TWO**-36

    def crossing(self, probability):
        lo, hi = 2, int((PROPOSALS*arb("0.95")/self.high).floor().unique_fmpz())
        # Keep a comfortable binomial tail at the end of the search interval.
        hi -= 12_000
        assert probability(lo) < HALF < probability(hi)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if probability(mid) > HALF:
                hi = mid
            else:
                lo = mid
        assert probability(lo) < HALF < probability(hi)
        return hi


def bounds(t, y):
    assert 36 <= t <= 44 and 44 <= y <= 64
    size = 1 << t
    low, high = mertens(y)
    inflation = (1+TWO**(t-70))*(1+TWO**-52)*(1+TWO**-43)-1
    prime_mse = (1+TWO**-52)*N*TWO.log()/size + 2*(inflation+2*TWO**-26)
    prime_mse += 4*high/MAX_SMALL_CONDUCTOR + TWO**-600
    return Sample(size, low, high, prime_mse, high/size+TWO**-600)


def tables():
    allowed = YEAR_BITS//TEST_BITS
    assert allowed == 731
    print("t y necessary sufficient upper_before lower_after dense_years upper_at_731")
    geometry = [(t, 50) for t in (36, 38, 40, 42)]
    depths = [(44, y) for y in (44, 45, 46, *range(48, 65, 2))]
    for t, y in geometry + depths:
        sample = bounds(t, y)
        necessary = sample.crossing(sample.upper)
        sufficient = sample.crossing(sample.lower)
        assert necessary <= sufficient
        years = arb(sufficient)*TEST_BITS/YEAR_BITS
        print(t, y, necessary, sufficient, sample.upper(necessary-1).str(15),
              sample.lower(sufficient).str(15), years.str(10), sample.upper(allowed).str(10))

    # As in rowjump. Partial summation on (2^28,Y] and an upper allowance below.
    start = TWO**28
    error = arb("0.05")/start.log()**2
    for y in (44, 45, 46, 50, 56, 60, 62, 64):
        mass = (TWO**y).li()-start.li()
        margin = error*(mass+2*start/start.log())
        minimum = mass-margin
        maximum = mass+margin+start
        visits = maximum+TWO**44*mertens(y)[1].log()
        print("Depth, trial primes/s interval, strike visits upper", y,
              (minimum/YEAR).str(9), (maximum/YEAR).str(9), visits.str(10))


def exact():
    """Exhaust a full period for the small screen and the distinct-draw miss bound."""
    q, d, size = 7, 30, 6
    density = Fraction(1, 6)
    v = Fraction(8, 30)
    ec = ef2 = esf = es2 = success = Fraction()
    checks = live = empty = 0
    for step in range(1, d+1):
        scale = prod((Fraction(p, p-1) for p in (2, 3, 5) if step%p == 0), start=Fraction(1))
        ec += scale/d
        ideal, actual = [], []
        for z in range(d):
            start = 1+q*(d+z)
            values = [start+q*step*i for i in range(size)]
            s = sum(gcd(n, 30) == 1 for n in values)
            p = sum(int(fmpz(n).is_prime()) for n in values)
            common = gcd(step, start)
            good = gcd(common, 30) == 1
            assert 0 <= p <= s and (not p or common == 1) and (not s or good)
            f = scale*good
            ef2 += f*f/d**2
            esf += f*s/d**2
            es2 += Fraction(s*s, d**2)
            if not good:
                continue
            live += 1
            empty += s == 0
            u, w = p/(size*density*scale), s/(size*v*scale)
            b = density/v
            for cap in range(2, size+2):
                take = min(s, cap)
                miss = Fraction(comb(s-p, take), comb(s, take))
                adjusted = w-Fraction(cap-1, size)/v
                bracket = 1-(adjusted-1)**2 - cap*b*(u-adjusted)/(1-b)
                assert miss >= (1-b)**cap*bracket
                if s:
                    assert miss <= Fraction(s-p, s)**cap
                checks += 1
                if cap == 3:
                    ideal.append(1-miss)
                    if common == 1:
                        actual.append(1-miss)
        assert sum(actual)/len(actual) >= sum(ideal)/len(ideal)
        success += sum(actual)/len(actual)/d
    assert ec == ef2 == Fraction(147, 80) and esf == size*v*ec
    assert es2 == Fraction(1088, 225)
    print("Exact lines, live, empty among live, inequalities, three distinct success",
          d*d, live, empty, checks, success, float(success))


def sparse(start, stride, size, proposals, primes):
    """Preserve first occurrences while storing only sampled addresses."""
    prefix = prod(p for p in primes if p <= 97)
    initial, delta = start % prefix, stride % prefix
    retained = dict.fromkeys(i for i in proposals if gcd(initial+i*delta, prefix) == 1)
    for p in primes:
        if p <= 97 or stride%p == 0:
            continue
        first = (-start*pow(stride, -1, p)) % p
        for i in range(first, size, p):
            retained.pop(i, None)
    return list(retained)


def reduced():
    rng = Random(38_509_103)
    primes = list(small_primes(3001))
    wheel = prod(primes)
    size, count, cap = 2048, 720, 9
    rejects = repeats = survivors = prime_count = tests = passes = proofs = 0
    lines = 128
    for _ in range(lines):
        factors = []
        while len(factors) < 3:
            p = rng.randrange(2**21+1, 2**22, 2)
            if p not in factors and fmpz(p).is_prime():
                factors.append(p)
        q = factors[0]*prod(factors)
        target = 1 << (3*q.bit_length()-6)
        d = (target+q-1)//q
        step = rng.randint(1, d >> 70)
        stride = q*step
        for _ in range(4096):
            start = 1 + q*(d+rng.randrange(d))
            if gcd(step, start) == 1:
                break
            rejects += 1
        assert gcd(stride, start) == 1
        assert target < start < start+size*stride < 3*target < q**3
        proposals = [rng.randrange(size) for _ in range(count)]
        repeats += count-len(set(proposals))
        pool = sparse(start, stride, size, proposals, primes)
        direct = [i for i in proposals if gcd(start+i*stride, wheel) == 1]
        assert pool == list(dict.fromkeys(direct))
        survivors += len(pool)
        values = [start+i*stride for i in pool]
        truth = {n for n in values if fmpz(n).is_prime()}
        prime_count += len(truth)
        for n in values[:cap]:
            tests += 1
            passed = pow(2, (n-1)//2, n) == (1 if n%8 in (1, 7) else n-1)
            assert passed or n not in truth
            if passed:
                passes += 1
                base = rng.randrange(1, n)
                proof = prove(n, factors, 1, base)
                assert proof == (n in truth and all(pow(base, (n-1)//p, n) != 1 for p in factors))
                proofs += proof
                break
    print("Lines, rejected starts, proposals, repeats, survivors, primes, tests, passes, proofs",
          lines, rejects, lines*count, repeats, survivors, prime_count, tests, passes, proofs)


def full_block():
    """Pass both full-width coefficient residues directly to the strike kernels."""
    from grid_order_new_theta36_axispass import METHODS, compile_kernel, reference
    from grid_order_new_theta36_axisreduce import compile_reducer, full_coefficients, trial_primes

    size = 1 << 44
    primes = trial_primes(50, 131_072)
    start, stride = full_coefficients(shrink=70)
    assert 1 << N < start < start+size*stride < 3 << N
    with TemporaryDirectory() as folder:
        reduce = compile_reducer(folder)
        kernel = compile_kernel(folder)
        seconds, residues = reduce(3, start, stride, primes)
        for i in range(0, len(primes), 8191):
            p = int(primes[i])
            assert residues[:, i].tolist() == [int(start%p), int(stride%p)]
        # The native strike routine takes (prime, slope, origin) in that order.
        records = np.column_stack((primes, residues[1], residues[0]))
        expected = np.array([reference(p, a, b, size) for p, a, b in records.tolist()],
                            dtype=np.uint64)
        result = np.empty_like(expected)
        rng = Random(44_050)
        order = list(range(len(METHODS)))
        times = [[] for _ in METHODS]
        for _ in range(5):
            rng.shuffle(order)
            for method in order:
                before = process_time_ns()
                kernel(method, records, result, len(records), size)
                times[method].append(process_time_ns()-before)
                assert np.array_equal(result, expected)
        rates = [median(sample)/len(primes) for sample in times]
        cost = 1e9*seconds/len(primes)
        print("Synthetic widths, primes, hits, reduction ns/pair",
              start.bit_length(), stride.bit_length(), len(primes),
              int((expected < size).sum()), round(cost, 3))
        print("Strike ns/prime", dict(zip(METHODS, map(lambda v: round(v, 3), rates))))
        print("Two-stage speed ratio, best full over best partial",
              (cost+min(rates[1], *rates[3:5]))/(cost+min(rates[2], *rates[5:])))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    assumptions()
    tables()
    exact()
    reduced()
    if "--full" in argv:
        full_block()
    print("CPU seconds", round(process_time()-started, 3))

"""An inexpensive sufficient order certificate for the doubled generalized Fermat grid."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from math import expm1, isqrt, log, prod, sqrt
from random import Random

from flint import fmpz
from gmpy2 import iroot, powmod
import numpy as np

import gfn_clipped as grid
import gfn_clipped_pool as pool
import gfn_clipped_recovery as recovery
import gfn_discovery as discovery
import gfn_rectangle as rectangle
from gfn_bases import FLOOR, YEAR
from gfn_checks import SPAN
from gfn_coded_rows import RATES
from gfn_joint_quota import Terms
from gfn_retry_pool import seconds
from gfn_witness_budget import two_term_rates
from structure import primes_through, progression_primes


L = 1 << 23
SHIFT = 8
LOW = 3_256_033_567
HIGH = 3_536_515_888
LIVE = 6_413_294
LEFT = [x for x in range(62750, 68300) if x % 3]
RIGHT = [y for y in range(49620, 54009) if y % 3]
PRIMES = primes_through(isqrt(73729))[1:]
DEBIT = D("1e-10")
SLOTS = 39
MIXED = rectangle.HEIGHT-SHIFT*L-1
PLAIN = SHIFT*L-1


def factors(value):
    """Return odd prime factors with their full multiplicities."""
    odd = value//(value & -value)
    result = {}
    for r in PRIMES:
        if r*r > odd:
            break
        while odd % r == 0:
            result[r] = result.get(r, 0)+1
            odd //= r
    if odd > 1:
        result[odd] = 1
    return result


def component(r, bits):
    value = r
    while value < 1 << bits:
        value *= r
    assert value//r < 1 << bits <= value
    return value


def physical():
    assert (LOW-1)**2 < grid.LOW << 32 <= LOW**2
    assert HIGH**2 <= grid.HIGH << 32 < (HIGH+1)**2
    for d in (LOW, HIGH):
        digits = rectangle.width(d*d, 10, 2*SHIFT)
        bits = rectangle.width(d*d, 2, 2*SHIFT)
        print("Endpoint, digits, bits", d, digits, bits)
        assert digits >= 100_000_000 and bits <= rectangle.HEIGHT
    assert len(LEFT) == 3700 and len(RIGHT) == 2926
    assert 2*max(RIGHT)**4 < 2**64 and L//4 > 144
    assert LOW << SHIFT > 1 << 38
    for bits in (27, 28, 36):
        widest = worst = (0, 0)
        longest = (0, 0)
        squares = products = 0
        for x in LEFT:
            primes = factors(x)
            assert len(primes) <= 4
            powers = [component(r, bits) for r in primes]
            assert all(w < r**17 for r, w in zip(primes, powers, strict=True))
            w = prod(powers)
            bound = sum(Fraction(1, a) for a in powers)
            if w.bit_length() > widest[0]:
                widest = w.bit_length(), x
            worst = max(worst, (bound, x))
            lengths = [w]+[w//a for a in powers]
            longest = max(longest, (sum(v.bit_length()+v.bit_count()-2 for v in lengths), x))
            squares = max(squares, sum(v.bit_length()-1 for v in lengths))
            products = max(products, sum(v.bit_count()-1 for v in lengths))
        print("Bits, max width, worst union rate and row, max binary calls and row",
              bits, widest, float(worst[0]), worst[1], longest)
        assert (worst[0] < Fraction(1, 10**8)) == (bits >= 28)
    assert widest[0] <= 155 and worst[0] < Fraction(DEBIT)
    assert (squares, products) == (617, 327)
    print("Tighter terminal envelope, squares, products, seconds", squares, products,
          pool.upward(seconds((squares, products, 5, 5))))


def certificate(h, n, powers):
    w = prod(powers)
    return pow(h, w, n) == n-1 and all(pow(h, w//u, n) != n-1 for u in powers)


def exhaust():
    total = covered = positive = unsafe = signs = 0
    example = None
    for length, limit in ((2, 80), (4, 12)):
        for base in range(2, limit+1, 2):
            if base % 3 == 0:
                continue
            m = base**length
            n = m+1
            prime = bool(fmpz(n).is_prime())
            f = m & -m
            parts = [(r, r**(v*length)) for r, v in factors(base).items()]
            hits = [a for a in range(1, n) if pow(a, m//2, n) == n-1]
            signs += len(hits)
            for mask in range(1 << len(parts)):
                selected = [pair for i, pair in enumerate(parts) if mask & (1 << i)]
                powers = [u for _, u in selected]
                w = prod(powers)
                index = (m//f)//prod(r for r, _ in selected)
                safe = index <= f*f and index*index < n
                passed = 0
                for a in hits:
                    h = pow(a, m//(2*w), n)
                    result = certificate(h, n, powers)
                    assert result == all(pow(a, m//(2*u), n) != n-1 for u in powers)
                    passed += result
                    if result and not prime and example is None:
                        example = n, base, a, w
                if prime:
                    assert passed == (m//2//w)*prod(u-1 for u in powers)
                if safe:
                    assert not passed or prime
                    covered += 1
                    positive += passed
                elif not prime:
                    unsafe += passed
                total += n-1
    assert unsafe and positive
    print("Base-arm cases, sign hits before arms, safe arms, certificates, unsafe positives, example",
          total, signs, covered, positive, unsafe, example)


def fixed_three():
    threshold = log(8/.05)
    for length in (4, 8):
        primes = []
        for x in range(65537, 73729, 2):
            if x % 3 == 0:
                continue
            m = (x << SHIFT)**length
            if fmpz(m+1).is_prime():
                assert powmod(3, m//2, m+1) == m
                primes.append((m, min(factors(x))))
        for e in (1, 2):
            rates = [1/r**e for _, r in primes]
            count = sum(powmod(3, m//(2*r**e), m+1) == m for m, r in primes)
            mean = sum(rates)
            variance = sum(p*(1-p) for p in rates)
            radius = threshold/3+sqrt((threshold/3)**2+2*threshold*variance)
            print("L, e, primes, observed, expected, simultaneous Bernstein radius, within",
                  length, e, len(primes), count, mean, radius, abs(count-mean) <= radius)
            assert abs(count-mean) <= radius


def remove_powers(values):
    # For each odd perfect power its dyadic lifts hit this narrow strip at most once.
    assert 1 << 31 < LOW < HIGH < 1 << 32
    bad = set()
    for root in range(5, isqrt(HIGH)+1, 2):
        if root % 3 == 0:
            continue
        power = root**2
        while power <= HIGH:
            shifted = power
            while shifted < LOW:
                shifted *= 2
            if shifted <= HIGH:
                bad.add(shifted)
            power *= root
    bad = np.array(sorted(bad), dtype="<u4")
    indices = values.searchsorted(bad)
    inside = indices < len(values)
    indices = indices[inside]
    return np.delete(values, indices[values[indices] == bad[inside]])


def dispersion(primes):
    # A primitive odd vector fixes the jth-power-free odd core in each class.
    assert 5**13 <= HIGH < 5**14 and 5 << 29 <= HIGH < 5 << 30
    neighbors = 0
    for j in primes_through(169):
        count = 1
        if j <= 13:
            count = 0
            for a in range(30):
                start = int(iroot(LOW//(5 << a), j)[0])
                end = int(iroot(HIGH//(5 << a), j)[0])
                count += (end-start+5)//3
        neighbors += min(13, j-1)*count
    scale = 10**20
    denominators = [(q//L-1)**2 for q in primes]
    upper = sum((scale+d-1)//d for d in denominators)
    first = 2*(1 << 16)-1
    upper += (scale+first**2-1)//first**2+(scale+2*first-1)//(2*first)
    assert neighbors <= 2832 and upper*12500 < scale
    print("Neighbors, outward sum, model variance factor", neighbors, upper/scale,
          1+neighbors*expm1(168*.00008))


def survivors():
    qs = progression_primes(2*L, 1 << 32)
    assert len(qs) == 24
    left, right = np.array(LEFT, dtype="<u4"), np.array(RIGHT, dtype="<u4")
    assert max(LEFT)*max(RIGHT) < 2**32
    products = np.multiply.outer(left, right).ravel()
    products = products[(products >= LOW) & (products <= HIGH)]
    assert len(products) == 7_984_010
    products.sort()
    keep = np.empty(len(products), dtype=bool)
    keep[0] = True
    keep[1:] = products[1:] != products[:-1]
    distinct = products[keep]
    del keep, products
    assert len(distinct) == 7_488_795
    values = remove_powers(distinct)
    del distinct
    assert len(values) == 7_488_508
    assert sha256(values.tobytes()).hexdigest() == (
        "69e772733cb2bda1b607a6e25addd3c64b5e5fed0c6896fb801756345943c0ee")
    first = np.zeros(len(values), dtype="<u4")
    for q in qs:
        raw = rectangle.join(LEFT, RIGHT, q, SHIFT, length=L)
        rows, cols = np.divmod(raw, len(RIGHT))
        ds = left[rows]*right[cols]
        ds = np.unique(ds[(ds >= values[0]) & (ds <= values[-1])])
        indices = values.searchsorted(ds)
        indices = indices[values[indices] == ds]
        # Independent direct powers on every distinct in-cohort hit.
        residues = (values[indices].astype(np.uint64) << SHIFT) % q
        for _ in range(23):
            residues = residues*residues % q
        assert (residues == q-1).all()
        first[indices[first[indices] == 0]] = q//(2*L)
    live = values[first == 0]
    print("Eligible, live, endpoints, first strike digest", len(values), len(live),
          live[0], live[-1], sha256(first.tobytes()).hexdigest())
    assert sha256(first.tobytes()).hexdigest() == (
        "95b22758fcd298acfc6ad16580f2a8d0d1da4dcb5d0e5802e2f17531d76eeb51")
    assert len(live) == LIVE
    assert sha256(live.tobytes()).hexdigest() == (
        "e10a00a40afa85f6588005a68b982fe26438c0f6b622cd55f8fcce1ea6fda973")
    return live


def census():
    qs = progression_primes(2*L, 1 << 40)
    assert len(qs) == 4882 and all(fmpz(q).is_prime() for q in qs)
    assert qs[23] < 1 << 32 < qs[24]
    dispersion(qs[24:])
    live = survivors()
    sample = Random(20261221471).sample(range(LIVE), 4096)
    marks = rectangle.pilot(live[sample].astype(np.uint64), qs[24:], SHIFT)
    assert sha256(marks.tobytes()).hexdigest() == (
        "fd62f067f569f28777cd62e8a9672f2d9a2c8513094a3e3faa4025d3c93cf986")
    for depth in (36, 40):
        count = np.count_nonzero((marks == 0) | (marks >= 1 << (depth-24)))
        assert count/len(marks)-sqrt(log(80)/(2*len(marks))) >= .90*32/depth
    valuations = np.bitwise_count((live & -live)-1)
    hist = np.bincount(valuations)
    print("Live valuation counts", hist.tolist())
    return hist[::-1].cumsum()[::-1][1:].tolist()


def prices():
    with redirect_stdout(None):
        old = pool.receipts()
        mixed, plain = two_term_rates()
        check_mixed = discovery.interval(discovery.MIXED, True)[0]
        check_plain = discovery.interval(discovery.PLAIN, False)[0]
        tail = discovery.cap(discovery.PLAIN, 2, 2, False, RATES)
    spans = (MIXED+SPAN-1)//SPAN
    assert spans == 254 and 316*SPAN+discovery.PLAIN < 332_192_805-155
    assert MIXED+PLAIN == rectangle.HEIGHT-2
    assert check_mixed > check_plain and tail >= check_plain
    checks = pool.envelope("Doubled", (check_mixed, check_plain, tail), spans)
    # One full calculation and up to four sides. Each copy also gets
    # ten seconds and five input conversions and result comparisons.
    terminal = pool.upward(seconds((770, 770, 5, 5)))
    primary = MIXED*mixed+PLAIN*plain
    initial = 4625+primary+old.fast/100+checks.initial+3*terminal
    retry = 4625+D("1.05")*(old.retry+checks.repeat+3*terminal)
    # Price every independent replay with wide square and general products.
    square, multiply = (D(str(x))/1000 for x in RATES[:2])
    wide = (MIXED+PLAIN)*square+MIXED*multiply
    generic = 4625+D("1.10")*(wide+3*terminal)
    fixed = 3600+100*YEAR+41*3_045_904+(82+2*SLOTS)*generic
    screen = pool.screening(79)/2
    print("Initial checks, max retry check, one terminal copy, primary, generic replay, screen years",
          *(round(t, 8) for t in (checks.initial, checks.repeat, terminal, primary, generic, screen/YEAR)))
    return initial, retry, fixed, screen, primary, plain-mixed, terminal


def price(counts):
    initial, retry, fixed, screen, primary, difference, terminal = prices()
    for law, previous in ((Terms(), D("112760.60735088")), (pool.STRESS, D("113927.50653905"))):
        for debit in (DEBIT, D(".0001"), D(".001")):
            jobs, before, score = rectangle.quota(79, law, LIVE, extra_debit=pool.LOOKUP_RISK+debit)
            assert before < FLOOR <= score
            cap = pool.retry_limit(jobs, reserved=7*SLOTS)
            risk = D(0)
            for rate, severity in ((pool.ONE, 1), (pool.TWO, 2)):
                first, blocked, _, overflow = recovery.pressure(jobs, cap, SLOTS, rate, severity)
                risk = max(risk, first+blocked+overflow)
            assert risk < pool.RISK
            years = (jobs*initial+cap*retry+screen+fixed)/YEAR
            valuation = sum(min(jobs, (HIGH >> j)-((LOW-1) >> j)) for j in range(1, 32))
            extra = difference*L*valuation/YEAR
            gain = previous-years-extra
            headroom = gain*YEAR/(jobs*primary+extra*YEAR)
            print("Debit, jobs, prior, score, cap, incident bound",
                  debit, jobs, round(before, 13), round(score, 13), cap, float(risk))
            print("Shift-8 price, valuation ceiling, fully charged years, saved, percent, speedup, primary margin %",
                  *(round(t, 8) for t in (years, valuation, years+extra, gain, 100*gain/previous,
                                          previous/(years+extra), 100*headroom)))
            print("Twice screen, all plain, terminal cost on all jobs and retries in years",
                  *(round(t, 8) for t in (years+extra+screen/YEAR, years+jobs*MIXED*difference/YEAR,
                                          (jobs+D("1.05")*cap)*3*terminal/YEAR)))
            exact = sum(min(jobs, count) for count in counts)
            assert exact < valuation
            extra = difference*L*exact/YEAR
            actual = years+extra
            margin = (previous-actual)*YEAR/(jobs*primary+extra*YEAR)
            print("Actual valuation ceiling, allowance, total, saving, %, speedup, headroom %, double screen",
                  exact, *(round(t, 8) for t in (extra, actual, previous-actual, 100*(1-actual/previous),
                                                 previous/actual, 100*margin, actual+screen/YEAR)))
            if debit == DEBIT:
                tighter = pool.upward(seconds((617, 327, 5, 5)))
                copies = 3*(jobs+D("1.05")*cap+D("1.10")*(82+2*SLOTS))
                print("Tighter terminal sensitivity", round(actual-copies*(terminal-tighter)/YEAR, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        physical()
        exhaust()
        fixed_three()
        price(census())

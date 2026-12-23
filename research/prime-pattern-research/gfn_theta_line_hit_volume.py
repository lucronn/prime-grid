"""One-sided bounds on writing actual smaller divisors of the prime panel."""

from fractions import Fraction as F
from itertools import accumulate
from math import factorial, gcd, isqrt, lcm, log, log2, prod, sqrt

from gfn_theta_line_lift_price import BITS, DAY, DEPTH, K, PANEL, TARIFF, YEAR, Y
from gfn_theta_line_linear import rate, schedule


LOW = F(".69314") * F(".06203297") / 2
HIGH = F(".69315") * F(".06243971") / 2
TRAFFIC = 8 * 320 * 10**9
EPS = F(1, 2**64)
ROWS = ((43, 123_096_322), (49, 111_084_374), (52, 114_096_244),
        (56, 110_096_322), (1562, 668_422))


def exp_interval(x):
    """Positive terms and a geometric upper bound for the residual."""
    terms = [x**j / factorial(j) for j in range(65)]
    assert 0 < x < 10
    return sum(terms), sum(terms) + terms[-1] / 4


def smooth_coefficients():
    cap = 11
    low, high = F("9.35"), F("9.351")
    # The final prime takes the product across 11,500 in one step.
    assert 11500 * F(Y + 1, Y) < 11501
    assert exp_interval(low + F(1, Y))[1] < 11500
    assert exp_interval(high - F(cap, Y))[0] > 11501
    lower = sum(low**j / factorial(j) for j in range(cap + 1))
    upper = [high**j / factorial(j) for j in range(cap + 1)]
    cumulative = list(accumulate(upper))
    triple = sum(h * cumulative[cap-j]**2 for j, h in enumerate(upper))
    return 1 - lower / 11501, triple / 11500**3


def second(length, error):
    """M2 with the harmonic error expressed in units of the slope."""
    integral = F(2, 15)*length**5 + F(2, 3)*error*length**4 + error**2*length**3
    return HIGH**3 * (error * (F(length**2, 2) + error*length)**2 + integral)


def moments(length, trimmed):
    assert 10**5 < length < Y
    lo = LOW*length**2/2 - 20*length
    hi = HIGH*length**2/2 + 20*length
    lost_gcd = length * (HIGH*length + 20) / Y + EPS
    m2 = second(length, 20/HIGH)
    if trimmed:
        window = length // 100
        assert window >= 550480 and LOW*window >= 11500
        assert F(window + 2, 1) * F(Y + 1, Y) < F("1.001") * window
        error = F("4.004") * window + 40/LOW
        lost, triple = smooth_coefficients()
        lo -= lost * HIGH * (F(length**2, 2) + length * error)
        m2 = triple * second(length, error)
    assert lo > lost_gcd
    return lo - lost_gcd, m2, 2*hi*lost_gcd + EPS


def fit(bounds, size, seconds):
    mean, m2, debit = bounds
    variance = size*m2 + size**2*debit
    gap = size*mean - seconds*TRAFFIC
    if gap <= 0:
        return F(1)
    return variance / (variance + gap**2)


def prices():
    groups = schedule(PANEL, DEPTH)
    assert len(groups) == 26 and groups[:2] == [874285, 874285] and K < Y
    prefix = sum(groups[:2])
    early = F(".439140")
    x = early / F("1.2")
    assert x > F(1, 26) and x**2 + (1-x)**2/25 > F(".15")
    uniform = groups[0]*F(rate(26, 1))
    assert uniform < F(".1224")
    proof = (2*BITS - 112_000_000)*2*F(TARIFF)
    seconds = F("10295930.932")
    assert seconds - F(".001") < YEAR - 75*DAY - 2*proof < seconds
    lost, triple = smooth_coefficients()
    print("Loss, triple, first rate cap", float(lost), float(triple), float(uniform))
    for tag, start_bits in ROWS:
        length = (start_bits - 128)//2
        assert 2*length + 128 <= start_bits and length < 127_096_404
        raw = moments(length, False)
        mean = PANEL*raw[0]
        variance = PANEL*raw[1] + PANEL**2*raw[2]
        median = (float(mean) - sqrt(float(variance))) / TRAFFIC / YEAR
        print("Design, L, mean bits lower, V upper, year overflow, median years",
              tag, length, float(mean), float(variance), float(1-fit(raw, PANEL, YEAR)), median)
        if tag == 1562:
            assert fit(raw, PANEL, YEAR) == 1
            continue
        cut = moments(length, True)
        cost = fit(cut, prefix, seconds)
        overflow = 1 - fit(cut, PANEL, YEAR)
        print("Trimmed year overflow, first two fit, concentration ceiling, equal ceiling",
              *(float(t) for t in (overflow, cost, early+cost, uniform+cost)))
        assert overflow > F(".98") and cost + early < F(".487")
        assert fit(raw, prefix, seconds) + early > F(".5")


def factors(d):
    out = []
    for p in range(2, isqrt(d)+1):
        while d % p == 0:
            out.append(p)
            d //= p
    if d > 1:
        out.append(d)
    return out


def convolution(wheel, bound, support):
    primes = [p for p in range(2, 20) if factors(p) == [p]]
    small = [p for p in primes if wheel < p]
    slope = log(2)*prod(1-1/p for p in primes if p <= wheel)
    large = [d for d in support if all(p > 19 for p in factors(d))]
    smooth = [d for d in support if all(p <= 19 for p in factors(d))]
    assert sorted(a*b for a in smooth for b in large if a*b <= bound) == support
    harmonic = 0
    for d in range(1, bound+1):
        if d in support:
            harmonic += 1/d
        assert 0 <= harmonic - slope*log2(d) <= 1 + log(wheel)
    m = sum(1/p for p in small)
    for j in range(1, 4):
        mass = sum(1/d for d in smooth if len(factors(d)) == j)
        assert mass <= prod(m+i/wheel for i in range(j)) / factorial(j) + 1e-12
        if max(small)**j <= bound:
            assert mass >= m**j / factorial(j) - 1e-12
    length = log2(bound)
    weight = sum(log2(d)/d for d in support)
    assert abs(weight-slope*length**2/2) <= length*(1+log(wheel))
    for cap in (1, 3):
        chosen = [d for d in support if sum(p <= 19 for p in factors(d)) <= cap]
        direct = sum(log2(d)*log2(e)/lcm(d, e) for d in chosen for e in chosen)
        majorant = sum(sum(log2(d)*g/d for d in chosen if d % g == 0)**2/g
                       for g in support)
        assert direct <= majorant + 1e-10


def controls():
    starts = 257
    for wheel in (5, 7, 11, 13):
        high = 256 if wheel < 13 else 384
        step = prod(p for p in range(5, wheel+1) if factors(p) == [p]) << 17
        base = 1 if step % 3 == 1 else 5
        assert high**2 < step * base
        support = [d for d in range(1, high+1) if gcd(d, 6*step) == 1]
        convolution(wheel, high, support)
        slots = range(1, wheel+1, 3)
        masks = {}
        removed = hits = joints = 0
        for k in slots:
            values = [1+step*(base+6*i)*k for i in range(starts)]
            for d in support[1:]:
                root = -(1+step*base*k)*pow(6*step*k, -1, d) % d
                raw = [i for i, v in enumerate(values) if v % d == 0]
                assert raw == list(range(root, starts, d))
                mask = sum(1 << i for i in raw)
                assert abs(mask.bit_count()*d - starts) < d
                masks[k, d] = mask
                for i in raw:
                    v = values[i]
                    bad = any(v % (p*d) == 0 for p in set(factors(d)))
                    assert bad == (gcd(d, v//d) > 1)
                    removed += bad
                    hits += not bad
        for (k, d), mask in masks.items():
            for (h, e), other in masks.items():
                count = (mask & other).bit_count()
                if k != h and gcd(d, e) > 1:
                    assert count == 0
                else:
                    modulus = lcm(d, e)
                    assert abs(count*modulus - starts) < modulus
                joints += 1
        p = support[1]
        assert any((1+step*(base+6*i)) % p == (1+step*(base+6*i)*(1+3*p)) % p == 0
                   for i in range(starts))
        assert removed > 0 and hits > 0
        print("Wheel, first and joint counts, coprime hits, gcd failures",
              wheel, len(masks), joints, hits, removed)


if __name__ == "__main__":
    prices()
    controls()

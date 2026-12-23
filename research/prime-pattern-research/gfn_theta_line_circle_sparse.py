"""Small controls for a selector that reads only a list of degrees."""

from cmath import exp
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, pi, sin

from gfn_theta_line_circle_discriminants import primes_through
from gfn_theta_line_circle_rectangle import box, direct


def conic(d, slope, modulus, target=1):
    coefficient, remainder = divmod(2-slope*slope, d)
    assert remainder == 0 and -coefficient*d-slope*slope == -2
    return [(u, m) for u in range(modulus) for m in range(modulus)
            if (coefficient*u*u-2*slope*u*m-d*m*m-target) % modulus == 0]


def embeddings():
    count = Counter()
    for order, start, stop in ((1, 17, 2048), (4, 17, 2048), (9, 2081, 4096)):
        for n in range(start, stop, 16):
            prime = all(n % p for p in range(3, isqrt(n)+1, 2))
            count["repeated"] += any(n % (p*p) == 0 for p in range(3, isqrt(n)+1, 2))
            hits = direct(n, *box(n, order))
            found = False
            for u, v in hits:
                if gcd(u, v) != 1:
                    count["content"] += 1
                    continue
                d = (2*u*u-v*v)//n
                assert 1 <= d <= 2*order**2 and gcd(u, d) == 1
                slope = v*pow(u, -1, d) % d
                m = (v-slope*u)//d
                assert (slope*slope-2) % d == 0
                assert ((2-slope*slope)//d)*u*u-2*slope*u*m-d*m*m == n
                assert u*u < 4*n*d and order**2*v*v < n
                count["even"] += d % 2 == 0
                count["multiple"] += sum((r*r-2) % d == 0 for r in range(d)) > 1
                count["primitive"] += 1
                found = True
            assert not prime or found
            count["primes"] += prime
    for key in ("even", "multiple", "primitive", "primes", "repeated", "content"):
        assert count[key]
    print("Boxes and slopes", dict(count))


def local_transforms():
    counts = Counter()
    for d, slope in ((1, 0), (2, 0), (7, 3), (14, 4), (17, 6)):
        for modulus in (2, 4, 8, 16, 32, 64, 5, 7, 11, 17, 23):
            table = conic(d, slope, modulus)
            unit = [exp(2j*pi*j/modulus) for j in range(modulus)]
            for h in range(modulus):
                for k in range(modulus):
                    result = sum(unit[(h*u+k*m) % modulus] for u, m in table)
                    g = gcd(h, k, modulus)
                    if modulus % 2:
                        if g == 1:
                            dual = (-d*h*h+2*slope*h*k+((2-slope*slope)//d)*k*k)
                            # det = -2; completing the square gives the inverse of 8t.
                            character = 1 if pow(2, (modulus-1)//2, modulus) == 1 else -1
                            reference = character*sum(
                                unit[(-t+dual*pow(8*t, -1, modulus)) % modulus]
                                for t in range(1, modulus))
                            assert abs(reference-result) < 1e-8
                            assert abs(result)**2 <= 4*modulus+1e-8
                            counts["odd"] += 1
                        else:
                            assert len(table) <= modulus+1
                    else:
                        assert abs(result)**2 <= 128**2*modulus*g
                        counts["binary"] += 1
                        counts["nonunit_frequency"] += 1 < g < modulus
                        counts["needs_g"] += abs(result)**2 > 4*modulus+1e-8 and g > 1
    assert counts["needs_g"]
    print("Complete transforms", dict(counts))


def periodized(z, period, limit):
    """Closed sine formula interpolating consecutive integer Fejer numerators."""
    low, rem = divmod(period, 2*limit)
    alpha = rem/(2*limit)
    z %= period
    if z:
        angle = pi*z/period
        first = sin(low*angle)/sin(angle)
        second = sin((low+1)*angle)/sin(angle)
    else:
        first, second = low, low+1
    return ((1-alpha)*first**2+alpha*second**2)/(low+alpha)**2


def dual_test(d, slope, modulus, horizontal, vertical, counts, center=(0, 0), target=1):
    table = conic(d, slope, modulus, target)
    period = d*modulus
    a = Fraction(period, 2*horizontal)
    c = Fraction(period, 2*vertical)
    first = [periodized(z-center[0], period, horizontal) for z in range(period)]
    second = [periodized(z-center[1], period, vertical) for z in range(period)]
    direct_sum = sum(first[u+j*modulus]*second[(slope*(u+j*modulus)+d*m) % period]
                     for u, m in table for j in range(d))
    roots = [exp(2j*pi*j/modulus) for j in range(modulus)]
    dual_sum = 0j
    nonzero = Counter()
    for k in range(-int(c), int(c)+1):
        for z in range(-int(a), int(a)+1):
            h, remainder = divmod(z+slope*k, d)
            if remainder:
                continue
            value = sum(roots[(h*u+k*m) % modulus] for u, m in table)
            weight = (1-abs(z)/a)*(1-abs(k)/c)
            if not weight:
                counts["boundary"] += 1
            phase = exp(-2j*pi*(z*center[0]+k*center[1])/period)
            dual_sum += float(weight)*value*phase
            if h or k:
                for g in range(1, modulus+1):
                    if modulus % g == h % g == k % g == 0:
                        nonzero[g] += 1
    scale = 4*horizontal*vertical/(d*modulus**2)
    assert abs(direct_sum-scale*dual_sum) < 1e-7
    counts["identities"] += 1
    counts["missing_zero"] += abs(direct_sum-scale*(dual_sum-len(table))) > 1e-7
    for g, number in nonzero.items():
        area = 8*a*c/(d*g*g)
        assert number <= area+2*a/g+4*c/(d*g)
        assert number <= area/2+2*c/g+2*a/(d*g)
        counts["divisors"] += 1
        counts["area_only"] += number > area
    return direct_sum


def dual_checks():
    counts = Counter()
    for d, slope, modulus in ((1, 0, 8), (2, 0, 12), (7, 3, 10), (14, 4, 15), (17, 6, 22)):
        for horizontal, vertical in ((3, 2), (9, 1), (30, 2), (110, 3), (111, 11)):
            dual_test(d, slope, modulus, horizontal, vertical, counts)
    assert counts["missing_zero"] and counts["area_only"] and counts["boundary"]
    print("Dual controls", dict(counts))


def translated():
    counts = Counter()
    cases = ((2, 0, 8, 5), (7, 3, 10, 3), (14, 4, 15, 8), (17, 6, 26, 7), (14, 4, 24, 17))
    for d, slope, modulus, target in cases:
        assert gcd(target, modulus) == 1
        for center in ((13, 0), (-17, 0), (0, 19), (0, -2)):
            horizontal, vertical = (2, 35) if center[0] else (35, 2)
            value = dual_test(d, slope, modulus, horizontal, vertical, counts, center, target)
            baseline = dual_test(d, slope, modulus, horizontal, vertical, counts, center)
            counts["wrong_target"] += abs(value-baseline) > 1e-7
    assert counts["wrong_target"] and counts["area_only"]
    print("Translated strips", dict(counts))

    root, radius = 166_096_418, 85_000_000
    base, count = 110_300_000, 2_063_687+292_992
    m_lo, m_hi = base+55_758_314, base+55_852_000
    assert 2_063_689+332_192_836//25 < 16_000_000
    assert m_lo-2*16_000_000 > radius+5000 and base < 112_000_000
    assert len(primes_through(63))*3 == 54 and len(primes_through(15))*2 == 12
    assert count < 1536**2
    terms = (
        40+1+root+radius-m_lo+54,
        40+count+m_hi//2,
        40+count+5000+1+root-m_lo//2+12,
    )
    probability = max(terms)+2+23+65_536+78_800_000-164_344_589
    assert probability < -40_000
    print("Translated charge exponents, panel probability exponent", terms, probability)


def moments():
    for maximum in (32, 255, 1024):
        primes = primes_through(maximum)
        weights = {d: 2**sum(d % p == 0 for p in primes) for d in range(1, maximum+1)}
        harmonic = sum(Fraction(1, d) for d in weights)
        assert sum(Fraction(w*w, d) for d, w in weights.items()) <= harmonic**4
        for power in (2, 3, 4):
            full = maximum*harmonic**(2**power-1)
            for order in (list(weights), sorted(weights, key=weights.get, reverse=True)):
                for size in (1, maximum//4, maximum):
                    total = sum(weights[d] for d in order[:size])
                    assert total**power <= size**(power-1)*full
    print("Harmonic bounds and subset checks", 3, 54)


def exponents():
    root, minimum_b = 166_096_418, 54_500_000
    top = 2*54_600_000+1
    selected = 83_000_000
    m_min = 106_517_084+48_402_916
    m_max = m_min+3
    count = 2_063_687
    starts = 171_699_999-(7_355_254+6*26)
    assert 106_517_084 < 112_000_000 and 1+top < 2**27
    assert count < 1500**2 and m_min > root-minimum_b+5000
    assert 8*4*128*64 < 2**40
    weighted = selected//2+54
    unweighted = (15*selected+top+(2**16-1)*27+15)//16
    terms = {
        "zero": 40+1+2*root-minimum_b-m_min+weighted,
        "area": 40+count+(m_max+1)//2+unweighted,
        "thin": 40+count+5000+root+1-m_min//2+weighted,
    }
    net = max(terms.values())+2+23+65_536-starts
    assert net < -6000
    print("Conditional starts, weighted and flat sum exponents", starts, weighted, unweighted)
    print("Per-rank count exponents, panel probability exponent", terms, net)


if __name__ == "__main__":
    embeddings()
    local_transforms()
    dual_checks()
    moments()
    exponents()
    translated()

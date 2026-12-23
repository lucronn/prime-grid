"""Depth limits for rotated witness comparisons on generalized Fermat primes."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import comb, gcd, log, prod, sqrt

from flint import fmpz

from gfn_bases import YEAR
from gfn_doubled_order import HIGH, LEFT, LOW, L, RIGHT, SHIFT
from gfn_witness_budget import two_term_rates
from structure import primes_through, progression_primes


PRIMES = primes_through(287)[2:]
SMALLEST = PRIMES[:8]
RISK = Fraction(1, 10**10)


def factors(value):
    """Prime exponents for odd inputs coprime to three, below 81921."""
    powers = {}
    for p in PRIMES:
        if p*p > value:
            break
        while value % p == 0:
            powers[p] = powers.get(p, 0)+1
            value //= p
    if value > 1:
        powers[value] = 1
    return powers


def envelope(primes, bits, upper, *, centered=False, start=None, center_last=False):
    # Work in log2 coordinates. The bit length brackets log2 p using integers.
    coefficients = [Fraction(1)] if start is None else list(start)
    scale = 4096
    for p in primes[1:]:
        floor = (p**scale).bit_length()-1
        a = Fraction((p-1)*scale, p*(floor+int(not upper)))
        if centered or (center_last and p == primes[-1]):
            # Convex cell averages majorize powers evaluated at their midpoints.
            half = Fraction(floor+int(upper), 2*scale)
            result = [coefficients[0], coefficients[0]*a]+[Fraction(0)]*(len(coefficients)-1)
            for j, c in enumerate(coefficients[1:], 1):
                for k in range(j+2):
                    result[k] += a*c*comb(j+1, k)*half**(j+1-k)/(j+1)
            coefficients = result
            continue
        integrated = [a*c/(j+1) for j, c in enumerate(coefficients)]
        coefficients = [*coefficients, Fraction(0)]
        for j, c in enumerate(integrated, 1):
            coefficients[j] += c
    return sum(c*bits**j for j, c in enumerate(coefficients))/(1 << bits)


def supports():
    # Eight odd primes leave room for at most one extra factor of two.
    smallest = prod(SMALLEST)
    assert smallest*4 > HIGH and smallest*2 < LOW
    assert HIGH//prod(SMALLEST[:-1]) < PRIMES[-1]

    def extend(start, chosen, value):
        remaining = 8-len(chosen)
        if remaining == 0:
            yield chosen, value
            return
        for i in range(start, len(PRIMES)-remaining+1):
            if value*prod(PRIMES[i:i+remaining]) > HIGH:
                break
            yield from extend(i+1, chosen+[PRIMES[i]], value*PRIMES[i])

    return [(primes, d) for primes, odd in extend(0, [], 1)
            for d in (odd, 2*odd) if LOW <= d <= HIGH]


def quantile():
    full = supports()
    assert len(full) == 21
    for bits in (48, 49):
        eight = max(envelope(primes, bits, True, centered=True) for primes, _ in full)
        seven = envelope(SMALLEST[:7], bits, True)
        print("Hybrid threshold, seven upper, centered eight upper", bits, float(seven), float(eight))
        if bits == 48:
            assert envelope(SMALLEST[:7], bits, False) > RISK
        else:
            assert max(seven, eight) < RISK
    for bits in (49, 50, 51):
        general = envelope(SMALLEST, bits, True)
        seven = envelope(SMALLEST[:7], bits, True)
        peak, d = max((envelope(primes, bits, True), d) for primes, d in full)
        low = max(envelope(primes, bits, False) for primes, _ in full)
        print("Bits, unrestricted upper, seven upper, strip 8 lower and upper, max D",
              bits, float(general), float(seven), float(low), float(peak), d)
        if bits == 49:
            assert low > RISK
        if bits == 50:
            assert max(seven, peak) < RISK < envelope(SMALLEST, bits, False)
        if bits == 51:
            assert general < RISK
    s = D(4)/5
    moment = prod((1-1/D(r))/(1-D(r)**(s-1)) for r in SMALLEST)
    for bits in (53, 54):
        tail = moment/2**(s*bits)
        print("Moment threshold", bits, float(tail))
        assert (tail < D("1e-10")) == (bits == 54)


def exact_tail(powers, threshold):
    """Convolve independent finite valuation masses, retaining indices below threshold."""
    counts = {1: 1} if threshold > 1 else {}
    denominator = 1
    for p, e in powers.items():
        total = p**e
        denominator *= total
        updated = {}
        for value, count in counts.items():
            factor = 1
            while value*factor < threshold and factor <= total:
                mass = total//factor
                updated[value*factor] = count*(mass-mass//p)
                factor *= p
        counts = updated
    return 1-Fraction(sum(counts.values()), denominator)


def sharp_cutoff():
    # The two-prime tail times 2^t drops just after each support point.
    # Between drops, its excess over a line is convex.
    limit = 1 << 48
    points = {limit}
    five = 1
    while five <= limit:
        y = five
        while y <= limit:
            points.add(y)
            y *= 7
        five *= 5
    line = (Fraction(122, 100), Fraction(1, 6))
    for y in points:
        tail = exact_tail({5: 24, 7: 24}, y)
        lower_log = Fraction((y**256).bit_length()-1, 256)
        assert y*tail <= line[0]+line[1]*lower_log
    full = supports()
    assert all(primes[:2] == [5, 7] for primes, _ in full)
    eight = max(envelope(primes[1:], 48, True, centered=True, start=line)
                for primes, _ in full)
    seven = [envelope(SMALLEST[:7], 48, True, centered=True),
             envelope(SMALLEST[:6]+[73], 48, True)]
    for p in PRIMES:
        if 29 <= p < 73:
            seven.append(envelope(SMALLEST[:6]+[p], 48, True, center_last=True))
    assert max(eight, *seven) < RISK
    print("Endpoints, seven upper, eight upper", len(points), float(max(seven)), float(eight))
    # This shallow survivor witnesses failure at the preceding integer threshold.
    d = 3_495_121_630
    assert all(x in LEFT and y in RIGHT and x*y == d for x, y in [(67210, 52003), (67298, 51935)])
    primes, = [primes for primes, value in full if value == d]
    assert prod(primes)*2 == d
    qs = progression_primes(2*L, 1 << 32)
    assert len(qs) == 24 and all(pow(d << SHIFT, L, q) != q-1 for q in qs)
    for bits in (47, 48):
        # All valuations above 24 already take the index beyond the threshold.
        tail = exact_tail(dict.fromkeys(primes, 24), 1 << bits)
        assert (tail < RISK) == (bits == 48)
        print("Shallow survivor, bits, tail times 10^22 rounded down", d, bits, int(tail*10**22))


def group_tests():
    checks = 0
    for odd in (1, 5, 7, 25, 35, 49, 175, 385, 1001, 1925, 5005):
        powers = factors(odd)
        assert prod(p**e for p, e in powers.items()) == odd
        # A cyclic group of order 64*odd, with eight rotations.
        m = 64*odd
        rotations = 8
        indices = Counter(gcd(u, m) for u in range(1, m, 2))
        for bound in (1, 2, 8, 32, 256, odd, odd+1):
            frequency = Fraction(sum(n for i, n in indices.items() if i >= bound), m//2)
            assert frequency == exact_tail(powers, bound)
        for exponent in (1, 2, 4, 5, 8, 16, 24, 40, 56, 280, 8*odd, m):
            hits = sum((u*exponent*rotations) % m == 0 for u in range(1, m, 2))
            expected = 0 if exponent % 8 else gcd(exponent, odd)*32
            assert hits == expected
            checks += m//2
    print("Complete group comparisons", checks)


def analogues():
    threshold = log(8/.05)
    for length in (4, 8):
        indices = []
        predicted = {32: [], 256: []}
        for d in range(73729, 81921, 2):
            if d % 3 == 0:
                continue
            base = d << SHIFT
            m = base**length
            n = m+1
            if not fmpz(n).is_prime():
                continue
            assert pow(3, m//2, n) == m
            powers = {p: e*length for p, e in factors(d).items()}
            order = m
            for p in powers:
                while order % p == 0 and pow(3, order//p, n) == 1:
                    order //= p
            index = m//order
            rotations = 2*length
            gap = order//rotations
            assert order == gap*rotations
            assert pow(3, gap*rotations, n) == 1
            assert all(pow(3, (gap//p)*rotations, n) != 1
                       for p in [2, *powers] if gap % p == 0)
            depth = (gap-1).bit_length()
            indices.append((index, d, (m//2).bit_length()-1-depth))
            for bound, rates in predicted.items():
                rates.append(float(exact_tail(powers, bound)))
        print("L, prime count, largest index and D, largest stage saving",
              length, len(indices), max(indices)[:2], max(x[2] for x in indices))
        for bound, rates in predicted.items():
            count = sum(i >= bound for i, _, _ in indices)
            mean = sum(rates)
            variance = sum(p*(1-p) for p in rates)
            radius = threshold/3+sqrt((threshold/3)**2+2*threshold*variance)
            print("Threshold, observed, predicted, radius", bound, count, mean, radius)
            assert abs(count-mean) <= radius


def prices(bits):
    with redirect_stdout(None):
        plain = max(two_term_rates())
    assert 2*L == 1 << 24
    # Grant a full extra step for signed exponents and round any fractional step up.
    steps = 24+bits
    print("Two-part and side-certified lower bounds on log2 gap",
          SHIFT*L-24, 332_192_806-16*L-24)
    for jobs, price in ((1_660_976, "110665.13669546"), (1_678_004, "111769.32969792")):
        credit = steps*plain*jobs/YEAR
        assert credit < 1
        print("Jobs, steps, seconds/job, projected years, percent saved",
              jobs, steps, round(steps*plain, 8), round(credit, 9), round(100*credit/D(price), 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        quantile()
        sharp_cutoff()
        group_tests()
        analogues()
        prices(48)

"""Joint local norm obstructions on ordinary rank intervals."""

from bisect import bisect_left
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, prod


getcontext().prec = 55
WIDTH = 352256
CALLS = 5306
MAX_BITS = 5000000
SIEVE_ERROR = D("1e-10")
LOW_OCC = D(".00041311427")
HIGH_OCC = D(".00041311433")
HIGH_PRIME = D(13404080092) / 10**17 * D("1.000001")
FIRST_ERROR = D("1.402e-10")
RMS_ERROR = D(".000016741")


def valuation(value, prime):
    assert value > 0
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def obstructed(label, prime, exponent):
    order = valuation(label, prime)
    return prime % 8 in (5, 7) and order % 2 == 1 and order < exponent


def prime_intervals(start, step, length, prime, exponent):
    """Half-open ranges obstructed by one supplied inert prime power."""
    assert 0 < length <= prime and min(start, step) > 0
    if prime % 8 not in (5, 7):
        return []
    common = valuation(step, prime)
    if valuation(start, prime) < common:
        return [(0, length)] if obstructed(start, prime, exponent) else []
    if common >= exponent:
        return []
    scale = prime**common
    one = -(start // scale) * pow(step // scale, -1, prime) % prime
    if one >= length:
        return [(0, length)] if common % 2 else []
    intervals = []
    if common % 2:
        if one:
            intervals.append((0, one))
        if one + 1 < length:
            intervals.append((one + 1, length))
    if obstructed(start + one * step, prime, exponent):
        intervals.append((one, one + 1))
    return intervals


def uncovered(start, step, length, powers):
    """Build the ordered complement with no loop over the ranks."""
    intervals = sorted(interval for prime, exponent in powers
                       for interval in prime_intervals(start, step, length, prime, exponent))
    gaps = []
    right = 0
    for left, end in intervals:
        if left > right:
            gaps.append((right, left))
        right = max(right, end)
    if right < length:
        gaps.append((right, length))
    return gaps


def first_possible(gaps, left, right):
    index = bisect_left(gaps, (left, 0))
    if index and gaps[index - 1][1] > left:
        return left
    if index < len(gaps) and gaps[index][0] < right:
        return gaps[index][0]
    return None


def direct_modular():
    checks = squarefree = even = 0
    for prime, max_power in ((2, 6), (3, 4), (5, 4), (7, 3), (11, 2),
                             (13, 2), (17, 2), (19, 2), (23, 2)):
        for exponent in range(1, max_power + 1):
            modulus = prime**exponent
            rows = {(2*x*x + x) % modulus for x in range(modulus)}
            cols = {(9*z*z - 2*z) % modulus for z in range(modulus)}
            levels = {(x + z) % modulus for x in rows for z in cols}
            for level in range(modulus):
                label = 72*level + 17
                assert (level not in levels) == obstructed(label, prime, exponent)
                if prime % 8 in (5, 7) and label % prime == 0 and level in levels:
                    squarefree += exponent == 1
                    even += exponent >= 3 and valuation(label, prime) == 2
                checks += 1
    assert squarefree and even
    print("direct residue checks, squarefree and even controls", checks, squarefree, even)


def check_panels():
    length = 5
    steps = (1, 3, 5, 7, 11, 13, 25, 35, 49, 125)
    limit = 62 + (length - 1)*max(steps)
    coord = range(-isqrt(limit) - 1, isqrt(limit) + 2)
    sites = Counter(2*x*x + x + 9*z*z - 2*z for x, z in product(coord, repeat=2))
    largest = 72*limit + 17
    inert = [p for p in range(5, isqrt(largest) + 1)
             if p % 8 in (5, 7) and all(p % d for d in range(2, isqrt(p) + 1))]
    powers = []
    for p in inert:
        exponent = 1
        while p**exponent <= largest:
            exponent += 1
        powers.append((p, exponent))
    intervals = missed = repeated = nonunit = false_counts = 0
    for origin, increment in product(range(63), steps):
        start, step = 72*origin + 17, 72*increment
        occupied = [sites[origin + increment*i] > 0 for i in range(length)]
        for chosen in (powers[:2], powers):
            gaps = uncovered(start, step, length, chosen)
            hits = [sum(obstructed(start + step*i, p, e) for p, e in chosen)
                    for i in range(length)]
            repeated += max(hits) > 1
            nonunit += any(step % p == 0 and start % p == 0 for p, _ in chosen)
            for left in range(length):
                for end in range(left + 1, length + 1):
                    actual = first_possible(gaps, left, end)
                    expected = next((i for i in range(left, end) if not hits[i]), None)
                    assert actual == expected
                    true = next((i for i in range(left, end) if occupied[i]), None)
                    assert true is None or actual is not None and actual <= true
                    if chosen is powers:
                        assert actual == true
                    else:
                        missed += actual != true
                    false_counts += sum(hits[left:end]) == end - left and true is not None
                    intervals += 1
    assert min(missed, repeated, nonunit, false_counts) > 0
    print("intervals, shallow misses, repeats, nonunit, false totals",
          intervals, missed, repeated, nonunit, false_counts)


def check_sieve():
    primes = (5, 7, 13, 23)
    density = prod(Fraction(p - 1, p) for p in primes)
    checks = 0
    for start, step, size in product(range(1, 8), (1, 2, 3, 8), (19, 61, 128)):
        assert gcd(step, prod(primes)) == 1
        labels = [start + step*i for i in range(size)]
        exact = Fraction(sum(gcd(n, prod(primes)) == 1 for n in labels), size)
        observed = model = Fraction(0)
        for k in range(len(primes) + 1):
            for subset in combinations(primes, k):
                modulus = prod(subset)
                count = sum(n % modulus == 0 for n in labels)
                assert abs(modulus*count - size) < modulus
                observed += Fraction((-1)**k * count, size)
                model += Fraction((-1)**k, modulus)
            assert (-1)**k * (observed - exact) >= 0
            assert (-1)**k * (model - density) >= 0
            assert abs(observed - model) <= Fraction(sum(comb(4, j) for j in range(k+1)), size)
            checks += 1
        assert observed == exact and model == density
    print("finite sieve cutoffs", checks)


def check_dependence():
    # Each hidden state has three equiprobable offsets. Each offset
    # specifies prime, local survivor and occupied indicators together.
    choices = ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1))
    bad_independence = bad_variance = checks = 0
    for first, second in product(combinations(choices, 3), repeat=2):
        for panels in (2, 3, 4):
            law = [tuple(map(sum, zip(*draw))) for offsets in (first, second)
                   for draw in product(offsets, repeat=panels)]
            chance = Fraction(sum(primes > 0 for primes, _, _ in law), len(law))
            rate = Fraction(sum(row[0] for row in law), panels*len(law))
            assert chance <= 1 - (1 - rate)**panels
            bad_independence += chance < 1 - (1 - rate)**panels
            def variance(values):
                avg = Fraction(sum(values), len(values))
                return sum((x - avg)**2 for x in values) / len(values)
            vs = variance([s for _, s, _ in law])
            vo = variance([o for _, _, o in law])
            vw = variance([s-o for _, s, o in law])
            assert (vw-vs-vo)**2 <= 4*vs*vo
            bad_variance += vw > vs+vo
            checks += 1
    assert min(bad_independence, bad_variance) > 0
    print("dependent laws, independence and variance failures",
          checks, bad_independence, bad_variance)


def check_constants():
    log_y = D(25)*D(2).ln()
    pi_lower = D("3.14159")
    constant = ((1/(8*pi_lower) + 1/(4*pi_lower*log_y) + 6/log_y**2)
                + (1/(2*pi_lower*log_y) + 3/log_y**2)*D(8).ln())
    assert constant < D(".11")
    error = D(".22")*(3*log_y + 4)/D(2**25).sqrt() + D(2)**-25
    assert error < D(".0022")
    total = (D(MAX_BITS)/25).ln()/2 + error
    assert total < D("6.11")
    cut = D("6.11")**32/factorial(32)
    assert 32*MAX_BITS + 6 + 100 < 166096532-1
    assert cut + D(2)**-100 < SIEVE_ERROR
    # Two inert classes in the upper half of the 80-bit interval.
    supply = D(2)**79/(2*80*D(2).ln()) - D(".44")*2**40*80*D(2).ln()
    annual = 320*10**9*8*31557600
    assert supply > 60*annual
    print("AP constant, product error, sieve gap, 80-bit traversal years",
          constant, error, cut, supply/annual)


def moments(panels, high, width):
    count = panels*WIDTH
    same = count*(WIDTH-1)
    other = count*(count-WIDTH)
    enlarged = high*(1 + D(2)**-91)
    pair = enlarged*(high + FIRST_ERROR)
    rms = width + RMS_ERROR*enlarged.sqrt()
    variance = (count*high + same*(pair - (high-width)**2)
                + other*(high**2 + rms**2 - (high-width)**2))
    return variance.sqrt()


def unresolved(panels, bits):
    central = (D(25)/bits).sqrt()
    low = central*D("-.0022").exp() - SIEVE_ERROR
    high = central*D(".0022").exp() + SIEVE_ERROR
    mean = panels*WIDTH*(low - HIGH_OCC)
    deviation = moments(panels, high, 2*SIEVE_ERROR)
    deviation += moments(panels, HIGH_OCC, HIGH_OCC-LOW_OCC)
    return mean, deviation


def lower_tail(mean, deviation, threshold):
    if mean <= threshold:
        return D(1)
    return deviation**2 / (deviation**2 + (mean - threshold)**2)


def schedule():
    # Include joint level collisions, shared high primes, and seed failure.
    assert 120*(2**20-1)*D(2)**-60 < D("1.1e-10")
    assert 46 + 28 + 1 - 200 < -120
    exceptional = D("1.11e-10")
    gib = 8*2**30
    for panels in (10, 11, 12, 13):
        early = 1 - (1 - WIDTH*HIGH_PRIME)**panels
        print("panels, union and Jensen prime upper", panels, panels*WIDTH*HIGH_PRIME, early)
        for bits in (80, 1000000, 2500000, MAX_BITS):
            mean, deviation = unresolved(panels, bits)
            ceiling = early + lower_tail(mean, deviation, CALLS) + exceptional
            print("depth, empties mean lower, SD upper, fallback ceiling",
                  bits, round(mean, 5), round(deviation, 5), round(ceiling, 10))
        if panels == 11:
            assert ceiling < D(".5")
        single = 2*MAX_BITS*mean/gib
        total = sigma = D(0)
        previous = 200
        for bits in range(10000, MAX_BITS+1, 10000):
            mean, deviation = unresolved(panels, bits)
            total += 2*(bits-previous)*mean
            sigma += 2*(bits-previous)*deviation
            previous = bits
        print("GiB, single depth, integrated, SD", single, total/gib, sigma/gib)
        for fallbacks in (0, CALLS):
            lower = total - 2*(MAX_BITS-200)*fallbacks
            ceiling = early + lower_tail(lower, sigma, 16*gib) + exceptional
            best = int((lower - sigma*((D(".5")+early+exceptional) /
                                     (D(".5")-early-exceptional)).sqrt()) / gib)
            print("fallbacks, 16 GiB ceiling, certified integer GiB",
                  fallbacks, min(1, ceiling), best)
            if panels == 11 and not fallbacks:
                assert ceiling < D(".5")
    remaining = D("20077978.73908")
    print("seconds per suffix/local call or direct rank plus local check",
          remaining/CALLS, remaining/(16*WIDTH+2645))


def check_grouped():
    checks = loose = 0
    for hits in product(range(4), repeat=3):
        upper = [1 - h + comb(h, 2) for h in hits]
        debit = sum(comb(hits[j], 2)*prod(upper[:j] + upper[j+1:]) for j in range(3))
        assert prod(upper) - debit <= int(not any(hits)) <= prod(upper)
        loose += prod(upper) > int(not any(hits))
        checks += 1
    hidden = 137*5**4
    assert hidden % 72 == 17 and valuation(hidden, 5) == 4
    level = (hidden - 17)//72
    signed = range(-isqrt(level)-1, isqrt(level)+2)
    assert any(2*x*x+x+9*z*z-2*z == level for x, z in product(signed, repeat=2))
    assert loose
    sums = 0
    for label in range(17, 30000, 72):
        flags = []
        for prime in (5, 7, 13, 23, 29, 31):
            bad = int(label % prime == 0) - int(label % prime**2 == 0) + int(label % prime**3 == 0)
            assert bad == int(valuation(label, prime) not in (0, 2))
            flags.append((flags[-1] if flags else 1)*(1-bad))
        edges = (0, 1, 3, 7, 8, 11, 19)
        total = sum(flag*(b-a) for flag, a, b in zip(flags, edges, edges[1:]))
        second = sum(flag*(b*b-a*a) for flag, a, b in zip(flags, edges, edges[1:]))
        assert total**2 == second
        sums += 1
    print("grouped cuts, loose upper, nested second moments", checks, loose, sums)


def grouped_error():
    cuts = ((25, 1000000, 36), (1000000, 4000000, 12), (4000000, 10000000, 8))
    gaps = []
    for lower, upper, order in cuts:
        mass = (D(upper)/lower).ln()/2 + D(".0022")
        gaps.append((mass + D(2)**-25).exp()*mass**order/factorial(order))
    assert sum(upper*k for _, upper, k in cuts) == 164000000
    assert 164000000 + 2*56 + 24 + 100 < 166096532 - 1
    relative = sum(gaps)*prod(1 + gap for gap in gaps)
    assert relative < D("1e-7")
    assert D(1)/(3*D(2)**75) + D(2)**-100 < D(2)**-70
    print("group relative errors, total", *gaps, relative)


def empty_rates(bits):
    central = (D(25)/bits).sqrt()
    low, high = central*D("-.0022").exp(), central*D(".0022").exp()
    error = high*D("1e-7") + D(2)**-100
    width = 2*error + HIGH_OCC - LOW_OCC + D(2)**-70
    return low-error-HIGH_OCC, high+error-LOW_OCC+D(2)**-70, width


def weighted_deviation(panels, high, width, second, length=WIDTH):
    count = panels*length
    same = count*(length-1)
    other = count*(count-length)
    extended = second*(1 + D(2)**-91)
    base = 2*high*width
    within = base + high**2*D(2)**-91 + FIRST_ERROR*extended
    between = base + (width + RMS_ERROR*extended.sqrt())**2
    return (count*second + same*within + other*between).sqrt()


def weighted_rates(limit):
    low = high = width = second = D(0)
    last = 200
    for bits in [j*j for j in range(15, isqrt(limit)+1)] + [limit]:
        l, h, d = empty_rates(bits)
        weight = D(bits-last)/(limit-200)
        low += weight*l
        high += weight*h
        width += weight*d
        second += weight*D(bits+last-400)/(limit-200)*h
        last = bits
    return low, high, width, second


def weighted_schedule():
    limit = 10000000
    low, high, width, second = weighted_rates(limit)
    gib = 8*2**30
    for panels in (11, 12, 13, 14):
        count = panels*WIDTH
        early = 1 - (1 - WIDTH*HIGH_PRIME)**panels + D("1.11e-10")
        for bits in (MAX_BITS, 8000000, limit):
            l, h, d = empty_rates(bits)
            deviation = weighted_deviation(panels, h, d, h)
            chance = early + lower_tail(count*l, deviation, CALLS)
            if panels == 12 and bits == 8000000:
                assert chance < D(".474509")
            if bits == limit:
                assert chance > D(".5")
            print("new depth, panels, mean lower, SD upper, ceiling",
                  bits, panels, round(count*l, 5), round(deviation, 5), round(min(1, chance), 10))
        deviation = weighted_deviation(panels, high, width, second)
        mean = 2*(limit-200)*(count*low-CALLS)/gib
        sigma = 2*(limit-200)*deviation/gib
        chance = early + lower_tail(mean, sigma, 16)
        if panels == 14:
            assert chance < D(".497228")
        else:
            assert chance > D(".5")
        print("new integrated panels, GiB mean lower after exceptions, SD upper, ceiling",
              panels, round(mean, 7), round(sigma, 7), round(min(1, chance), 10))
    inventory(limit, low, high, width, second)


def inventory(limit, low, high, width, second):
    panels, length, calls = 22, 244475, 4548
    count = panels*length
    assert count < 2**23
    collision = comb(panels, 2)*(2*length-1)*D(2)**-60
    exception = collision + D(2)**-120 + D(2)**-59
    assert exception < D("1e-10")
    a, b, d = empty_rates(limit)
    deviation = weighted_deviation(panels, b, d, b, length)
    chance = lower_tail(count*a, deviation, calls) + exception
    assert chance < D(".5")
    print("inventory levels, exception, depth mean lower, SD upper, ceiling",
          count, exception, count*a, deviation, chance)
    scale = D(2*(limit-200))/(8*2**30)
    mean = scale*(count*low-calls)
    sigma = scale*weighted_deviation(panels, high, width, second, length)
    endpoint = mean - sigma*((D(".5")+exception)/(D(".5")-exception)).sqrt()
    threshold = int(endpoint)
    assert threshold > 16
    print("inventory GiB mean after exceptions, SD upper, half crossing", mean, sigma, endpoint)
    for size in (16, threshold, threshold+1):
        chance = lower_tail(mean, sigma, size) + exception
        assert (chance < D(".5")) == (size <= threshold)
        print("inventory GiB, ceiling", size, min(1, chance))
    print("inventory seconds per call", D("20077978.73908")/calls)


if __name__ == "__main__":
    direct_modular()
    check_panels()
    check_sieve()
    check_dependence()
    check_constants()
    schedule()
    check_grouped()
    grouped_error()
    weighted_schedule()

"""Uniform real norm records, with explicit padding and a hard-budget comparison."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from gfn_aligned_supply import prime_flags
from gfn_theta_line_circle_cofactor import SHIFT, Y
from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS, EXECUTION, FLOOR, rate


def binary_pair(modulus, parameter, branch):
    """Norm one in the identity branch, then scale to the prescribed half step."""
    seed = 1+modulus//4
    t = parameter
    scale = seed*pow(1-2*t*t, -1, modulus)
    x = (1+2*t*t)*scale
    y = 2*t*scale
    if branch & 1:
        x = -x
    if branch & 2:
        x += modulus//2
    return x % modulus, y % modulus


def odd_pair(p, modulus, tag):
    """Tags for the two projective charts. A pole requires a new local draw."""
    if tag < modulus:
        t = tag
        numerator, denominator = 1+2*t*t, 1-2*t*t
    else:
        t = (tag-modulus)*p
        numerator, denominator = t*t+2, t*t-2
    if denominator % p == 0:
        return None
    inverse = pow(denominator, -1, modulus)
    x, y = numerator*inverse, 2*t*inverse
    if p == 3:
        x, y = x+2*y, x+y
    return x % modulus, y % modulus


def codes(p, modulus):
    if p == 2:
        return [binary_pair(modulus, t, branch)
                for t in range(modulus//2) for branch in range(4)]
    return [point for tag in range(modulus+modulus//p)
            if (point := odd_pair(p, modulus, tag)) is not None]


def local():
    counts = Counter()
    for p, q in ((2, 16), (2, 32), (2, 64), (2, 256), (3, 3),
                 (5, 5), (5, 25), (5, 125), (7, 7), (7, 49),
                 (11, 121), (17, 17), (17, 289), (23, 23)):
        target = 1+q//2 if p == 2 else (2 if p == 3 else 1)
        pairs = codes(p, q)
        direct = {(x, y) for x in range(q) for y in range(q) if (x*x-2*y*y-target) % q == 0}
        expected = 2*q if p == 2 else q//p*(p-character(p))
        assert set(pairs) == direct and len(pairs) == len(direct) == expected
        if p == 2:
            counts["lost_branch"] += len(direct-set(pairs[::2]))
        else:
            counts["lost_infinity"] += len(direct-{odd_pair(p, q, j) for j in range(q)})
            counts["poles"] += q+q//p-len(pairs)
        counts["tables"] += 1
        counts["pairs"] += expected
    assert counts["poles"] and counts["lost_branch"] and counts["lost_infinity"]
    print("Local", dict(counts))


def residue_pairs(modulus, primes):
    moduli, options = [], []
    remainder = modulus
    for p in primes:
        q = 1
        while remainder % p == 0:
            q *= p
            remainder //= p
        moduli.append(q)
        options.append(codes(p, q))
    assert remainder == 1 and prod(moduli) == modulus
    weights = [modulus//q*pow(modulus//q, -1, q) for q in moduli]
    for row in product(*options):
        yield tuple(sum(weight*point[j] for weight, point in zip(weights, row)) % modulus
                    for j in (0, 1))


def volume(first, modulus, starts, primes):
    last = first+(starts-1)*modulus
    vertical = isqrt((last-1)//2)
    ys = (vertical+modulus-1)//modulus
    xs = 1+isqrt((starts-1)**2//(4*first))
    size = 2*modulus
    for p in primes[1:]:
        size = (size//p)*(p-character(p))
    return size, vertical, xs, ys


def lift(first, modulus, starts, x0, y0, vertical, xs, ys):
    for j in range(ys):
        y = (y0 or modulus)+j*modulus
        if y > vertical:
            continue
        low = isqrt(first+2*y*y-1)+1
        left = low+(x0-low) % modulus
        for k in range(xs):
            x = left+k*modulus
            n = x*x-2*y*y
            if x > 2*y and n < first+starts*modulus:
                index, remainder = divmod(n-first, modulus)
                assert not remainder and 0 <= index < starts
                yield index, x, y


def wheel(shift, bound, starts, coefficients):
    primes = primes_through(bound)
    factor = (1 << shift)*prod(primes[2:])
    start = next(w for w in (1, 5) if (factor*w) % 3 == 1)
    costs = []
    counts = Counter()
    levels = set()
    for coefficient in coefficients:
        modulus = 6*factor*coefficient
        first = 1+factor*coefficient*start
        size, vertical, xs, ys = volume(first, modulus, starts, primes)
        raw = size*xs*ys
        costs.append(raw)
        counts["raw"] += raw
        counts["multi_y"] += ys > 1
        counts["multi_x"] += xs > 1
        expected = set()
        for j in range(starts):
            n = first+j*modulus
            levels.add(n)
            prime = all(n % f for f in range(2, isqrt(n)+1))
            found = 0
            for y in range(1, isqrt((n-1)//2)+1):
                x = isqrt(n+2*y*y)
                if x*x-2*y*y == n and 2*y < x:
                    expected.add((j, x, y))
                    found += 1
                    counts["content"] += gcd(x, y) > 1
            assert not prime or found == 1
            counts["primes"] += prime
            counts["occupied"] += found > 0
            counts["multiple"] += found > 1
            counts["empty"] += found == 0
        observed = set()
        residues = 0
        for x0, y0 in residue_pairs(modulus, primes):
            residues += 1
            assert (x0*x0-2*y0*y0-first) % modulus == 0
            for point in lift(first, modulus, starts, x0, y0, vertical, xs, ys):
                assert point not in observed
                observed.add(point)
        assert observed == expected and residues == size and raw > len(observed)
        counts["records"] += len(observed)
        counts["endpoints"] += sum(j in (0, starts-1) for j, _, _ in observed)
    cap = max(costs)
    assert len(set(costs)) > 1
    probabilities = [Fraction(raw, cap)/raw for raw in costs]
    assert all(p == Fraction(1, cap) for p in probabilities)
    assert counts["multiple"] and counts["empty"] and counts["endpoints"]
    print("Toy wheel, shift, starts, padded sizes, distinct levels", bound, shift, starts, costs, len(levels))
    print("Record totals", dict(counts))
    return counts


def quota(p, mean, debit):
    exact = (1-FLOOR-debit).ln()/(1-p/mean).ln()
    return int(exact.to_integral_value(rounding=ROUND_CEILING))


def campaign():
    assert 112_000_000+48_402_919+25+3 < 160_403_000
    assert 171_789_859-166_096_418 > 5_600_000
    assert 166_096_404-160_403_000 > 5_600_000
    with localcontext() as ctx:
        ctx.prec = 65
        low, high = D(".9999866037"), D(".9999866038")
        slots = (D(1)+D(2)**-25)*(1+D(2)**-100)**2
        assert high*slots/(D(2).sqrt()*D(".623")) < D(8)/7
        assert low/(D(8)/7+D(2)**-100) > D(".8749882782")
        proof = 2*TARIFF*(2*BITS-SHIFT)
        debit = EXECUTION+D("1.2")**2/(Y-1)+D(2)**-127
        unit_loss = D(1)/Y+D(2)**-100
        print("Record enrichment lower and upper", *(round(1/m, 14) for m in (high, low)))
        for density, cap in ((D(1), 6_018_295), (D(".99"), 6_078_984)):
            p = rate(25, density)

            direct = quota(p, D(1), debit)
            kept = quota(p, high, debit)
            assert direct-kept == 71 and quota(p, low-unit_loss, debit) == kept
            assert 1-(1-p/high)**kept-debit >= FLOOR
            assert 1-(1-p/(low-unit_loss))**(kept-1)-debit < FLOOR
            margin = 1-(1-p/high)**kept-debit-FLOOR
            raw_buffer = D(".8749882782")*cap-kept
            assert raw_buffer > 0
            shortage = (-2*raw_buffer**2/cap).exp()
            assert shortage+D(2)**-120 < margin
            assert cap < 2**23 and cap*(2_063_689*128+5) < 2**52
            direct_price = 75*DAY+(direct+1)*proof
            planted_price = 75*DAY+(kept+1)*proof
            print("Density, direct and accepted quotas, raw cap, net margin, shortage",
                  density, direct, kept, cap, round(margin, 15), round(shortage, 15))
            print("Prices before extra work, percentage saved, factor, seconds per proposal",
                  round(direct_price/YEAR, 6), round(planted_price/YEAR, 6),
                  round(100*(1-planted_price/direct_price), 10),
                  round(direct_price/planted_price, 10), round((direct_price-planted_price)/cap, 6))


def screen_controls():
    for p in (5, 7, 11, 13, 17, 19, 23, 31, 41, 43):
        passed = sum((x*x-2*y*y) % p != 0 for x in range(p) for y in range(p))
        assert passed == (p-1)*(p-character(p))
    for modulus in (35, 77, 119):
        passed = sum(gcd(x*x-2*y*y, modulus) == 1
                     for x in range(modulus) for y in range(modulus))
        assert passed == prod((p-1)*(p-character(p)) for p in primes_through(modulus)
                              if modulus % p == 0)
    # Compare counts on every translated lattice with the real hyperbolic sector.
    ell = sum(Fraction(1, (2*j+1)*2**(j+1)) for j in range(60))
    checks = 0
    for first, last, modulus in ((41, 8201, 7), (641, 81689, 35), (321, 201601, 77)):
        counts = Counter()
        for y in range(1, isqrt((last-1)//2)+1):
            left = max(2*y+1, isqrt(first+2*y*y-1)+1)
            right = isqrt(last+2*y*y)
            for x in range(left, right+1):
                counts[x % modulus, y % modulus] += 1
        area = (last-first)*ell/2
        for a, b in product(range(modulus), repeat=2):
            error = abs(counts[a, b]*modulus**2-area)
            assert error+Fraction(last, 2**60) < 3*modulus*isqrt(last)
            checks += 1
    print("Local screen checks, composite moduli and translated classes", 10, 3, checks)


def extension():
    stop = 39_000_000
    flags = bytearray([1])*((stop-Y)//2)
    small = prime_flags(isqrt(stop))
    for p in range(3, len(small), 2):
        if small[p]:
            first = -(Y+1)*pow(2, -1, p) % p
            flags[first::p] = bytes((len(flags)-1-first)//p+1)
    assert flags.count(1) == 312_713 and stop**4 < 2**101
    index = -1
    for _ in range(202_048):
        index = flags.index(1, index+1)
        yield Y+1+2*index


def survival(primes, record):
    scale = 1 << 128
    value = scale
    for p in primes:
        if record:
            value = value*(p-1)*(p-character(p))//(p*p)
        else:
            value = value*(p-1)//p
    low = D(value)/scale
    high = D(value+len(primes))/scale
    if record:
        # Panel interval from the signed divisor sum in circle_edges.
        low *= D("8388495.624441678")/2**23
        high *= D("8388495.624441680")/2**23
    # Includes the geometric discrepancy and decimal presentation slack.
    return low-D("1e-22"), high+D("1e-22")


def crossover(bounds, extra, debit, *, matched_inert=False):
    """First direct prefix matching the record quota and then its one-draw yield."""
    low, high = bounds["all", False]
    record_low, record_high = bounds["all", True]
    rates = [rate(25, density) for density in (D(1), D(".99"))]
    targets = [quota(p, record_high, debit) for p in rates]
    first_ties = [None, None]
    for count in range(326):
        if count:
            prime = extra[count-1]
            low = low*(prime-1)/prime-D("1e-60")
            high = high*(prime-1)/prime+D("1e-60")
            if matched_inert:
                assert character(prime) == -1
                square = prime*prime
                record_low = record_low*(square-1)/square-D("1e-60")
                record_high = record_high*(square-1)/square+D("1e-60")
        for j, p in enumerate(rates):
            tests = quota(p, high, debit)
            assert tests == quota(p, low, debit)
            assert quota(p, record_low, debit) == targets[j] == quota(p, record_high, debit)
            # Both proposal caps provide at least 12,000 spare acceptances in expectation.
            for mass, required in ((high, tests), (record_high, targets[j])):
                assert 1-(1-p/mass)**required-debit-FLOOR > D("1e-14")
            if tests <= targets[j] and first_ties[j] is None:
                assert tests == targets[j]
                first_ties[j] = count
        if count < 325:
            assert low > record_high
        else:
            assert high < record_low
        if count >= 324:
            print("Matched inert, extra count, endpoint, mass ratio interval", matched_inert,
                  count, extra[count-1], round(low/record_high, 16), round(high/record_low, 16))
    assert first_ties == [322, 321]
    print("First direct ties", first_ties)


def extra_prices():
    primes = list(extension())
    common = primes[:200_000]
    split = [p for p in common if character(p) == 1]
    inert = [p for p in common if character(p) == -1]
    assert len(split)+len(inert) == len(common)
    assert 202_048*101//4+160_403_000 < 166_096_404-1000
    assert 166_096_418+202_048*101//4+6 < 171_789_859-1000
    print("Extra primes, split count, last common and extended primes",
          len(common), len(split), common[-1], primes[-1])
    with localcontext() as ctx:
        ctx.prec = 65
        debit = EXECUTION+D("1.2")**2/(Y-1)+D(2)**-127
        proof = 2*TARIFF*(2*BITS-SHIFT)
        pools = {"split": split, "inert": inert, "all": common,
                 "prefix": common[:len(split)], "longer": primes}
        bounds = {(name, record): survival(pool, record) for name, pool in pools.items()
                  for record in (False, True) if not record or name in ("split", "inert", "all")}
        extra = primes[len(common):]
        crossover(bounds, extra, debit)
        crossover(bounds, [p for p in extra if character(p) == -1], debit, matched_inert=True)
        for name in ("split", "inert", "all"):
            direct = bounds[name, False]
            planted = bounds[name, True]
            print(name, "direct, record mass and matched enrichment interval",
                  round(direct[0], 12), round(planted[0], 12),
                  round(direct[0]/planted[1], 12), round(direct[1]/planted[0], 12))
        for density in (D(1), D(".99")):
            p = rate(25, density)
            results = {}
            for key, (low, high) in bounds.items():
                tests = quota(p, high, debit)
                assert tests == quota(p, low, debit)
                accepted = low*(D(".874999999999") if key[1] else 1)
                attempts = int(((tests+12000)/accepted).to_integral_value(rounding=ROUND_CEILING))
                assert attempts < 2**23
                abort = (-2*(attempts*accepted-tests)**2/attempts).exp()
                assert 1-(1-p/high)**tests-debit-abort-D(2)**-120 >= FLOOR
                results[key] = tests, attempts
            print("Density, direct/record quotas and caps", density, results)
            for name in ("split", "inert", "all", "prefix", "longer"):
                baseline = results[name, False][0]
                target = "split" if name == "prefix" else ("all" if name == "longer" else name)
                tests, attempts = results[target, True]
                saved = (baseline-tests)*proof
                price = 75*DAY+(baseline+1)*proof
                print(name, "saved tests, years, percent, ratio, seconds per raw",
                      baseline-tests, round(saved/YEAR, 6), round(100*saved/price, 9),
                      round(price/(price-saved), 9), round(saved/attempts, 4))
            assert results["longer", False][0] < results["all", True][0]
            assert results["split", True][0] < results["split", False][0]
            assert results["inert", True][0] > results["inert", False][0]


if __name__ == "__main__":
    local()
    first_counts = wheel(3, 5, 521, (1, 4))
    last_counts = wheel(4, 7, 37, (1, 4, 7, 10))
    assert first_counts["multi_x"] and first_counts["multi_y"]
    assert first_counts["content"]+last_counts["content"] > 0
    campaign()
    screen_controls()
    extra_prices()

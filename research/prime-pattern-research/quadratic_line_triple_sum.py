"""Joint trit acquisition by sorting the factors, with direct miniature controls."""

from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial, gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from quadratic_line_cubes import B, EXCEPTION_MASS, actual_triples, first_term
from quadratic_line_ideal import interval_count
from quadratic_line_start import K_BITS
from structure import primes_through


def root_products(a, z, t0, top):
    """Enumerate admissible q=xy, their divisors, and polynomial roots modulo q."""
    def norm(i):
        return a*a-2*(z*(t0+18*i))**2

    # Each prime divides x or y and both are at most sqrt(top).
    primes = [p for p in primes_through(isqrt(top)) if p % 8 in (1, 7) and z % p]
    ceiling = int(fmpz(top*top).root(3))
    local = {}
    for p in primes:
        polynomial = nmod_poly([norm(0), -72*z*z*t0, -648*z*z], p)
        roots = [int(r) for r, _ in polynomial.roots()]
        assert len(roots) == (1 if a % p == 0 else 2)
        power = p
        while power <= ceiling and roots:
            local[power] = roots
            if power*p > ceiling:
                break
            lifted = []
            for r in roots:
                slope = -72*z*z*(t0+18*r) % p
                if slope:
                    digit = -norm(r)//power*pow(slope, -1, p) % p
                    lifted.append(r+digit*power)
                elif norm(r) % (power*p) == 0:
                    lifted.extend(r+h*power for h in range(p))
            power *= p
            roots = lifted

    def visit(q, divisors, roots, first):
        yield q, divisors, roots
        for j in range(first, len(primes)):
            p = primes[j]
            if p*q > ceiling:
                break
            extended = list(divisors)
            power = p
            while q*power <= ceiling and power in local:
                extended.extend(d*power for d in divisors)
                inv = pow(q, -1, power)
                joined = [r+q*((s-r)*inv % power) for r in roots for s in local[power]]
                yield from visit(q*power, extended, joined, j+1)
                power *= p

    yield from visit(1, [1], [0], 0)


def rows(a, z, t0, period, stats):
    """Construct all sorted rows and the version grouped on the common range."""
    top = a*a-2*(z*t0)**2
    bottom = a*a-2*(z*(t0+18*(period-1)))**2
    assert bottom > 0 and top % 9 == 2
    plain, grouped = [], []
    for q, divisors, roots in root_products(a, z, t0, top):
        stats["CRT products"] += 1
        common = q*q < bottom
        if common:
            stats["common products"] += 1
            if len(divisors) % 3:
                grouped.extend((q, r, period, len(divisors) % 3) for r in roots)
            else:
                stats["common cancelled"] += 1
        for x in divisors:
            y = q//x
            if x > y or q*y > top:
                continue
            # xyz >= x*y^2 iff d <= sqrt((A^2-x*y^2)/2).
            last_d = isqrt((a*a-q*y)//2)
            last = (last_d//z-t0)//18
            cap = min(period, last+1)
            tie = last < period and a*a-2*(z*(t0+18*last))**2 == q*y
            assert not (tie and x == y)
            for r in roots:
                weight = 1 if x == y else 2
                row = (q, r, cap, weight)
                plain.append(row)
                if not common:
                    grouped.append(row)
                if tie and last % q == r:
                    # Split off the endpoint by shrinking this row and adding a unit tie.
                    assert weight == 2 and not common
                    plain[-1] = grouped[-1] = (q, r, cap-1, 1)
                    extra = (q, r, cap, 1)
                    plain.append(extra)
                    grouped.append(extra)
                    stats["upper ties"] += 1
    return plain, grouped


def answer(table, period, start, stride, length):
    return sum(w*interval_count(period, start, stride, length, q, r, 0, cap)
               for q, r, cap, w in table) % 3


def reverse(table, a, period, stats):
    """Expand only for the diagnostic comparison, including two deliberately bad methods."""
    counts = [0]*period
    uncapped = [0]*period
    simple = [0]*period
    for q, r, cap, weight in table:
        stats["empty rows"] += r >= cap
        for i in range(r, period, q):
            uncapped[i] += weight
            if i < cap:
                counts[i] += weight
                if gcd(q, a) == 1:
                    simple[i] += weight
    for key, other in (("no cutoff", uncapped), ("no singular", simple)):
        stats[key] += sum((x-y) % 3 != 0 for x, y in zip(counts, other))
    return counts


def control(k, z, t0, period, stats):
    a = 2*4**k-1
    before = process_time()
    plain, grouped = rows(a, z, t0, period, stats)
    setup = process_time()-before
    stats["plain"] += len(plain)
    stats["grouped"] += len(grouped)
    exact = reverse(plain, a, period, stats)
    for i in range(period):
        n = a*a-2*(z*(t0+18*i))**2
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        assert n % 9 == 2
        triples = actual_triples(factors)
        assert 3*exact[i] == len(triples)
        strict = 2*sum(x <= y <= w for x, y, w in triples)
        stats["all strict"] += (strict-exact[i]) % 3 != 0
        stats["labels"] += 1
    before = process_time()
    for start, stride in ((0, 1), (period-1, 3), (period//2, 5)):
        indices = [(start+j*stride) % period for j in range(period)]
        for length in (1, period//2, period):
            expected = sum(exact[i] for i in indices[:length])
            for table in (plain, grouped):
                total = answer(table, period, start, stride, length)
                assert total == expected % 3
                stats["ordinary"] += 1
                if length > 1:
                    half = length//2
                    signed = answer(table, period, start, stride, half)
                    signed -= answer(table, period, (start+half*stride) % period, stride, half)
                    assert signed % 3 == (2*sum(exact[i] for i in indices[:half])-expected) % 3
                    stats["signed"] += 1
    print("k, Z, t0, R, rows, grouped, setup and query CPU", k, z, t0, period,
          len(plain), len(grouped), round(setup, 6), round(process_time()-before, 6))
    for parity in (0, 1):
        def polynomial(j):
            return a*a-2*(z*(t0+18*(parity+2*j)))**2

        values = [polynomial(j) for j in range(period//2)]
        for level in (16, 64):
            sieve_control(values, polynomial, level, stats)
    for step in (7, 17, 23):
        base = sum((a*a-2*(z*(t0+18*i))**2) % step == 0 for i in range(step))
        for first in range(min(period-step, step)):
            values = [a*a-2*(z*(t0+18*i))**2 for i in range(first, period, step)]
            hits = sum(n % step == 0 for n in values)
            assert hits in (0, len(values)) and base in (1, 2)
            stats["step checks"] += 1
            stats["constant hits"] += hits > 0
            stats["wrong step count"] += abs(hits-Q(base*len(values), step)) > base
            if not hits:
                assert Q(step, step-1)**base <= Q(step, step-base)
                stats["constant misses"] += 1


def support():
    lo, hi = arb(2)**116, arb(2)**117
    theta = (hi-lo)/4-(hi/hi.log()+lo/lo.log())/160
    count = 2*int((theta/hi.log()).lower().floor().unique_fmpz())-(2*K_BITS+1)//116
    assert count > 2**108
    pairs = comb(count, 2)
    assert 4*117 < 4*K_BITS+1 and 2*117 < K_BITS+340_400
    for name, amount in (("primes", count), ("pairs", pairs)):
        print(name, "distinct q at least, years per bit pass", amount,
              amount/(8*320*10**9*365*86400))


def sieve_control(values, polynomial, level, stats):
    """Compute a separate local product, divisor distribution and exact Selberg weights."""
    primes = primes_through(level)
    roots = {p: sum(polynomial(j) % p == 0 for j in range(p)) for p in primes}
    weights = {p: Q(n, p) for p, n in roots.items() if n}
    avoid = prod(1-w for w in weights.values())
    # All squarefree products, including those above the truncation level.
    products = {1: (1, 1, Q(1))}
    for p, w in weights.items():
        products.update({d*p: (-mu, r*roots[p], mass*w/(1-w))
                         for d, (mu, r, mass) in products.items()})
    assert sum(mass for _, _, mass in products.values())*avoid == 1
    mean_log = sum(arb(d).log()*float(g*avoid) for d, (_, _, g) in products.items())
    expected_log = sum(arb(p).log()*float(w) for p, w in weights.items())
    assert abs(mean_log-expected_log) < arb("1e-12")
    actual = sum(all(n % p for p in primes) for n in values)
    error = sum(r for _, r, _ in products.values())
    assert abs(actual-len(values)*avoid) <= error
    support = {d: data for d, data in products.items() if d <= level}
    normalizer = sum(g for _, _, g in support.values())
    assert float(avoid*normalizer)+1e-12 >= float(1-expected_log/arb(level).log())
    ideal_sum = Q()
    for n in range(1, level+1, 2):
        coefficient = sum(1 if d % 8 in (1, 7) else -1
                          for d in range(1, n+1, 2) if n % d == 0)
        assert coefficient >= 0
        ideal_sum += Q(coefficient, n)
    deletion = Q(1)
    for p in primes[1:]:
        if p % 8 in (1, 7):
            deletion *= Q(p, p-1)**(2-roots[p])
        else:
            assert roots[p] == 0
            deletion *= Q(p*p, p*p-1)
    assert ideal_sum <= deletion*normalizer
    coefficients = {}
    for d, (mu, r, g) in support.items():
        prefix = sum(h for t, (_, _, h) in support.items() if t*d <= level and gcd(t, d) == 1)
        coefficients[d] = mu*g*prefix*d/(r*normalizer)
        assert abs(coefficients[d]) <= 1
    main = sum(u*v*products[lcm(d, e)][1]/lcm(d, e)
               for d, u in coefficients.items() for e, v in coefficients.items())
    assert main == 1/normalizer
    square = sum(sum(v for d, v in coefficients.items() if n % d == 0)**2 for n in values)
    assert square >= actual
    assert abs(square-len(values)*main) <= sum(r for _, r, _ in support.values())**2
    stats["endpoint omissions"] += square > len(values)*main
    stats["sieve comparisons"] += 1


def split_mass(bits):
    log2 = arb(2).log()
    s, t = 36*log2, bits*log2
    error = 12*arb("2.072")/(arb(B).sqrt()*25*log2)
    if bits > 36:
        error += (1/s-1/t+3/(2*s*s)+1/(2*t*t))/40
    estimate = (arb(bits)/25).log()
    return estimate-error, estimate+error


def ideal_bound(exception):
    """Upper bound the missing Euler factors by outward rounding and two short tails."""
    height = 2**20
    scale = 2**48
    small = arb(0)
    rounded = 0
    for p in primes_through(height)[1:]:
        split = p % 8 in (1, 7)
        if p < 64:
            small -= 2*(1-arb(1)/p).log() if split else (1-arb(1)/(p*p)).log()
        elif split:
            rounded += (2*scale+p-1)//p+(scale+p*(p-1)-1)//(p*(p-1))
        else:
            rounded += (scale+p*p-2)//(p*p-1)
    error = 12*arb("2.072")/(arb(height).sqrt()*arb(height).log())
    split_tail = ((arb(25)/20).log()+error)/(1-arb(1)/height)
    removed = (small+arb(rounded)/scale+split_tail+arb(2)/height
               +exception/(1-arb(1)/B)).exp()
    root = arb(2).sqrt()
    value = (1+root).log()/root
    harmonic = (value-arb(2)/height)*(36_000_000-20)*arb(2).log()/2
    upper = removed/harmonic+arb(2)**-256
    print("Ideal sum lower, factor charge, prime rate upper",
          harmonic.str(14), removed.str(14), upper.str(14))
    return upper


def size_limits():
    log2 = arb(2).log()
    # The squared Selberg endpoint numerator is below 2^(72,000,050).
    assert 1+36_000_000*log2 < 2**25
    endpoint = arb(2)**-256
    s, t = 36*log2, 18_000_000*log2
    mean = s*split_mass(36)[1]+t-s+(1/s+1/t+(t/s).log())/40
    mass = 1-mean/(2*t)
    assert mass > arb(".499999")
    exception = arb(EXCEPTION_MASS.numerator)/EXCEPTION_MASS.denominator
    upper = (exception-split_mass(18_000_000)[0]).exp()/mass+endpoint
    print("Truncated mass floor, prime fraction upper", mass.str(13), upper.str(13))
    sharper = ideal_bound(exception)
    assert sharper < upper
    for bits, order in ((80, 15), (10_000, 39), (1_000_000, 63)):
        assert (bits+1)*order+10 < 73_000_000-256
        total = split_mass(bits)[1]
        exact = (-total/(1-arb(2)/B)).exp()
        lower = exact-total**(order+1)/factorial(order+1)-endpoint
        if bits == 80:
            lower -= arb(2)**(68-bits)+endpoint
        assert upper/lower < arb(".2") and lower > 0
        # Prime divisors above this cutoff cost at most two deleted Euler factors each.
        tail = (arb(2)*(K_BITS+340_400-73_000_000)/bits/(arb(2)**bits-1)).exp()
        assert 10*sharper*tail/lower < arb(".5")
        print("Sieve bits, avoidance lower, Markov and ideal ceilings, ten attempts",
              bits, lower.str(13), (upper/lower).str(13), (sharper/lower).str(13),
              (10*sharper*tail/lower).str(13))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start_time = process_time()
    totals = Counter()
    for bits in (4, 5, 6):
        for scale in (1, 2):
            first = first_term(scale)
            if bits % 3:
                a = 2*4**bits-1
                first = max(t for t in range(1, 18, 2) if (a*a-2*(scale*t)**2) % 9 == 2)
            count = 1+((4**bits//2-1)//scale-first)//18
            control(bits, scale, first, 1 << (count.bit_length()-1), totals)
    control(4, 1, 1, 8, totals)
    assert all(totals[key] for key in ("all strict", "no cutoff", "no singular", "upper ties",
                                       "endpoint omissions", "constant hits", "constant misses",
                                       "wrong step count"))
    print("Controls", dict(totals))
    support()
    size_limits()
    print("CPU excluding imports", process_time()-start_time)


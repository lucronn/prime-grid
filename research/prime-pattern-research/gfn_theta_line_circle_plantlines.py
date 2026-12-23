"""Prime ceilings on affine segments of norm points in a fixed progression."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod

from gfn_aligned_supply import prime_flags
from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS


def norm(x, y):
    return x*x-2*y*y


def local():
    types = Counter()
    for p in (3, 5, 7, 17):
        for a, b, c, d in product(range(p), repeat=4):
            det = (a*d-b*c) % p
            step = norm(c, d) % p
            zeros = sum(norm(a+t*c, b+t*d) % p == 0 for t in range(p))
            if zeros == p:
                assert not step and not det
                types["fixed"] += 1
                continue
            common = int(not det and (c, d) != (0, 0))
            if character(p) == -1:
                assert zeros == common
                types["inert"] += 1
                continue
            if (c, d) == (0, 0):
                assert zeros == 0
                types["constant"] += 1
            elif not step:
                assert zeros == 1 and det
                types["slope"] += 1
            elif not det:
                assert zeros == common == 1
                types["coincident"] += 1
            else:
                assert zeros == 2
                types["regular"] += 1
            assert 2-zeros+common <= int(not step)+2*int(not det)
    assert len(types) == 6
    print("Local cases", dict(types))


def forced_step():
    cases = exceptions = 0
    for p, power, forced in ((2, 16, 2), (2, 32, 4), (2, 128, 8),
                             (3, 9, 3), (5, 25, 5), (7, 49, 7)):
        for a, b in ((1, 0), (3, 1), (5, 2)):
            value = norm(a, b)
            if value % p == 0:
                continue
            for c, d in product(range(power), repeat=2):
                if (norm(a+c, b+d)-value) % power:
                    continue
                if (norm(a+2*c, b+2*d)-value) % power:
                    exceptions += bool(c % forced or d % forced)
                    continue
                assert c % forced == d % forced == 0
                cases += 1
    assert exceptions > 0
    print("Three-term step constraints and two-term failures", cases, exceptions)


def sieve_denominator(cutoff, roots):
    total = F(0)
    for d in range(1, cutoff+1):
        factors = [p for p in roots if d % p == 0]
        if prod(factors) == d:
            total += prod(F(roots[p], p-roots[p]) for p in factors)
    return total


def segment_controls():
    small = [p for p, ok in enumerate(prime_flags(100_000)) if ok]
    cases = levels = hits = removed = duplicate = empty = 0
    for modulus, target, length in ((48, 41, 113), (480, 401, 41)):
        starts = [(x, y) for y in range(1, 21) for x in range(1, modulus+1)
                  if (norm(x, y)-target) % modulus == 0]
        for x0, y0 in starts[::max(1, len(starts)//4)][:4]:
            for dx, dy in ((1, 0), (0, 1), (1, 1), (-1, 1)):
                a, b = x0+4*modulus*length, y0
                c, d = dx*modulus, dy*modulus
                points = [(a+c*t, b+d*t) for t in range(length)]
                assert all(0 < 2*y < x < 100_000 for x, y in points)
                values = [norm(x, y) for x, y in points]
                assert all(n % modulus == target for n in values)
                labels = [all(n % p for p in small if p*p <= n) for n in values]
                common = {t for t, (x, y) in enumerate(points) if gcd(x, y) > 1}
                assert all(not labels[t] for t in common)
                det = abs(a*d-b*c)
                assert det
                content_primes = {p for p in small if det % p == 0 and (c % p or d % p)}
                repeated = set()
                strikes = 0
                for p in content_primes:
                    r = (-a*pow(c, -1, p) if c % p else -b*pow(d, -1, p)) % p
                    block = range(r, length, p)
                    strikes += len(block)
                    repeated.update(block)
                if gcd(gcd(a, b), gcd(c, d)) == 1:
                    assert repeated == common
                    duplicate += strikes-len(common)
                else:
                    assert len(common) == length
                    empty += 1
                for cutoff in (11, 23, 41):
                    roots = {}
                    for p in primes_through(cutoff):
                        if character(p) != 1 or modulus % p == 0:
                            continue
                        count = sum(norm(a+c*t, b+d*t) % p == 0 for t in range(p))
                        if count in (1, 2):
                            roots[p] = count
                    kept = sum(all(n % p for p in roots) for n in values)
                    denominator = sieve_denominator(cutoff, roots)
                    assert sum(labels) <= kept
                    assert kept*denominator <= length-1+cutoff*cutoff
                levels += length
                hits += sum(labels)
                removed += len(common)
                cases += 1
    assert hits and removed and duplicate
    print("Lines, points, prime incidences, common, repeated marks, empty",
          cases, levels, hits, removed, duplicate, empty)


def exceptional_segments():
    # A radial row inside the narrow band, with norm 41 modulo 48 at every point.
    scales = [1+48*(2**38+t) for t in range(32)]
    assert (scales[-1]**2-scales[0]**2)*2**26 < scales[0]**2
    for k in scales:
        assert norm(7*k, 2*k) % 48 == 41
        assert gcd(7*k, 2*k) == k > 1
    # A fixed split divisor can occur even with no fixed common coordinate divisor.
    fixed = [(7+48*7*t, 14) for t in range(1, 33)]
    assert all(norm(x, y) % 7 == 0 for x, y in fixed)
    assert all(gcd(x, y) == 7 for x, y in fixed)
    branch = [(55+48*3*t, 2+48*t) for t in range(1, 33)]
    assert all(norm(x, y) % 7 == 0 for x, y in branch)
    assert any(gcd(x, y) == 1 for x, y in branch)


def harmonic():
    # Partial summation remainder for the log-weighted character sum.
    gamma_low = sum(D(1)/k for k in range(1, 65))-D(65).ln()
    derivative = -sum(character(k)*D(k).ln()/k for k in range(1, 128, 2))
    derivative -= 2*D(128).ln()/128
    assert gamma_low > D(".56") and derivative > D(".31")
    assert D(".56")*D(".623")+D(".31")-D(".001") > D("1.5")*D(".624")*D(2).ln()
    assert 12*(1+188*D(2).ln())/2**94 < D(".001")
    exact = F(0)
    for n in range(1, 513):
        ideals = sum(character(d) for d in range(1, n+1) if n % d == 0)
        exact += F(ideals, n)
        if n & (n-1) == 0:
            by_sum = sum(sum(F(character(d), d) for d in range(1, n//m+1))/m
                         for m in range(1, n+1))
            assert by_sum == exact
    print("Gamma and derivative lower bounds", round(gamma_low, 10), round(derivative, 10))


def budgets():
    y, upper = 2**25, 235_000_000
    log2 = D(2).ln()
    bits = 3*332_192_837-4*104_402_917
    assert bits == 578_966_843
    theta = upper-y-D(".0004")*(upper+y)
    assert 2*theta > bits*log2
    h = (D(upper).ln()/D(y).ln()).ln()
    error = D(".0004")*(h+2/D(y).ln())+1/D(y-1)
    assert (-2*(h+error)).exp() > D(".808")
    assert 332_192_837 < 25*2**24
    assert F(332_192_837, 25*y) < F(2, 5)
    assert F(2, 5)**10/factorial(10)+F(2**216, 2**384) < F(6, 10**10)
    assert D(".999986")*(1-1/D(y))*(1-D("1e-9")) > D(".99998")
    attempt = 2*TARIFF*(2*BITS-112_000_000)
    assert 75*DAY+3*attempt < YEAR < 75*DAY+4*attempt
    for exponent in (384, 450, 2048, 100_000, 1_000_000, 5_600_000):
        z = (exponent-8)//2
        inverse = D(".0224")*D(".808")*D(".99998")*(z+D("1.5"))/(1+D(1)/256)
        p = 1/inverse
        two = 1-(1-p)**2
        assert two < D(".5")
        if exponent >= 450:
            assert 2*p < D(".499")
        n = int((-log2/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
        assert (1-p)**n < D(".5") < (1-p)**(n-1)
        years = (75*DAY+(n+1)*attempt)/YEAR
        print("Length bits, inverse, two-draw upper, trials, T4-years", exponent,
              round(inverse, 10), round(two, 12), n, round(years, 6))


def screened():
    y = 2**25
    log2 = D(2).ln()
    error = D("24.864")/(D(y).sqrt()*25*log2)
    error += D(".002336")*(1/(43*log2)+D("1.5")/(43*log2)**2)
    tail = error+D(1)/128+4/D(y-2)
    assert tail < D(".0082")
    assert (D(520)/25).ln()+tail+D(".4") < D("3.45")
    gap = D("3.45")**16/factorial(16)+D(2)**-120
    assert (-tail).exp()-gap*520/(25*D(".6")) > D(".991")
    for bits in range(25, 513):
        h = 16*(bits+8)
        assert 15*(bits+2) < h-120
        price = D(".0224")*D(".808")*D(".99998")*(h//2-4+D("1.5"))/(1+D(1)/256)
        minimum = price*D(".991")*25/(bits+8)
        two = 1-(1-1/minimum)**2
        assert minimum > D("3.53") and two < D(".5")
        # An additional b+10 bits in z allow the union bound for dependent proposals.
        coupled = minimum*(9*(bits+8)-D(".5"))/(8*(bits+8)-D("2.5"))
        assert 2/coupled < D(".499")
        if bits in (25, 64, 80, 128, 512):
            print("Menu exponent, length bits, inverse, two draws", bits, h,
                  round(minimum, 10), round(two, 12))

    checks = overlaps = 0
    for x, y0, c, d, length in ((2023, 2, 48, 48, 31), (313, 14, 48, 0, 67),
                                 (48007, 2, 0, 480, 49)):
        points = [(x+c*t, y0+d*t) for t in range(length)]
        assert all(0 < 2*b < a for a, b in points)
        candidates = (7, 11, 13, 17, 19, 23, 29)
        roots = {}
        content = {}
        for p in candidates:
            roots[p] = {t for t in range(p) if norm(x+c*t, y0+d*t) % p == 0}
            content[p] = {t for t in range(p) if (x+c*t) % p == (y0+d*t) % p == 0}
            assert content[p] <= roots[p] and len(roots[p]) <= 2
            overlaps += len(content[p])
        for size in range(len(candidates)+1):
            for menu in combinations(candidates, size):
                banned = {p: roots[p] if p in menu else content[p] for p in candidates}
                survived = {t for t, (a, b) in enumerate(points)
                            if all(gcd(a, b) % p for p in candidates)
                            and all(norm(a, b) % p for p in menu)}
                exact = {t for t in range(length) if all(t % p not in banned[p] for p in candidates)}
                assert exact == survived
                lower = prod(F(p-len(content[p]), p) for p in candidates)
                lower *= prod(F(p-2, p) for p in menu if character(p) == 1)
                assert lower <= prod(F(p-len(banned[p]), p) for p in candidates)
                checks += 1
    assert overlaps
    print("Mixed screen subsets and coincident residues", checks, overlaps)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        harmonic()
        budgets()
        screened()
    local()
    forced_step()
    exceptional_segments()
    segment_controls()

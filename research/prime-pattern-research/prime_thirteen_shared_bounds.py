"""Interval proofs, exact interpolation controls and campaign thresholds."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, lcm, prod
from random import Random

from flint import arb, ctx

from prime_thirteen_shared_power import COUNT, EXPONENT, HEAD, LAST, SITES
from prime_thirteen_hull_lift import BOUND, DIGITS
from prime_thirteen_magic_wheel import block_product, enclose, prime_blocks

H = 332_192_750  # floor(log2(F))
TARGET = ".5000893166957486"
YEARS = "91887.629500"


def exact_floor(x):
    return int(x.floor().unique_fmpz())


def prefix_bounds():
    # The rounded head was independently obtained with MPFR and Arb.
    f = arb(HEAD, 1)*arb(10)**(DIGITS-70)
    assert arb(2)**H < f < arb(2)**(H+1)
    assert arb(2)**(H+56) < SITES[0]*f < LAST*f < SITES[-1]*f < arb(2)**(H+60)
    assert arb(10)**(DIGITS-1) < SITES[0]*f and SITES[-1]*f+1 < arb(10)**DIGITS
    assert LAST < 2**57 and SITES[-1] < 2**59 and SITES[0] > 2**56
    assert SITES[0] % 6 == 5 and 6*(COUNT-1) < BOUND
    assert all(u % 3 == 2 for u in SITES)
    assert EXPONENT > H+1-EXPONENT+59
    log_three = arb(3).log()/arb(2).log()
    results = {}
    for t in range(1, 51):
        prefix = exact_floor(f / arb(2)**(H+1-t))
        bits = 1 + exact_floor(log_three*prefix)
        degree = exact_floor(arb(3).log()*prefix / f.log())
        assert degree*(H+1) < bits-1 or degree == 0
        assert bits < (degree+1)*H
        results[t] = (prefix, bits, degree)
        if t in (27, 28, 31, 34, 39, 40, 44, 49, 50):
            print("Prefix, exponent, bits, degree", t, *results[t])
    return results


def capacities(results):
    # Same-board pairs have at most 25 horizontal differences per
    # ordered pair of rows (count both boards via reversal symmetry).
    # Cross-board pairs have at most 61. Pairwise gcds in one bin
    # are coprime, with product dividing the fixed difference.
    loss = 59*182**2*(25+61)
    assert loss == 168_071_176
    for g, delta, limit, width in ((4732, loss, 39, 39), (COUNT, 0, 49, 49)):
        lower = g*(H+56)-delta
        for t in range(1, limit+2):
            _, bits, degree = results[t]
            # Test ruling out a proposed degree one below the expansion.
            meets = bits+1 + degree*(H+1) < lower
            assert meets == (t <= limit)
        # With a degree cap d, substituted numerator and denominator
        # have bit height < (d+1) log2(F). Check the first permitted d.
        minimum = (lower-2)//(3*(H+1))
        assert 2**width >= minimum*(H+1)
        assert 3*minimum*(H+1)+2 <= lower
        assert 3*(minimum+1)*(H+1)+2 > lower
        print("Group, lcm log floor, prefix cap, sustained degree floor",
              g, lower, results[limit][2], minimum)
        # With a 39% cap one extra transition forces a wrap even from
        # minimum height. No exact edge is possible after that wrap.
        cap = Fraction(39*lower, 100)
        assert 2**(width+1) > cap
        assert 2*(lower-2-2*cap)-2 > cap


def interpolation_limits(results):
    for t, h, bits_u, error_bits in ((34, 128, 59, 278_000_000),
                                      (44, 8192, 57, 305_000_000)):
        _, bits, d = results[t]
        k = d+h+1
        # Factor X V(-1/F) - U(-1/F) after multiplying by (-F)^s.
        # s is the valuation of V at zero. Its leading coefficient is
        # at most 32 bits and the remaining coefficients at most 64.
        assert 2*(H+60)+1+(d-2)*(H+1) < bits-4
        lower = bits-1 + h*H - 2 - k*(H+bits_u+1)
        upper = bits + h*(H+1) + 34 - k*(H+56)
        error = k.bit_length() + bits_u*d + error_bits - (H+56)
        if t == 34:
            denominator = comb(k, 2)*bits_u
            exceptions = k-1
            population = len(SITES)
        else:
            assert 1_000_000 < 2**20 and 6 < 2**3
            denominator = 20*999_999 + 3*(k-1)
            exceptions = 5*(k-1)
            population = COUNT
        assert error < lower - 1
        assert upper + 1 + denominator < 0
        assert upper + 1 + denominator + 2_700_000 < 0
        print("Bound", t, "k, main log bounds, error, denominator bits",
              k, lower, upper, error, denominator)
        print("Large errors, bit width, aggregate GB",
              population-exceptions, error_bits, (population-exceptions)*error_bits/8e9)


def evaluate(coefficients, x):
    total = 0
    for c in reversed(coefficients):
        total = total*x+c
    return total


def interpolation_checks():
    random = Random(202612244732)
    tests = wrong = 0
    for f in (2, 7, 19, (1 << 255)*384261327324253070792183691221959345):
        for d, h in product(range(1, 7), range(5)):
            for s in range(min(d, h)+1):
                k = d+h+1
                u0 = random.randrange(2, 15)
                js = sorted(random.sample(range(15), k))
                sites = [u0+6*j for j in js]
                if f.bit_length() > 100:
                    sites = random.sample(SITES, k)
                x = 3**(d*max(1, f.bit_length()//2))
                ucoeff = [random.randrange(-30, 31) for _ in range(h+1)]
                vcoeff = [0]*s+[random.choice([-3, -1, 1, 3])]
                vcoeff += [random.randrange(-3, 4) for _ in range(h-s)]
                z = Fraction(-1, f)
                moduli = [1+u*f for u in sites]
                main = ((-f)**(h+s)*(x*evaluate(vcoeff, z)-evaluate(ucoeff, z))
                        / prod(moduli))
                weights = []
                quotients = []
                errors = []
                for u, n in zip(sites, moduli, strict=True):
                    diffs = prod(u-v for v in sites if v != u)
                    if f.bit_length() <= 100:
                        assert (6**(k-1)*factorial(14)) % diffs == 0
                    weights.append(Fraction(u**(d-s), diffs))
                    target = x*evaluate(vcoeff, u) - evaluate(ucoeff, u)
                    q, r = divmod(target+n//2, n)
                    quotients.append(q)
                    errors.append(Fraction(r-n//2, n))
                grouped = sum(w*q for w, q in zip(weights, quotients, strict=True))
                correction = sum(w*r for w, r in zip(weights, errors, strict=True))
                assert grouped == main-correction
                common = lcm(*(w.denominator for w in weights))
                vandermonde = prod(abs(u-v) for i, u in enumerate(sites) for v in sites[:i])
                assert vandermonde % common == 0 and common % grouped.denominator == 0
                # Allow a rational polynomial U with a common denominator.
                scale = 17
                rational_main = ((-f)**(h+s)*(x*evaluate(vcoeff, z)-evaluate(ucoeff, z)/scale)
                                 / prod(moduli))
                rational_sum = rational_error = 0
                for u, n, weight in zip(sites, moduli, weights, strict=True):
                    target = scale*x*evaluate(vcoeff, u) - evaluate(ucoeff, u)
                    q, r = divmod(target+n//2, n)
                    rational_sum += weight*q/scale
                    rational_error += weight*Fraction(r-n//2, scale*n)
                assert rational_sum == rational_main-rational_error
                assert (scale*common) % rational_sum.denominator == 0
                wrong += sum(quotients)+sum(errors) != main
                tests += 1
    print("Weighted checks and failures without weights", tests, wrong)
    assert tests == wrong == 320


def ratio_checks():
    # Exhaust all candidate ratios of degree one less, for true
    # degrees 1 and 2. Include negative coefficients and nonunits.
    total = admissible = 0
    for f in range(2, 6):
        sites = [1+f*i for i in range(1, 9)]
        moduli = [1+f*u for u in sites]
        joint = lcm(*moduli)
        for degree in (1, 2):
            rows = list(product(range(1-f, f), repeat=degree))
            for x in range(f**degree, f**(degree+1)):
                assert (x+1)*f**degree < joint
                for a, b in product(rows, repeat=2):
                    total += 1
                    if any(gcd(evaluate(b, u), n) != 1 for u, n in zip(sites, moduli, strict=True)):
                        continue
                    admissible += 1
                    assert any((evaluate(a, u)-x*evaluate(b, u)) % n
                               for u, n in zip(sites, moduli, strict=True))
    print("Short ratio trials and invertible trials", total, admissible)

    # Check exact growth and nonzero determinants with signed reduced ratios.
    edges = wraps = 0
    for a, b in product(range(-16, 17), range(1, 17)):
        if gcd(a, b) != 1 or not a or abs(a) == b or 3*abs(a) == b:
            continue
        x = Fraction(a, b)
        for width in range(1, 5):
            for suffix in range(1 << width):
                y = x**(1 << width)*3**suffix
                assert max(abs(y.numerator), y.denominator) >= 2**(1 << width)
                edges += 1
        for bit in (0, 1):
            if b % 13 == 0:
                continue
            z = a*a*3**bit*pow(b, -2, 13) % 13
            delta = a*a*3**bit-z*b*b
            assert delta % 13 == 0
            wraps += delta != 0
    print("Exact ratios and wraps", edges, wraps)


def cost():
    survival = arb(1)
    count = 0
    for block in prime_blocks():
        if block[0] > BOUND:
            break
        primes = [p for p in block if p <= BOUND]
        count += len(primes)
        survival *= enclose(block_product([p-1 for p in primes]))/enclose(block_product(primes))
    assert count == 5_761_455
    print("Mertens product", survival.str(24))
    p = 1/(survival*DIGITS*arb(10).log())
    print("Yield, grid success, list success", p.str(14),
          (1-(1-p)**len(SITES)).str(14), (1-(1-p)**COUNT).str(14))
    # The multiplier k is smaller than sqrt(N). Bound the most
    # extra distinct primes even after replacing the wheel.
    assert BOUND**100 > 2**2657
    assert H-EXPONENT+2657*8230 > 166_100_000
    assert arb(DIGITS)*arb(10).log()/arb(2).log() < 332_200_000
    boost = (arb(823_000)/(BOUND-1)).exp()
    print("Extra wheel gain under", boost.str(14))
    for scale in (arb(1), arb(".99"), boost):
        for target in (arb(".5"), arb(TARGET)):
            probability = p*scale
            quota = 1+exact_floor((1-target).log()/(1-probability).log())
            assert 1-(1-probability)**(quota-1) < target < 1-(1-probability)**quota
            allowed = arb(YEARS)*31557600/(quota+1)
            print("Scale, target, attempts, allowed days, ms/step, direct years at 6.6899224 ms",
                  float(scale), float(target), quota, float(allowed/86400),
                  float(allowed*1000/H), (quota+1)*H*.0066899224/31557600)


if __name__ == "__main__":
    with ctx.workprec(256):
        bounds = prefix_bounds()
        capacities(bounds)
        interpolation_limits(bounds)
        interpolation_checks()
        ratio_checks()
        cost()

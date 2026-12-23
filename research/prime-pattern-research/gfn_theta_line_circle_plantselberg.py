"""Weighted Selberg ceiling and exact fragmented-selector checks on norm lines."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from math import factorial, gcd, isqrt, lcm, prod

from gfn_aligned_supply import prime_flags
from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS


Y = 2**25


def wheel():
    atoms = [2]
    for p in primes_through(64)[1:]:
        atoms.extend((p, p) if character(p) == 1 else (p*p,))
    v = prod(F(q-1, q) for q in atoms)
    c = prod(1+F(isqrt(2**80//q)+1, 2**40) for q in atoms)
    assert v < F(".213") and c < 41
    log_y = 25*F(".69314")
    assert 1/(F("1.781")*log_y*(1-1/(2*log_y**2))) < F(".0325")
    v_lower = F(".0224")*F(".999986")/(F(".69315")*F(".624"))
    assert F(".213")/v_lower < sum(F("1.42")**j/factorial(j) for j in range(9))
    assert 5792**2 < Y and 11586**2 > 4*Y
    bulk = F(".0325")+F(".624")*F(".213")*F("1.42")**7/factorial(7)
    remainder = 5*41*sum(F(11586**j, factorial(j)) for j in range(7))
    total = bulk/(1-F(6, Y-2))+remainder/2**94/(1-F(13, 5792))
    assert total < F(".033")
    print("Small wheel, error product, coefficient bound", float(v), float(c), float(total))


def ceiling(h, b=None):
    z = (h+3)//2
    assert z >= 188 and 2*z-h <= 3
    base = F(".0224")*F(".808")*F(".99998")*(z+F(3, 2))
    if b is None:
        assert F(".4")**10/factorial(10)+F(1, 2**150) < F(6, 10**10) and h >= 366
        survival = 1
    else:
        assert h-15*(b+2) >= 112
        survival = F(".991")*25/(b+8)
    return (1+F(".033")**2*8/base)/(base*survival)


def prices():
    assert F(".999986")*(1-F(1, Y))*(1-F(1, 10**9)) > F(".99998")
    assert F("3.45")**16/factorial(16)+F(1, 2**112) < F(".000020")
    assert 1-F(".0082")-F(".000020")*520/15 > F(".991")
    for b in range(25, 513):
        p = ceiling(16*(b+8)-11, b)
        assert (1-p)**2 > F(1, 2)
    assert (1-ceiling(373))**2 > F(1, 2)
    price = 2*TARIFF*(2*BITS-112_000_000)
    assert 75*DAY+3*price < YEAR < 75*DAY+4*price
    assert 332_192_808-27-166_096_420-160_403_000 > 5_600_000
    for h, b in ((373, None), (1397, 80), (2_799_994, None),
                 (2_799_994, 80), (1_799_996, 80)):
        bound = ceiling(h, b)
        p = D(bound.numerator)/bound.denominator
        trials = int((-D(2).ln()/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
        assert (1-p)**(trials-1) > D(".5") > (1-p)**trials
        years = (75*DAY+(trials+1)*price)/YEAR
        print("h, b, inverse bound, two draws, trials, years", h, b,
              round(1/p, 9), round(1-(1-p)**2, 12), trials, round(years, 6))
    for accept in (F(1, 4), F(".991")*25/(4*88)):
        cap = 1+128*F(".69315")//accept
        assert cap*17_563 < 2**25
        print("Inverse sampler acceptance floor and per-test raw cap", float(accept), cap)


def rotation(length, bits, offset):
    scale = 2**bits
    kept = [j for j in range(length)
            if (isqrt(2*(scale*j)**2)+offset) % scale == 0]
    assert all(b-a > 1 for a, b in zip(kept, kept[1:]))
    return kept


def rotation_check():
    checks = 0
    for length in (97, 257, 509):
        for bits, offset in ((2, 0), (3, 2), (4, 11)):
            kept = rotation(length, bits, offset)
            assert kept
            for q in range(1, length+2):
                counts = Counter(j % q for j in kept)
                upper = max(counts.values())
                lower = min(counts.values()) if len(counts) == q else 0
                error = max(q*upper-len(kept), len(kept)-q*lower)
                assert error**2 <= (16*2**bits*q*len(kept))**2//length
                checks += q
    print("Rotation classes", checks)
    length = 2**16
    kept = rotation(length, 2, 3)
    maximum = F(0)
    for q in range(1, 257):
        counts = Counter(j % q for j in kept)
        low = min(counts.values()) if len(counts) == q else 0
        maximum = max(maximum, F(max(counts.values()), len(kept))-F(1, q),
                      F(1, q)-F(low, len(kept)))
    # For q > 256 a class has at most 256 positions in the whole segment.
    tail = max(F(256, len(kept)), F(1, 257))
    assert max(maximum, tail) < F(1, 4)
    print("Long rotation hits, low-modulus error, large-modulus cap",
          len(kept), float(maximum), float(tail))


def inverse_check():
    cases = lost = attempts = hits = 0
    for length in (97, 257, 509, 65_536):
        a, v = 1, 1
        while v < length:
            a, v = a+2*v, a+v
        sign = a*a-2*v*v
        assert abs(sign) == 1 and length <= v < 3*length
        inverse = sign*a % v
        assert inverse*a % v == 1
        for bits in range(2, 6):
            scale = 2**bits
            offsets = range(scale) if length < 65_536 else [3]
            for offset in offsets:
                low = -(v*offset//scale)
                high = v*(1-offset)//scale
                direct = set(rotation(length, bits, offset))
                yielded = set()
                for r in range(low-1, high+2):
                    j = r*inverse % v
                    if j >= length:
                        continue
                    # Check the rotation by an integer comparison at the predicted arc.
                    period = (j*a-r)//v
                    left = scale*period-offset
                    square = 2*(scale*j)**2
                    if left >= 0 and left**2 <= square < (left+1)**2:
                        assert j not in yielded
                        yielded.add(j)
                        lost += r < low or r > high
                assert yielded == direct and (high-low+3)*scale <= v+3*scale
                if length >= (32*scale)**2:
                    assert 4*len(yielded) > high-low+3
                attempts += high-low+3
                hits += len(yielded)
                cases += 1
    assert lost
    print("Inverse grids, attempts, records, missed without padding", cases, attempts, hits, lost)


def small_ideals():
    # Coefficients from ideal-prime geometric series versus the divisor identity.
    cap = 256
    for wheel_bound in (5, 7, 64):
        counts = [1]+[0]*(cap-1)
        for p in primes_through(cap):
            if p <= wheel_bound:
                continue
            for q in ((p, p) if character(p) == 1 else (p*p,)):
                for k in range(1, cap//q+1):
                    counts[k*q-1] += counts[k-1]
        wheel_product = prod(primes_through(wheel_bound))
        for n, count in enumerate(counts, 1):
            numerator = sum(character(d) for d in range(1, n+1) if n % d == 0)
            assert count == (numerator if gcd(n, wheel_product) == 1 else 0)
    print("Ideal coefficients", 3*cap)


def selberg(cutoff, step):
    active = [p for p in primes_through(cutoff) if character(p) == 1 and step % p]
    signs = {1: 1}
    rho = {1: 1}
    mass = {1: F(1)}
    for p in active:
        for d in list(signs):
            if d*p <= cutoff:
                signs[d*p] = -signs[d]
                rho[d*p] = 2*rho[d]
                mass[d*p] = mass[d]*F(2, p-2)
    g = sum(mass.values())
    weights = {}
    for d in signs:
        tail = sum(mass[m] for m in signs if m % d == 0)
        weights[d] = signs[d]*d*tail/(rho[d]*g)
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    norm = sum(abs(w)*rho[d] for d, w in weights.items())
    proposal = sum(mass[m]*prod(p+1 for p in active if m % p == 0) for m in mass)
    assert norm*g == proposal
    expanded = Counter()
    for d, left in weights.items():
        for e, right in weights.items():
            expanded[lcm(d, e)] += left*right
    roots = {q: 2**sum(q % p == 0 for p in active) for q in expanded}
    assert sum(value*roots[q]/q for q, value in expanded.items()) == 1/g
    assert sum(abs(value)*roots[q] for q, value in expanded.items()) <= norm**2
    return g, norm, weights, expanded, roots


def line(shift, bound, start, length, cutoff):
    step = 6*2**shift*prod(primes_through(bound)[2:])
    first = next(x for x in range(1, step) if x % 3 == 1
                 and x % (step//(6*2**shift)) == 3
                 and x % (2**(shift+1)) == 3+2**(shift-1))
    xs = [first+step*(start+j) for j in range(length)]
    values = [x*x-8 for x in xs]
    assert min(values) > cutoff and len(set(n % step for n in values)) == 1
    primes = [p for p, flag in enumerate(prime_flags(max(xs))) if flag]
    labels = {j for j, n in enumerate(values) if all(n % p for p in primes if p*p <= n)}
    g, norm, weights, expanded, roots = selberg(cutoff, step)
    scores = [sum(w for d, w in weights.items() if n % d == 0)**2 for n in values]
    screen = [p for p in (7, 17, 23, 31, 41) if step % p]
    passed = {j for j, n in enumerate(values) if all(n % p for p in screen)}
    assert labels <= passed
    missed = 0
    results = []
    for kept in (list(range(length)), rotation(length, 2, 0), rotation(length, 3, 2)):
        total = len(kept)
        actual = sum(scores[j] for j in kept)/total
        hits = Counter()
        discrepancy = F(0)
        for q in expanded:
            counts = Counter(j % q for j in kept)
            low = min(counts.values()) if len(counts) == q else 0
            error = max(F(max(counts.values()), total)-F(1, q), F(1, q)-F(low, total))
            discrepancy = max(discrepancy, error)
            hits[q] = F(sum(values[j] % q == 0 for j in kept), total)
            gap = abs(hits[q]-F(roots[q], q))
            assert gap <= roots[q]*error
            missed += gap > error
        assert actual == sum(hits[q]*w for q, w in expanded.items())
        assert F(len(labels.intersection(kept)), total) <= actual
        assert abs(actual-1/g) <= norm**2*discrepancy
        results.append((total, len(passed.intersection(kept)), len(labels.intersection(kept))))
    assert missed > 0
    print("Step, x range, denominators, expanded moduli, one-class misses, kept/pass/prime",
          step, (xs[0], xs[-1]), len(weights), len(expanded), missed, results)
    return xs[0], xs[-1]


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        wheel()
        prices()
    rotation_check()
    inverse_check()
    small_ideals()
    _, last = line(3, 5, 3, 117, 130)
    first, _ = line(4, 7, 12, 47, 209)
    assert first > last

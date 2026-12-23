"""Finite classwise upper sieve for the screened, sparse quartic line."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil, comb, exp, factorial, gcd, log, log1p, prod
from time import process_time

from flint import arb, ctx

from cycle_bit import SQUARE_SECONDS
from quadratic_line_isolation import WHEEL_MASS, WHEEL_ROOTS
from quadratic_line_rank import ball
from quadratic_line_start import K_BITS
from quadratic_line_supply import errors
from quadratic_line_visible import prefix
from quadratic_line_window import GCD_MASS, GCD_CLASSES, WINDOW
from structure import primes_through

LENGTH = 2**216
SMALL_SPLIT = (17, 31, 47)
LEVELS = (100, 104, 105)


def selberg_control():
    roots = {3: 1, 5: 2, 7: 1, 11: 4, 13: 2}
    cases = positions = negative = 0
    for period in (1, 3, 5*11, 3*7*13):
        active = [p for p in roots if period % p]
        universe = prod(active)
        subsets = [s for j in range(len(active)+1) for s in combinations(active, j)]
        moduli = [prod(s) for s in subsets]
        nu = {prod(s): prod(roots[p] for p in s) for s in subsets}
        g = {prod(s): prod(Q(roots[p], p-roots[p]) for p in s) for s in subsets}
        signs = {prod(s): (-1)**len(s) for s in subsets}
        hits = [prod(p for p in active if i % p < roots[p]) for i in range(universe)]
        for level in (5, 15, 35, 100):
            support = [d for d in moduli if d <= level]
            total = sum(g[d] for d in support)
            weights = {}
            for d in support:
                rest = sum(g[t] for t in support if d*t <= level and gcd(t, d) == 1)
                weights[d] = signs[d]*g[d]*d*rest/(nu[d]*total)
            assert weights[1] == 1 and all(abs(w) <= 1 for w in weights.values())
            majorant = {n: sum(w for d, w in weights.items() if n % d == 0)**2
                        for n in moduli}
            assert all(majorant[n] >= (n == 1) for n in moduli)
            assert sum(majorant[n] for n in hits) == universe/total
            endpoint = sum(nu[d] for d in support)**2
            for block in (hits[:1], hits[-1:], hits[:universe//3], hits[1:]):
                expected = len(block)/total
                assert abs(sum(majorant[t] for t in block)-expected) <= endpoint
                negative += block.count(1) > expected
            positions += universe
            cases += 1
    assert negative
    print("Weight cases, pointwise slots, failures ignoring endpoints", cases, positions, negative)


def ideal_control():
    limit = 4096
    split = [p for p in primes_through(limit) if p % 16 in (1, 15)]
    ideal = [0]*(limit+1)
    ideal[1] = 1
    # Four geometric series per fully split prime.
    for p in split:
        for _ in range(4):
            for i in range(1, limit//p+1):
                ideal[i*p] += ideal[i]
    harmonic = [Q()]
    for n in range(1, limit+1):
        harmonic.append(harmonic[-1]+Q(ideal[n], n))
    weights = {1: Q(1)}
    for p in split:
        weights.update({p*d: w*Q(4, p-4) for d, w in weights.items() if p*d <= limit})
    total = Q()
    for n in range(1, limit+1):
        total += weights.get(n, 0)
        bound = harmonic[n]+sum(gain(p)*harmonic[n//p] for p in SMALL_SPLIT)
        assert total >= bound
    print("Split compression checks and squarefree supports", limit, len(weights))


def character_bounds():
    # Values on 1,3,...,15 for chi(3)=i and its square.
    chars = ((1, 0, 0, -1, -1, 0, 0, 1),
             (0, 1, -1, 0, 0, -1, 1, 0),
             (1, -1, -1, 1, 1, -1, -1, 1))
    end = 4096
    values = [arb(0) for _ in chars]
    slopes = [arb(0) for _ in chars]
    for index, n in enumerate(range(1, end, 2)):
        log_n = arb(n).log()
        for j, pattern in enumerate(chars):
            term = arb(pattern[index % 8])/n
            values[j] += term
            slopes[j] -= log_n*term
    a, b, u = [v+arb(0, 1/end) for v in values]
    da, db, du = [v+arb(0, arb(end).log()/end) for v in slopes]
    c = u*(a*a+b*b)/2
    offset = arb.const_euler()+arb(2).log()+du/u+2*(a*da+b*db)/(a*a+b*b)
    assert c > arb("0.2155") and c < arb("0.2162") and offset > arb("2.60")
    print("Residue lower and upper, constant lower", float(c.lower()), float(c.upper()),
          float(offset.lower()))
    h = 2**26
    height = arb(2**105).log()
    long_part = 9*(1+arb(2**105//h).log()/2)**3/h
    short_part = 2*arb(h)**3/2**91
    extension = ((height+2)*36+36*(arb(h).log()+2))/(2*h)
    assert long_part+short_part+extension < arb(".01")
    # Only y=z,z/7 enter the endpoint estimate.
    error = (20+9*(1+height)**2)/arb(2**97).sqrt().sqrt()
    assert (arb(".2162")+error)*8/7 < arb(".28")
    print("Harmonic errors, count error", *map(float, (long_part, short_part, extension, error)))


def inert():
    omitted = Q(1)
    for p in primes_through(256)[1:]:
        if p % 16 in (1, 15):
            continue
        degree = 2 if p % 16 in (7, 9) else 4
        omitted *= Q(p**degree, p**degree-1)**(4//degree)
    tail = 4*(Q(1, 256**2)+Q(1, 16*256))/(1-Q(1, 256**2))
    tail += Q(1, 3*256**3)/(1-Q(1, 256**4))
    assert ball(omitted)*ball(tail).exp() < arb("1.067")
    print("Inert multiplier prefix and log tail", float(omitted), float(tail))


def progression_mass(start, end):
    """One class modulo 16. Bounds from BMOR Theorem 1.9 by partial summation."""
    u, v = arb(2**start), arb(2**end)
    error = arb("2.072")
    mass = (v.log()/u.log()).log()/8+3*error/(u.sqrt()*u.log())
    count = ((v-u)/8-error*(v.sqrt()+u.sqrt()))/v.log()
    assert count > 0
    return mass, count


def extra_mass():
    # D has class 1 above 2^27 and class 7 above 2^26.
    def charge(starts, end):
        available = 166_096_418//min(starts)
        parts = [progression_mass(start, end) for start in starts]
        return sum(m-c/2**end for m, c in parts)+arb(available)/2**end

    split = charge((27,), 30)
    other = charge((26,), 30)
    both = charge((26, 27), 29)
    extra = 2*arb(".00003714")
    missing = (split+extra)*2**27/(2**27-1)
    tail = 8*progression_mass(27, 36)[0]
    rest = tail+other+arb(GCD_CLASSES)/2**36
    print("Split log loss, wheel gcd mass, visible extra mass", *map(float, (missing, both+extra, rest)))
    assert missing < arb(".015") and both+extra < arb(".026") and rest < arb(".31")
    assert (split+extra)*2**28/(2**27-4) < arb(".027494")
    # Count every fully split prime through Y and all remaining gcd classes.
    assert 2*arb(2**36)/(32*arb(2).log())+GCD_CLASSES < 2**33


def gain(p):
    return Q((p-1)**4, p**3*(p-4))-1


def harmonic(v):
    assert 2**91 <= v <= 2**105
    return arb(".2155")*(ball(v).log()+arb("2.60"))-arb(".01")


def denominator(v):
    return harmonic(v)+sum(ball(gain(p))*harmonic(v/p) for p in SMALL_SPLIT)


def wheel_lower(b):
    density = Q(".12651")/Q("1.038448")
    loss = WHEEL_MASS**10/factorial(10)+b*WHEEL_MASS**9/factorial(9)
    cost = errors(WHEEL_ROOTS, 9)+GCD_CLASSES*errors(WHEEL_ROOTS, 8)
    return density*(1-b)-loss-Q(cost, LENGTH)


def rough_lower(degrees):
    product_floor, low, high, classes = prefix()
    x = WHEEL_MASS+Q(".31")-low
    eta = Q(1, 16384)
    base, loss, cost = Q(), Q(), 0
    for j, d in enumerate(degrees):
        assert (j+d) % 2 == 1
        term = x**j/factorial(j)
        base += (-1)**j*term
        if j and j % 2 == 0:
            base -= comb(j, 2)*eta*x**(j-1)/factorial(j)
        loss += term*high**(d+1)/factorial(d+1)
        cost += comb(2**33, j)*errors(classes, d)
    assert base > 0
    # Deleting prefix primes of r increases the main term by their inverse product.
    # At most two other primes of r exceed 2^16.
    lower = (product_floor*base-loss-Q(cost, LENGTH))*(1-eta)**2
    print("Outer degrees, endpoint bits and normalized rough floor", degrees,
          cost.bit_length(), float(lower))
    return lower


def direct_price():
    path = (4*K_BITS-1)*SQUARE_SECONDS+Q(2316, 1000)
    generic = 1.34042580e-7*1.00000033759101
    low = generic*exp(.03921531560-.000000121)*1.03844718
    high = generic*exp(.03921532070+.027494+.000000121)*1.03844719
    floor = Q(".1182655")
    rho = Q(".12185903")
    assert wheel_lower(Q(".026")) > floor
    for rate, density in ((low, floor), (high, rho)):
        tests = ceil(log(.5)/log1p(-rate))
        gap = WINDOW*floor-tests
        assert gap > 0
        variance = WINDOW*rho*(1-rho)
        loss = variance/(variance+gap**2)
        seconds = (tests+1)*path+75*86400+Q(WINDOW, 1000)/(1-loss)
        print("Scenario rate, raw mean, median tests, T4-years, shortage risk",
              rate, float(WINDOW*density)*rate, tests, float(seconds/(365*86400)), float(loss))


def rates():
    coarse = wheel_lower(GCD_MASS)
    wheel = wheel_lower(Q(".026"))
    rough = max(rough_lower((11, 10, 9, 6)), rough_lower((13, 12, 11, 8, 7, 4)))
    print("Wheel normalized lower, original and refined gcd bounds", float(coarse), float(wheel))
    for bits in LEVELS:
        z = Q(2**bits)
        minimum = (denominator(z)+denominator(z/7)/6)/(arb("1.067")*arb(".015").exp())
        upper = 1/(minimum*(1-arb(4)/2**27))+arb(".28")**2*ball(z*z/LENGTH)
        ratios = [upper/ball(bound) for bound in (coarse, wheel, rough)]
        print("Level, G lower, prime upper, three conditional caps, needed false/true",
              bits, float(minimum), float(upper), *map(float, ratios),
              float(1/ratios[-1]-1))
        if bits == 104:
            assert ratios[0] < arb(".5") and 3*ratios[2] < 2


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 112
    begin = process_time()
    selberg_control()
    ideal_control()
    character_bounds()
    inert()
    extra_mass()
    rates()
    direct_price()
    print("CPU excluding imports", process_time()-begin)


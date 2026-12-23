"""Frequency bounds for congruent, size-matched products of compatible primes."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, prod

from flint import arb, ctx
from gmpy2 import jacobi

from gfn_quarter_grh import kernel
from gfn_size_conditioning import HEIGHTS, PRIMARY_MS, YEAR_MS
from structure import primes_through


A = 1 << 24
LOW, HIGH = HEIGHTS[0]-1, HEIGHTS[1]
MODULUS_BITS = 166_000_000
SPLIT = 1024
PARTS = 128
GRID = 300
PREFIX = 256
CAP = "1.00005"
FREQUENCY_BITS = 600_000_000


def progression_controls():
    """Compare unordered multiplicities, ordered tuples and exact projection in small groups."""
    start, stop = 1 << 12, 1 << 18
    primes = primes_through(stop)
    for modulus in (80, 240):
        def compatible(q):
            return (gcd(q, modulus) == 1 and q % 8 == 1
                    and jacobi(q, 5) == (-1)**(q//8))

        residues = {q for q in range(1, modulus) if compatible(q)}
        assert 8*len(residues) == sum(gcd(q, modulus) == 1 for q in range(modulus))
        allowed = [p for p in primes if p >= 11 and compatible(p)]
        assert min(allowed) == 73

        def enumerate_products(ordered):
            dist = defaultdict(Fraction)

            def visit(value, length, weight, first, repeats):
                if value >= start:
                    assert value % modulus in residues
                    dist[value, length] += weight
                for index in range(first, len(allowed)):
                    p = allowed[index]
                    new = value*p
                    if new >= stop:
                        break
                    count = repeats+1 if index == first else 1
                    divisor = length+1 if ordered else count
                    visit(new, length+1, weight*8/(p*divisor), 0 if ordered else index, count)

            visit(1, 0, Fraction(1), 0, 0)
            return dist

        dist = enumerate_products(False)
        assert dist == enumerate_products(True)
        repeats = [q for q in allowed if start <= q*q < stop]
        assert repeats and all(dist[q*q, 2] == Fraction(32, q*q) for q in repeats)
        print("M, group, products, singletons, repeated",
              modulus, len(residues), len(dist), sum(j == 1 for n, j in dist), len(repeats))
        for singletons in (False, True):
            masses = [Fraction(0)]*6
            for (n, j), weight in dist.items():
                if n % modulus == 1 and (not singletons or j == 1):
                    masses[n.bit_length()-13] += weight
            print("Class one, singleton only, mass floors x 10^12",
                  singletons, *(int(v*10**12) for v in masses))
        projection(modulus, residues, allowed[:12])


def projection(modulus, residues, primes):
    """Invert all product counts using integer fourth roots of unity as real-imaginary pairs."""
    coordinates = {(pow(73, i, modulus)*pow(161, j, modulus)) % modulus: (i, j)
                   for i, j in product(range(4), range(len(residues)//4))}
    assert coordinates.keys() == residues
    denominator = prod(primes)
    weights = Counter()
    for p in primes:
        weights[p % modulus] += denominator//p

    def multiply(a, b):
        return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def phase(g, frequency):
        i, j = coordinates[g]
        u, v = frequency
        return (i*u+2*j*v) % 4

    transforms = {}
    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    for freq in coordinates.values():
        values = [0]*4
        for g, weight in weights.items():
            values[phase(g, freq)] += weight
        transforms[freq] = values[0]-values[2], values[1]-values[3]
    spectrum = dict.fromkeys(transforms, (1, 0))
    dist = Counter({1: 1})
    for length in range(1, 7):
        new = Counter()
        for g, w in dist.items():
            for h, v in weights.items():
                new[(g*h) % modulus] += w*v
        dist = new
        spectrum = {f: multiply(z, transforms[f]) for f, z in spectrum.items()}
        for g in residues:
            terms = [multiply(z, roots[-phase(g, f)]) for f, z in spectrum.items()]
            assert sum(z[0] for z in terms) == len(residues)*dist[g]
            assert sum(z[1] for z in terms) == 0
    print("Exact Fourier inversions through six factors", len(residues)*length)


def repeated_controls():
    """Check the ordering weights when several primes can each occur repeatedly."""
    primes = [p for p in primes_through(4096)
              if p >= 11 and p % 8 == 1 and jacobi(p, 5) == (-1)**(p//8)][:4]
    assert len(primes) == 4
    cases = 0
    for length in range(1, 7):
        orders = Counter(prod(row) for row in product(primes, repeat=length))
        for counts in product(range(length+1), repeat=len(primes)):
            if sum(counts) == length:
                value = prod(p**m for p, m in zip(primes, counts, strict=True))
                assert orders.pop(value)*prod(map(factorial, counts)) == factorial(length)
                cases += 1
        assert not orders
    print("Multisets through six occurrences", cases)


def examples():
    """Find a small prime and an independently checked matching composite."""
    from flint import fmpz

    def trial_prime(n):
        return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))

    def match(n, d):
        modulus = 512*d
        unit = 1 << (n.bit_length()-8)
        lo = n//unit*unit
        hi = lo+unit

        def accepts(q):
            return q % 8 == 1 and jacobi(q, d) == (-1)**(q//8)

        for p in primes_through(4999):
            if p < 11 or not accepts(p):
                continue
            first = max(p+1, (lo+p-1)//p)
            first += (n*pow(p, -1, modulus)-first) % modulus
            for q in range(first, (hi-1)//p+1, modulus):
                if fmpz(q).is_prime():
                    assert accepts(q) and trial_prime(p) and trial_prime(q)
                    assert gcd(n, p*q) == 1 and (p*q-n) % modulus == 0
                    assert lo <= p*q < hi and p < q
                    return p, q, p*q, modulus, n//unit
        return None

    count = 0
    for d in range(101, 500, 2):
        if d % 3 == 0 or any(d % (r*r) == 0 for r in range(2, isqrt(d)+1)):
            continue
        n = (4*d)**4+1
        if fmpz(n).is_prime():
            assert trial_prime(n)
            print("Core, prime N, matching p, q, Q, modulus and prefix", d, n, match(n, d))
            count += 1
            if count == 3:
                break
    assert count == 3


def cell_controls():
    """Check the complete-box sandwich against independent density integrals."""
    resolution = 32
    v = 2
    tests = 0
    for length, offset in product((1, 2), (0, 1, 3)):
        left = arb(6)+arb(offset)/128
        right = left+1
        # The offsets are dyadic, so cell boundaries remain exact in Arb.
        cells = range(v*resolution, 8*resolution)
        weights = {j: (1+arb(1)/j).log() for j in cells}
        total = arb(0)
        for box in product(cells, repeat=length):
            start = arb(sum(box))/resolution
            end = start+arb(length)/resolution
            if left <= start and end <= right:
                total += prod(weights[j] for j in box)

        def integral(lo, hi):
            if length == 1:
                return (hi/lo).log()
            # Ordered two-part density is 2 log((t-v)/v)/t.
            count = 512
            step = (hi-lo)/count
            result = arb(0)
            for i in range(count):
                t = lo+step*i+arb(step/2, step/2)
                result += 2*step*((t-v)/v).log()/t
            return result

        trim = arb(length)/resolution
        assert integral(left+trim, right-trim) < total
        full = integral(left, right)
        if not offset and length == 1:
            assert (full-total).contains(0)
        else:
            assert total < full
        tests += 1
    print("One- and two-part cell sandwiches", tests)


def small_mass(*, forbidden=0):
    """Lower compatible harmonic mass, including all exclusions from M."""
    x = arb(5)*2**81
    h = arb(36)/100_000
    z = arb(2)**SPLIT*(-h).exp()
    with redirect_stdout(None):
        c = kernel(h, A)
    ramps = h*(1/x.log()+1/z.log())/2
    zeros = A*c*sum(1/(t.sqrt()*t.log()) for t in (x, z))
    trivial = A*sum(1/(t*t.log()*(1-t**-2)) for t in (x, z))
    powers = 2*A/x+2/x.sqrt()+3*A/x.root(3)**2+2/x
    dropped = A*(MODULUS_BITS+forbidden)/x
    loss = ramps+zeros+trivial+powers+dropped
    assert loss < arb(".000015")
    print("Kernel, ramps, zero loss, divisor exclusion, total loss",
          *(u.str(16) for u in (c, ramps, zeros, dropped, loss)))
    b = x.log()/arb(2).log()
    return b, (SPLIT/b).log()


def large_cells():
    """Check the uniform GRH error and multiplication of the character bounds."""
    two = arb(2)
    lower = SPLIT*two.log()
    upper = (HIGH+1)*two.log()
    assert lower > 700 and upper < 232_000_000
    assert MODULUS_BITS*two.log()/2+4 < 60_000_000
    assert arb(8).log()/lower+arb(".5") < arb(".52")
    base = 60_000_000
    zeros = (5*base/lower+(base+1)*arb(".52")+arb(".52")**2*upper/4)/arb(4).atan()
    assert 2*zeros+16 < 2**27 < 2**60
    assert HIGH+1 < 2**29 and MODULUS_BITS < 2**(SPLIT//2)
    cell_bits = 60+24+29+GRID
    error = two**(cell_bits-SPLIT//2)
    assert error == two**-99
    shifts = [MODULUS_BITS+cell_bits*large+SPLIT*small//2-LOW//2
              for small in range(PARTS) for large in range(1, PARTS-small+1)]
    worst = max(shifts)
    singleton = MODULUS_BITS+60+24+29+PREFIX-LOW//2
    assert worst < -30_000 and singleton < -96_000
    assert PARTS*error+two**worst < two**-91
    print("Two endpoint constant, cell error bits, joint and singleton exponents",
          (2*zeros+16).str(12), cell_bits-SPLIT//2, worst, singleton)
    return singleton


def tail(mass):
    """Upper bound on the exponential series starting at PARTS."""
    assert 0 < mass < PARTS+1
    return mass**PARTS/factorial(PARTS)/(1-mass/(PARTS+1))


def continuous_density(full, debit):
    """Keep at least one large part and at most PARTS parts in total."""
    gamma = arb.const_euler()
    mass = full-debit
    minimum = LOW-PARTS*SPLIT
    assert minimum > 101*SPLIT and 0 < mass < 3
    assert mass+((arb(HIGH)+1)/SPLIT).log() < 18
    return ((mass.exp()-tail(arb(3)))*((-gamma).exp()-1/arb(factorial(101)))/SPLIT
            -tail(arb(18))/minimum)


def bound(b, full, debit, singleton):
    two = arb(2)
    density = continuous_density(full, debit)
    fraction = 1-2*PARTS*two**(PREFIX-GRID)
    lower = density*fraction*(1-two**-91)
    relative = (1+two**singleton)/(lower*arb.const_euler().exp()*b)
    print("Mass debit, lower density, relative singleton ceiling",
          *(x.str(18) for x in (debit, lower, relative)))
    return relative


def signed_controls():
    """Test mixed convolution against a continuous log-density with exact rational weights."""
    tests = 0
    for masses in product((-2, 1, 3), repeat=4):
        intervals = [abs(sum(masses[i:j])) for i in range(4) for j in range(i+1, 5)]
        for quarter in range(12, 38):
            # Atom at i+1 convolved with the density 1/x on [2,5).
            terms = [(m, Fraction(quarter, 4)-i-1) for i, m in enumerate(masses)]
            value = sum(m/x for m, x in terms if 2 <= x < 5)
            assert abs(value) <= max(intervals)
            tests += 1
    print("Signed interval convolution checks", tests)


def twisted_bound():
    """Bound shifted zero counts and the absolute prime-sum error, including omitted primes."""
    two = arb(2)
    base = 2**29
    shells = (HIGH+2)//2+1
    # The completed log derivative on a shell is <= base+k.
    assert (MODULUS_BITS+FREQUENCY_BITS+4)*two.log()/2+5 < base
    total = 5*base+6*((shells+2)*(base+shells)+2)
    assert total < 2**61
    assert SPLIT*two.log() > 512 and HIGH+MODULUS_BITS < 2**(SPLIT//2)
    assert 2*total+16*512 < 512*2**54
    assert 2+8*two**40/two.log()**2 < two**45
    print("Max shells, summed shifted kernel bound", shells, total)


def wide_bound(b, full):
    """A single fine log window for the entire product. Costs below are per unit width."""
    two = arb(2)
    # Unscaled twisted error 2^(80-x/2), then multiply by A.
    exponent = 80+24
    bins = 29
    assert HIGH+1 < 2**bins
    interval_error = two**(bins+exponent-SPLIT//2)
    assert ((arb(HIGH)+1)/SPLIT).log()+interval_error < 14
    mixed = 2*interval_error/SPLIT*arb(3+2*45).exp()
    assert mixed < two**-250

    # For a contributing box, sum of its left endpoints is >= H-s-large.
    compact = max(MODULUS_BITS+45+(bins+exponent+1)*large+SPLIT*small//2-LOW//2
                  for small in range(PARTS) for large in range(1, PARTS-small+1))
    tail_bits = 2*MODULUS_BITS+45-FREQUENCY_BITS
    # Sum r! and l! denominators over all positive and zero counts as appropriate.
    assert compact < -31_000 and tail_bits < -267_000_000
    assert mixed+two**compact*arb(4).exp()+two**tail_bits*arb(48).exp() < two**-240
    single_bits = MODULUS_BITS+exponent+bins-LOW//2
    assert single_bits < -96_000
    print("Wide case mixed, compact, frequency tail and singleton bits",
          (mixed.log()/two.log()).str(13), compact, tail_bits, single_bits)

    for debit, cap in ((".000030", CAP), (".000015", "1.000016")):
        lower = (1-two**-40)*continuous_density(full, arb(debit))-two**-240
        relative = (1+two**single_bits)/(lower*arb.const_euler().exp()*b)
        assert relative < arb(cap)
        # Remove every singleton from the truncated lower bound.
        assert lower-(1+two**single_bits)/LOW > two**-8
        print("Wide case debit, lower density, relative ceiling",
              debit, lower.str(20), relative.str(20))
    count_bits = LOW-24*PARTS-MODULUS_BITS-8
    assert 10*2**23+1+36+82_000_000 < MODULUS_BITS
    print("Distinct composite count exceeds two to", count_bits)


def budgets(b):
    shortest = HEIGHTS[0]-374
    unit = shortest*PRIMARY_MS/YEAR_MS
    assert 1//unit == 15
    for height in (LOW, HIGH):
        p = arb(CAP)*arb.const_euler().exp()*b/height
        misses = (1-p).log()
        free = arb(unit.numerator)/unit.denominator
        print("H, rate cap, 15 union, 15 independent", height,
              *(v.str(16) for v in (p, 15*p, 1-(1-p)**15)))
        for label, limit in (("union", 1/(2*p)), ("independent", -arb(2).log()/misses)):
            jobs = int(limit.ceil().unique_fmpz())
            assert jobs-1 < limit < jobs
            print(label, "jobs, shortest primary T4-years", jobs, (jobs*free).str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable frequency checks")
    with ctx.workprec(256):
        progression_controls()
        repeated_controls()
        examples()
        cell_controls()
        b, full = small_mass()
        singleton = large_cells()
        assert bound(b, full, arb(".000030"), singleton) < arb(CAP)
        assert bound(b, full, arb(".000015"), singleton) < arb("1.000016")
        signed_controls()
        twisted_bound()
        b, full = small_mass(forbidden=HIGH)
        wide_bound(b, full)
        budgets(b)

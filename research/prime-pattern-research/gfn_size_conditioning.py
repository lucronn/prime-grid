"""Finite size conditioning and a retrospective GFN survival-rate audit."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, pairwise, permutations, product
from math import factorial, fsum, gcd, log, log1p, prod
from statistics import correlation

from flint import arb, ctx
from gmpy2 import jacobi

from gfn_progression_holdout import PREFIXES, SURVIVORS
from structure import progression_primes


HEIGHTS = (332_192_807, 333_192_839)
INTENDED = 1_653_856
INVENTORY = SURVIVORS[-1]
PRIMARY_MS = Fraction("6.313053088")
YEAR_MS = 31_557_600_000


def singleton(height, cutoff, a):
    """Enclose the singleton probability via the integrated delay equation."""
    x = arb(height)/cutoff-1
    assert x >= 4 and a > 0 and a < arb("1.1000001")
    correction = a*a/x+arb(0, 2/(x*x))
    return (1+a).gamma()*(a*(arb.const_euler()-x.log())-correction).exp()


def nominal(height, cutoff):
    """Unit intensity, tightened by the contraction of the Buchstab function."""
    assert height >= 100*cutoff
    denominator = (-arb.const_euler()).exp()+arb(0, arb(1)/factorial(101))
    rate = cutoff/(denominator*height)
    assert singleton(height, cutoff, arb(1)).contains(rate)
    return rate


def gross(count, probability):
    return 1-(1-probability)**count


def critical(height, cutoff, count, target):
    """Bracket the decreasing-rate crossing by certified intensity comparisons."""
    grid = 10**10

    def difference(tick):
        p = singleton(height, cutoff, arb(tick)/grid)
        return gross(count, p)-target

    lo, hi = grid//10, grid*11//10
    assert difference(lo) > 0 and difference(hi) < 0
    while hi-lo > 1:
        mid = (hi+lo)//2
        value = difference(mid)
        if value > 0:
            lo = mid
        elif value < 0:
            hi = mid
        else:
            assert difference(mid-1) > 0 and difference(mid+1) < 0
            lo, hi = mid-1, mid+1
            break
    return lo/grid, hi/grid


def physical():
    target = gross(INTENDED, nominal(HEIGHTS[-1], 79))
    shortest = HEIGHTS[0]-2-372
    capacity = YEAR_MS//(shortest*PRIMARY_MS)
    assert capacity == 15
    print("Nominal gross at 79 and free-admission annual capacity", float(target), capacity)
    for height in HEIGHTS:
        for depth in (44, 79, 83):
            unit = nominal(height, depth)
            expected = INVENTORY*nominal(height, 44)/unit
            print("Height, depth, singleton rate, expected supply", height, depth,
                  float(unit), float(expected))
        for intensity in (".99", "1", "1.01"):
            a = arb(intensity)
            initial = singleton(height, 44, a)
            deeper = singleton(height, 79, a)
            size = int((arb(".5").log()/(1-initial).log()).ceil().unique_fmpz())
            assert gross(size-1, initial) < arb(".5") < gross(size, initial)
            print("Intensity, relative 79 rate, quota gross, inventory gross, 44 count for .5",
                  intensity, float(deeper/nominal(height, 79)), float(gross(INTENDED, deeper)),
                  float(gross(INVENTORY, initial)), size)
        print("Inventory crossings, .5 and nominal gross",
              critical(height, 44, INVENTORY, arb(".5")),
              critical(height, 44, INVENTORY, target))
        print("Annual .5 crossing at 83", critical(height, 83, capacity, arb(".5")))


def cycles(permutation):
    unseen = set(range(len(permutation)))
    sizes = []
    while unseen:
        i = min(unseen)
        length = 0
        while i in unseen:
            unseen.remove(i)
            i = permutation[i]
            length += 1
        sizes.append(length)
    return min(sizes), len(sizes)


def discrete_controls():
    """Compare exponential coefficients to labeled permutations and continuum limits."""
    tests = rows = 0
    for size in range(1, 9):
        tally = Counter(map(cycles, permutations(range(size))))
        rows += sum(tally.values())
        for cutoff in range(1, size+1):
            for a in (Fraction(1, 2), Fraction(1), Fraction(2)):
                values = [Fraction(1)]
                for m in range(1, size+1):
                    values.append(a*sum(values[:max(0, m-cutoff+1)])/m)
                mass = sum(count*a**parts for (length, parts), count in tally.items()
                           if length >= cutoff)
                assert mass == values[-1]*factorial(size)
                assert a*factorial(size-1)/mass == a/(size*values[-1])
                tests += 1
    print("Enumerated permutations and mass checks", rows, tests)
    for cutoff in (8, 32, 128, 512):
        # At total 3b the continuous law is exactly 1/(1+a log 2).
        harmonic = sum(arb(1)/i for i in range(cutoff, 2*cutoff+1))
        assert arb(2).log() < harmonic < arb(2).log()+arb(1)/cutoff
        for a in (arb(".5"), arb(1), arb(2)):
            assert 0 < 1/(1+a*arb(2).log())-1/(1+a*harmonic) < a/cutoff
    for depth, offset in product((44, 79, 83), (0, 1)):
        minimum = depth+offset
        values = [arb(1)]+[arb(0)]*(minimum-1)
        for m in range(minimum, 101*minimum):
            values.append(((m-1)*values[-1]+values[m-minimum])/m)
        limit = (-sum(arb(1)/j for j in range(1, minimum))).exp()
        assert abs(values[-1]-limit) < arb(1)/(10**30)*limit
        assert arb(1)/(minimum*factorial(100)) < arb(1)/(10**30)*limit
        ratio = 1/(limit*depth*arb.const_euler().exp())
        print("Depth, first allowed integer label, relative limiting rate", depth,
              minimum, float(ratio))
    for depth in (44, 79, 83):
        bound = bin_error(HEIGHTS[0], depth)
        assert bound < arb("2e-8")
        print("Depth and integrated-bin relative error upper", depth, float(bound))


def bin_error(height, depth):
    """Bound the coefficient tail after replacing 1/j by its integral over a bin."""
    split = height//2
    assert (height-split)//depth >= 100
    c = arb(1)/(2*(depth-1))
    mass = (-arb.const_euler()).exp()/depth
    error = c.exp()*(arb(1)/factorial(101)+(1+c)/(depth*split)
                     +(1+3*c+c*c)/(2*height**2))
    assert error < mass
    return (error+mass/(2*height))/(mass-error)


def mark_controls():
    """Enforce the total residue for uniform and quadratically biased marks."""
    tests = tuples = 0
    for n, odd in product((4, 8, 16), (3, 5, 7, 9, 15)):
        modulus = 4*n*odd
        group = [q for q in range(1, modulus, 2*n)
                 if gcd(q, odd) == 1 and jacobi(q, odd) == (-1)**(q//(2*n))]
        assert len(group) == sum(gcd(q, odd) == 1 for q in range(odd))
        assert all(x*y % modulus in group for x, y in product(group, repeat=2))
        assert (pow(16*odd, n, modulus)+1) % modulus == 1
        for length in range(1, 5):
            counts = Counter()
            uniform = Counter()
            for row in product(group, repeat=length):
                residue = prod(row) % modulus
                uniform[residue] += 1
                # Uneven input law relative to uniform, with zero mean perturbation.
                weight = prod(4+int(q == group[0])-int(q == group[1]) for q in row)
                counts[residue] += weight
                tuples += 1
            reference = len(group)**(length-1)
            assert all(uniform[q] == reference for q in group)
            assert all(abs(counts[q]-4**length*reference) <= reference for q in group)
            assert sum(counts.values()) == (4*len(group))**length
            tests += len(group)
    print("Residue tuples and convolution checks", tuples, tests)


def exposure(positions):
    return -fsum(log1p(-1/(2*k)) for k in positions)


def chunks(values):
    return [end-start for start, end in pairwise((0, *values[:-1]))]


def historical(first, second):
    """Evaluate the already-inspected seven groups without using the last partial group."""
    entering, leaving = chunks(PREFIXES), chunks(SURVIVORS)
    early = [-log(n/500_000)/first for n in entering]
    later = [-log(y/x)/second for x, y in zip(entering, leaving, strict=True)]
    selected = sorted(range(7), key=early.__getitem__)[:3]
    assert selected == [4, 1, 2]

    def rate(indices):
        return -log(sum(leaving[i] for i in indices)/sum(entering[i] for i in indices))/second

    def contrast(group, available):
        return rate(available-set(group))-rate(group)

    all_rows = set(range(7))
    other = all_rows-set(selected)
    observed = contrast(selected, all_rows)
    ranks = [contrast(group, all_rows) for group in combinations(range(7), 3)]
    assert len(ranks) == 35 and sum(value >= observed for value in ranks) == 6
    print("Selected groups, pooled intensities, correlation, rank of 35",
          [i+1 for i in selected], rate(selected), rate(other), correlation(early, later),
          sum(value >= observed for value in ranks))
    leave_one_out = [contrast(set(selected)-{i}, all_rows-{i}) for i in range(7)]
    print("Fixed-group deletion contrast, min and max", min(leave_one_out), max(leave_one_out))
    print("Full exposures and intensities", first, second,
          -log(PREFIXES[-1]/3_600_000)/first, -log(INVENTORY/PREFIXES[-1])/second,
          -log(INVENTORY/3_600_000)/(first+second))


def local_moments(positions):
    # Bound the sum of squared inverse positions and the log survival via
    # directed short series, avoiding a high-precision logarithm per position.
    moments = [sum(arb(1)/(2*k)**j for k in positions) for j in range(1, 5)]
    h = sum(value/j for j, value in enumerate(moments, 1))
    h += arb(0, moments[-1]/(5*(2*positions[0]-1)))
    assert abs(h-exposure(positions)) < arb("1e-15")
    return h, moments[1]


NEIGHBORS = (4475, 173, 39, 55, 17, 53, 23, 29, 11, 29, 7, 23, 11, 7)


def census_test(positions):
    """Check census tails under random units plus independent thinning."""
    size = 3_600_000
    row_sum = sum(i*v for i, v in enumerate(NEIGHBORS, 1))+373*75
    assert row_sum == 34912
    h, second = local_moments(positions)
    for intensity in (".206", ".99", "1.006533", "1.007247", "1.01"):
        a = arb(intensity)
        survival = (-a*h).exp()
        excess = INVENTORY-size*survival
        # Diagonal terms telescope. Dropping future survival on the
        # off-diagonal terms only increases this variance allowance.
        variance = size*((1-survival**2)/2+row_sum*second)
        if a < 1:
            assert excess < 0
            tail = variance/(variance+excess**2)
        else:
            assert excess > 0
            step = size*a/(2*positions[0])
            tail = (-excess**2/(2*(variance+step*excess/3))).exp()
        print("Random-unit stress, excess, variance bound, one-sided tail",
              intensity, float(excess), float(variance), float(tail))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the finite-law checks")
    with ctx.workprec(160):
        physical()
        discrete_controls()
        mark_controls()
        ks = [q >> 24 for q in progression_primes(1 << 24, 1 << 44) if q > 1 << 40]
        split = sum(k < 1 << 18 for k in ks)
        assert len(ks)-split == 52869
        historical(exposure(ks[:split]), exposure(ks[split:]))
        census_test(ks)

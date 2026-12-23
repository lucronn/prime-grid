"""Same-precision ablations, finite determinant comparisons and angular error margins."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx

from quadratic_arcs import closest, instance, solve_cells
from quadratic_gaussian import bilinear
from quadratic_linear import projective_directions
from quadratic_middle import complete, residue, sufficient_bits
from quadratic_reverse import norm
from quadratic_single_bounds import B, LIVE, M, N


def compare(point, missing, counts):
    alpha = norm(point), bilinear(point)
    radius = 2*(isqrt(2*alpha[0])+1)
    high = 1 << sufficient_bits((radius-1).bit_length(), 2)
    q = high >> missing
    r = residue(point, q)
    stats = Counter()
    start = process_time()
    oracle = complete(residue(point, high), high, alpha, 2, stats)
    assert point in oracle
    counts["control CPU"] += process_time()-start
    start = process_time()
    old = complete(r, q, alpha, 2, stats)
    counts["original CPU"] += process_time()-start
    if old is not None:
        assert point in old
        counts["original certified"] += 1
    with ctx.workprec(6*alpha[0].bit_length()+128):
        for dims in ((1, 1), (64, 64), (4096, 1), (1, 4096)):
            start = process_time()
            cell = tuple(closest(point, sign, m) if m > 1 else 0
                         for sign, m in zip((1, -1), dims))
            counts["oracle angle CPU"] += process_time()-start
            found, failed, stats, elapsed = solve_cells(alpha, r, q, dims, [cell], False)
            counts[str(dims)+" CPU"] += elapsed
            counts["checked rows"] += stats["checked rows"]
            if not failed:
                assert point in found
                counts[str(dims)+" certified"] += 1
                for z in found:
                    assert residue(z, q) == r and (norm(z), bilinear(z)) == alpha
                    if z not in oracle:
                        assert z in complete(residue(z, high), high, alpha, 2, Counter())
    counts["inputs"] += 1


def comparisons():
    points = [instance(k, 2)[1] for k in (16, 24, 32)]
    for missing in (2, 6):
        counts = Counter()
        for point in points:
            compare(point, missing, counts)
        print("Planted missing bits, counts", missing, dict(counts))
    rng = Random(61723)
    counts = Counter()
    for _ in range(8):
        a, b, c, d = (rng.randrange(-(1 << 73), 1 << 73) for _ in range(4))
        point = a-a % 8+1, b-b % 8+3, c-c % 8+2, d-d % 8+7
        compare(point, 6, counts)
    print("Rotated controls, six missing bits", dict(counts))


def determinant_checks():
    checked = 0
    for top in range(1, 7):
        for heights in combinations_with_replacement(range(-1, top+1), top+1):
            if heights[-1] == -1:
                continue
            weight = 0
            orders = 0
            for i, maximum in enumerate(reversed(heights)):
                for j in range(maximum+1):
                    first = [0] if i == 0 else [2*i-1, 2*i]
                    second = [0] if j == 0 else [2*j-1, 2*j]
                    for x, y in product(first, second):
                        weight += i+j
                        orders += x+y
            assert weight*(2*top+1) >= orders*(top+1)
            checked += 1
    print("Downward-closed degree sets", checked)


def kernel_checks():
    counts = Counter()
    for p, exponent in ((3, 1), (3, 2), (5, 1), (5, 2), (7, 1), (11, 1)):
        modulus = p**exponent
        character = 1 if pow(-2, (p-1)//2, p) == 1 else -1
        expected = (modulus//p)*(p-character)
        for x, y in projective_directions(modulus):
            value = (x*x+y*y) % modulus
            histogram = Counter()
            for a, b in product(range(modulus), repeat=2):
                target = (a*a+2*b*b)*value % modulus
                if gcd(target, modulus) == 1:
                    histogram[target] += 1
            if value % p:
                assert len(histogram) == modulus-modulus//p and set(histogram.values()) == {expected}
                counts["unit classes"] += len(histogram)
            else:
                assert not histogram
                counts["isotropic"] += 1
    print("Right-kernel checks", dict(counts))


def stopping_checks():
    common = (19, 23, 29, 31, 37, 41, 43)
    checks = 0
    for limit in (17, 800, 30_000):
        main, crossing = [], []
        for mask in range(1 << len(common)):
            factors = [p for i, p in enumerate(common) if mask & (1 << i)]
            divisor = prod(factors)
            sign = (-1)**len(factors)
            if divisor <= limit:
                main.append((mask, sign))
            elif divisor//factors[-1] <= limit:
                assert divisor <= limit*common[-1]
                crossing.append((mask, sign))
        for failed in range(1 << len(common)):
            terms = [s for mask, s in main if mask & failed == mask]
            boundary = [(mask, s) for mask, s in crossing if mask & failed == mask]
            exact = sum(terms)+sum(s for mask, s in boundary if failed < 1 << mask.bit_length())
            assert exact == int(not failed)
            for wheel in range(1 << 5):
                count = wheel.bit_count()
                upper = 1-count+comb(count, 2)
                lower = upper-comb(count, 3)
                low = sum(lower if sign > 0 else -upper for sign in terms)-len(boundary)
                high = sum(upper if sign > 0 else -lower for sign in terms)+len(boundary)
                assert low <= int(not failed and not wheel) <= high
                checks += 1
    print("Signed sieve controls", checks)


def incidence_margins():
    # First expand the common-prime product up to the cutoff. Only retained
    # divisors pay for the wheel. Crossings and the extra prime union pay once.
    order = 20_201
    stop = 225_000
    common = 205_000
    cutoff = 700_000
    assert 18*2**10 < order and order*10 == 202_010
    assert 23*stop//25 == 207_000 and Q(25, 23) < 2
    assert 2-common == -204_998
    assert order+1 < 2**15 and stop+common < cutoff
    joint = 25*order+stop
    assert joint == 730_025 and cutoff < joint
    scale = 302_001+100_025+joint
    assert scale == 1_132_051
    assert Q((scale-703_651+1)*16, 15)+Q(16, 225) < 2**20
    error = -6_046_256+4*scale+100+20+joint+16+400_100
    assert error == -387_791
    assert -6_046_256+100+20+4*850_000 < -2_646_000
    assert 850_000-10 > cutoff and 6*N < 2**20*cutoff
    assert 40+86+30-cutoff+400_079+10 == -299_755
    radial = 301_990-100_055-4
    angular = 301_975-100_000-4
    assert min(radial, angular) > 201_930
    assert Q(1, 256)*(1-Q(4, B)) > Q(1, 512)
    # Allow eight error classes, two sides, inverse survival and normalization.
    assert min(radial, angular, -error, 202_009, 206_999, 204_998, 299_755)-15 > 201_000
    print("Joint scale, Fourier log upper, grid TV log upper", scale, error, -201_000)


def finite_bounds():
    H = M//2
    G = (H+3)//2
    # The stated lower log2 norm is strict. Bound e, ln(2) and 2^(1/4) outwards.
    assert Q(118, 100)**4 < 2
    for K, ordinary, mixed, tail_bits in ((2, 83_048_150, 41_524_065, 25),
                                          (G, 27_682_679, 13_841_329, 24)):
        gap = Q(2*N-27, 4)-2*K
        v = gap*Q(694, 1000)-1
        assert gap % 1 == Q(1, 4)
        factor = Q(2719, 1000)*(2+v+v*v/8)
        assert factor < Q(99, 100)*Q(118, 100)*2**(int(gap)-ordinary)
        assert 2*(H-K)-100 > ordinary+7
        loss = gap/2-Q(19, 2)
        assert loss-mixed-tail_bits == Q(5, 8)
        assert 1+loss*Q(7, 10) < 2**tail_bits and H-K-101 > mixed+2
        assert Q(3, 4)**8 > Q(1, 2**5)
        print("K, joint single/mixed cover log2 lower bounds", K, ordinary, mixed)
    # Upper-only Fourier bound. All 129 wheel orders fit this auxiliary modulus.
    frequency = 1_300_400+1+100_000+25+129*25
    assert frequency == 1_403_651
    # Sum (700001+j) 2^(-4j) over j>=0.
    assert Q(700001*16, 15)+Q(16, 225) < 2**20
    error = -6_046_256+100+20+4*frequency+129*25+8+400_100
    assert error < -28_000
    assert 32*2**14*2 < 2**25
    # Two-sided version with the previous smoothing and larger gcd cutoff.
    scale = 100_401+103_250+700_000
    assert scale == 903_651 and Q(200001*16, 15)+Q(16, 225) < 2**18
    assert -6_046_256+100+18+4*scale+3233+700_000+400_100 < -1_300_000
    assert -6_046_256+100+20+4*850_000 < -2_640_000
    assert 40+86+30-700_000+400_079+10 < -299_700
    assert 6*N < 2**20*700_000
    loss = Q(4, B)+Q(1, 2**80)
    assert loss/(1-loss) < Q(12, 10**8)
    enlarged = (1+Q(1, 2**74))**2
    rate = Q(100004, 100000)*LIVE*enlarged
    assert rate < 2**24 and rate/2**25 < Q(39735, 100000)
    print("Upper Fourier exponent, 25-bit success cap, incidence TV cap",
          error, float(rate/2**25), float(loss/(1-loss)))


if __name__ == "__main__":
    finite_bounds()
    determinant_checks()
    kernel_checks()
    stopping_checks()
    incidence_margins()
    comparisons()


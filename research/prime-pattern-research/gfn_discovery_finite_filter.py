"""Finite checks and outward bounds for sparse affine filters on GFN bases."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, factorial, gcd, prod

from gfn_discovery_finite_family import conditional_trials, exp_bounds
from structure import progression_primes, strong_prime_check


DEGREE = 2048
L2 = F(69, 100)
U2 = F(70, 100)
WIDTH = 81_118
THRESHOLD = 20_000
ORDERS = 55
CASES = ((1, 1024, 0, 21_120), (2, 1024, 33_365, 68_000),
         (3, 1024, 25_024, 76_200), (4, 0, 20_224, 81_000))


def theta_error(low, high):
    return F(DEGREE, 840)*(1/(low*L2) - 1/(high*U2)
                          + 3/(2*(low*L2)**2) + 1/(2*(high*L2)**2))


def local_bounds():
    prefix = progression_primes(4096, 2**23)
    assert prefix == [q for q in range(4097, 2**23, 4096) if strong_prime_check(q)]
    probability = prod(F(q-DEGREE, q) for q in prefix)
    assert len(prefix) == 291 and probability > F(1, 2)
    assert exp_bounds(F(65, 100))[0] > F(21, 11)
    middle = F(130, 100) + 2/(11*L2)
    for high, log_ratio, cap in ((84, F(94, 100), F(34, 10)),
                                 (336, F(233, 100), F(5))):
        assert exp_bounds(log_ratio)[0] > F(high, 33)
        bound = U2 + (middle+log_ratio+theta_error(33, high))*F(4096, 4095)
        assert bound < cap
        print("Depth and log charge upper", high, ceil(bound*10**6), "/1e6")
    assert F(34, 10) < 5*L2 and 5 < 8*L2
    assert theta_error(84, 336) < F(33, 1000)
    assert 2*U2 + F(33, 1000) < F(3, 2)
    assert (2*U2 + F(33, 1000))/(2**73-1) < F(1, 1000)
    assert F(1, 85) - theta_error(84, 85) > F(9, 1000)
    small = F(34, 10)**11/factorial(11) + F(11, 2**(939-83*11))
    assert F(1, 32) - small > F(1, 128)
    print("Prefix count and probability", len(prefix), float(probability))


def campaign():
    local_bounds()
    short = F(1, 2**80)
    for r, b, t, entropy in CASES:
        if r == 1:
            exceptions = 2**(b+THRESHOLD)
        else:
            exceptions = 2**r*(2**(b+r*t) + 2**(THRESHOLD+WIDTH-t))
        loss = F(exceptions, 2**entropy) + F(1, 2**19_974)
        assert loss < short
        print("Dimension and guaranteed exception bits", r,
              (loss.denominator//loss.numerator).bit_length()-1)

    finite = F(ORDERS, 2**(THRESHOLD-336*ORDERS))
    def error(mass):
        return 2*(finite + 2*mass**ORDERS/factorial(ORDERS))*2**8

    assert error(F(5)) < F(1, 2**100)
    assert error(F(13, 2)) < F(1, 2**82)
    step = F(DEGREE*WIDTH, 84*2**84)
    assert step + short + 2*error(F(13, 2)) < F(1, 2**62)
    assert F(1, 2**73) + error(F(13, 2)) < F(1, 2**72)
    low = 1/(4*exp_bounds(F(34, 1000))[1])
    high = exp_bounds(F(34, 1000))[1]/4
    assert low - F(1, 2**62) - error(F(5)) > F(241, 1000)
    assert high + F(1, 2**62) + error(F(5)) < F(259, 1000)
    relative = (step/(1-step)*low + short + 2*error(F(5)))/(low-error(F(5)))
    assert relative < F(1, 2**62)
    print("Step, TV and relative ceilings in 1e-21", ceil(step*10**21),
          ceil((step+short+2*error(F(13, 2)))*10**21), ceil(relative*10**21))

    p = F(18_981_497_622, 10**12) + short
    tests = conditional_trials(p)
    assert tests == 37
    print("Uniform conditional tests, years down in 1e-6", tests,
          int((tests+1)*F(2611, 36525)*10**6))
    print("13 tests, probability up in 1e-10", ceil((1-(1-p)**13)*10**10))
    assert 3**5 < 2**8
    assert WIDTH - 40_000 > THRESHOLD
    assert (2**69_000-2**THRESHOLD)*(1-F(1, 2**100)) > 2**68_999


def progressions(points, threshold, separation, stats):
    classes = defaultdict(list)
    for point in points:
        classes[tuple(x % 2 for x in point)].append(point)
    lines = []
    exceptions = []
    for group in classes.values():
        stats["parity"] += 1
        if len(group) <= separation**len(group[0]):
            exceptions.extend(group)
            continue
        colors = {}
        for point in group:
            color = tuple((x//2) % separation for x in point)
            if color in colors:
                first = colors[color]
                last = point
                break
            colors[color] = point
        else:
            raise AssertionError("Missing collision")
        delta = tuple(b-a for a,b in zip(first,last))
        scale = gcd(*delta)
        assert scale >= 2*separation and delta[0] > 0
        direction = tuple(2*x//scale for x in delta)
        segment = [tuple(a+i*d for a,d in zip(first,direction))
                   for i in range(separation+1)]
        assert set(segment) <= set(group)
        fibers = defaultdict(list)
        for x in group:
            key = tuple(direction[0]*u-d*x[0] for u,d in zip(x,direction))
            fibers[key].append(x)
        midpoints = set()
        for fiber in fibers.values():
            stats["lines"] += 1
            assert all(tuple(b-a for a,b in zip(x,y)) == direction
                       for x,y in zip(fiber, fiber[1:]))
            for y in segment:
                mid = tuple((a+b)//2 for a,b in zip(fiber[0],y))
                assert mid not in midpoints
                midpoints.add(mid)
            if len(fiber) >= threshold:
                lines.append(fiber)
            else:
                exceptions.extend(fiber)
        assert midpoints <= set(points)
        stats["midpoints"] += len(midpoints)
    assert set(exceptions).union(*(set(line) for line in lines)) == set(points)
    assert len(exceptions)+sum(map(len, lines)) == len(points)
    return lines, exceptions


def geometry(bits, stats):
    size = 2**bits
    for slope in (-13, -3, 1, 6, 17):
        specs = ((slope, -5, size+1, 3*size//4), (7, 3, size-1, size//2))
        for r in (2,3):
            cuts = specs[:r-1]
            points = []
            for t in range(3*size, 4*size):
                residues = [(a*t+c) % m for a,c,m,w in cuts]
                admitted = all(v < cut[3] for v,cut in zip(residues,cuts))
                quotients = [(a*t+c)//m for a,c,m,w in cuts]
                choices = product(*(range(y-1,y+2) for y in quotients))
                lifts = [ys for ys in choices if all(
                    0 <= a*t+c-m*y < w for (a,c,m,w),y in zip(cuts,ys))]
                assert lifts == ([tuple(quotients)] if admitted else [])
                if admitted:
                    points.append((t,*quotients))
                stats["candidates"] += 1
            lines, exceptions = progressions(points, 3, 2, stats)
            def histogram(row):
                return Counter(tuple(q for q in (13,17,29) if (4*t*t+1)%q == 0)
                               for t,*_ in row if (4*t*t+1)%5)

            direct = histogram(points)
            rebuilt = histogram(exceptions)
            for line in lines:
                rebuilt.update(histogram(line))
            assert direct == rebuilt
            stats["survivors"] += direct.total()
            stats["admitted"] += len(points)
            stats["panels"] += 1


def thinning():
    # An early hit is the low bit. The remaining three bits index a late set.
    cases = 0
    for event in range(256):
        target = [int(not (mask & 1) and bool(event & (1 << (mask//2)))) for mask in range(16)]
        difference = target.copy()
        for bit in (1,2,4,8):
            for mask in range(16):
                if mask & bit:
                    difference[mask] -= difference[mask ^ bit]
        for mask in range(16):
            subsets = [a for a in range(16) if a & mask == a]
            n = mask.bit_count()
            coeff = [0]*(n+1)
            bound = [0]*(n+1)
            for a in subsets:
                k = a.bit_count()
                bound[k] += 2**(a//2).bit_count()
                for j in range(n-k+1):
                    coeff[k+j] += target[a]*(-1)**j*comb(n-k,j)
            for k in range(n+1):
                assert coeff[k] == sum(difference[a] for a in subsets if a.bit_count() == k)
                assert abs(target[mask]-sum(coeff[:k])) <= bound[k]
                cases += 1
            assert sum(coeff) == target[mask]
    print("Thinning identities", cases)


def masked_products():
    primes = (5, 13, 17, 29)
    period = prod(primes)
    pair = next(t for t in range(13*17) if (4*t*t+1) % (13*17) == 0)
    cases = ((1,0), (13,0), (5*17,0), (13*17*29,0),
             (13,4), (17,2), (29,6), (13*17,pair))
    downward = []
    for event in range(256):
        if all(not (event >> mask & 1) or event >> sub & 1
               for mask in range(8) for sub in range(8) if sub & mask == sub):
            downward.append(event)
    assert len(downward) == 20
    laws = []
    for step, offset in cases:
        hits = Counter()
        for i in range(period):
            n = 4*(offset+i*step)**2 + 1
            if n % 5:
                hits[tuple(n % q == 0 for q in primes[1:])] += 1
        forced = 0
        omitted = F(0)
        for j,q in enumerate(primes[1:]):
            if step % q == 0:
                if (4*offset*offset+1) % q == 0:
                    forced |= 1 << j
                else:
                    omitted += F(2,q)
        mass = Counter()
        for pattern in product((False, True), repeat=3):
            expected = 1
            for q, strike in zip(primes,(False,*pattern)):
                roots = 2 if step % q else q*int((4*offset*offset+1) % q == 0)
                expected *= roots if strike else q-roots
            assert hits[pattern] == expected
            mask = sum(hit << j for j,hit in enumerate(pattern))
            mass[mask] = F(expected, hits.total())
        laws.append(mass)
        control = laws[0]
        augmented = Counter()
        for mask, probability in control.items():
            augmented[mask | forced] += probability
        assert sum(abs(mass[i]-augmented[i]) for i in range(8)) <= 2*omitted
        for event in downward:
            assert sum(mass[i]-control[i] for i in range(8) if event >> i & 1) <= omitted
        if forced:
            assert mass[0] == 0 and control[0] > 0
    assert [t*t+1 for t in range(4,7) if gcd(t*t+1, 2*3*5*7*11) == 1] == [17,37]
    print("Masked joint counts", len(cases)*8, "positions", len(cases)*period,
          "downward events", len(cases)*len(downward))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic assertions")
    for exponents in (range(6,10), range(10,13)):
        stats = Counter()
        for exponent in exponents:
            geometry(exponent, stats)
        print("Exponents", exponents.start, exponents.stop-1, dict(stats))
    thinning()
    masked_products()
    campaign()

"""Finite checks for keeping seven eighths of the 24-bit norm mask."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, gcd, prod

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_ternary_line import log_interval, pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import H
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube import dependent, rank
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses, triangular
from structure import primes_through
from theta_decode import Field


FULL = 1 << 24
KEEP = 7 << 21
EPS = F(1, 2**25)
LOSS = F(".002002")+F(1, 2**35)


@cache
def relations(size):
    """Number of signed ordered primitive coefficient vectors, by allowed rows."""
    bound = {6: 3, 7: 6}[size]
    assert (size-1)**(size-1) < ((bound+1)*2**(size-2))**2
    alphabet = (*range(-bound, 0), *range(1, bound+1))
    counts = Counter()
    for weights in combinations_with_replacement(alphabet, size):
        if sum(weights) or gcd(*weights) != 1:
            continue
        sums = [0]
        for w in weights:
            sums.extend([s+w for s in sums])
        multiplicity = prod(factorial(c) for c in Counter(weights).values())
        counts[sums.count(0)] += factorial(size)//multiplicity
    return counts


def circuit_caps(d):
    four, _, five = dependent(d)
    caps = {4: four, 5: five}
    for size in (6, 7):
        counts = relations(size)
        ordered = sum(rows**d*total for rows, total in counts.items())
        caps[size] = ordered//(2*factorial(size))
    return caps


def exceptions(n, size, caps):
    return sum(caps[j]*comb(n-j, size-j) for j in range(4, size+1))


def low_rank(n, r):
    return comb(n, r)*comb(2**(r-1)-r, 7-r)


def census():
    for size in (6, 7):
        print("eligible rows, ordered relation counts", size, sorted(relations(size).items()))
    for d in (3, 4):
        n = 1 << d
        caps = circuit_caps(d)
        for size in (4, 5, 6, 7):
            ranks = Counter(rank(points) for points in combinations(range(n), size))
            actual = comb(n, size)-ranks[size]
            bound = exceptions(n, size, caps)
            assert actual <= bound
            if size < 6:
                assert actual == bound
            if size == 7:
                assert all(ranks[r] <= low_rank(n, r) for r in (4, 5))
                print("dimension, seven-set ranks, dependent cap", d, dict(ranks), bound)
        for s in range(n+1):
            lower = s-comb(s, 2)+2*comb(s, 4)-5*comb(s, 5)+9*comb(s, 6)-14*comb(s, 7)
            if s <= 7:
                assert lower == int(1 <= s <= 2)
            else:
                assert 6*lower == s*(1-2*s)*comb(s-3, 5)


def sieve_checks():
    lo, hi = log_interval(3)
    level = 83_047_000
    assert 1+level*hi < 2**26 and 2*level+8*26-166_096_852 == -2644
    assert F(1129, 1117)+F(1, 2**100) < F("1.012")
    assert 24 < 33 and 33**2 < 1129
    for size, cap, fac in ((5, 12_500, 12), (7, 4_000_000, 240)):
        assert F("1.012")*fac*F(H, level)**size+1 < cap
        assert size*(F(H, level)+F(1, 2**100))**size < cap
    assert 14*2**(29+25+62) < 2**120
    volume = F(200, 2**328)
    assert (1+volume)**7 < 1+F(1401, 2**328)
    assert (1+volume)**7*(F(H, H-1)+F(1, 2**62))**7 < 1+EPS
    assert (1-volume)**7*(1-F(1, 2**62))**7 > 1-EPS

    # Examine all residue occupancy profiles of small families, including collisions.
    checks = 0
    for ell in (7, 11, 13):
        for k in range(1, 6):
            for offsets in combinations_with_replacement(range(ell), k):
                nu = len(set(offsets))
                forbidden = {v for v in range(ell) if any((3+2*(v+b)) % ell == 0 for b in offsets)}
                assert len(forbidden) == nu
                collisions = sum(comb(m, 2) for m in Counter(offsets).values())
                assert (1-F(nu, ell))*F(ell, ell-1)**k <= F(ell, ell-1)**collisions
                checks += 1
    print("local congruence checks", checks)

    primes = primes_through(1129)
    ratio = F(prod(primes), prod(p-1 for p in primes))
    lower, upper = ratio/(H*hi), ratio/(H*lo)
    assert lower > F(1, 2**25) and 4_000_000*upper < 1
    mass = F(355, 113)**2/6*prod(1-F(1, p*p) for p in primes)-1
    false = mass*ratio/((H-258)*lo)+F(1, 2**127)
    assert 0 < KEEP*false < F(".000108")
    print("p, square mass cap, debit for retained tags", float(lower), float(mass), float(KEEP*false))
    return lower, upper, false


def floor_functions(caps, lower, upper):
    """Uniform lower and upper errors converted to two positive polynomials."""
    def credit(n, degree):
        terms = n*lower+2*comb(n, 4)*lower**4
        if degree == 7:
            terms += 9*comb(n, 6)*lower**6
        return (1-EPS)*terms

    def cost(n, degree):
        main = (1+EPS)*(comb(n, 2)*upper**2+5*comb(n, 5)*upper**5)
        omitted = (1-EPS)*2*caps[4]*lower**4
        extra = 5*12_500*exceptions(n, 5, caps)*upper**5
        if degree == 7:
            main += (1+EPS)*14*comb(n, 7)*upper**7
            omitted += (1-EPS)*9*exceptions(n, 6, caps)*lower**6
            extra += 14*4_000_000*exceptions(n, 7, caps)*upper**7
        return main+omitted+extra

    def net(n, false, degree=7):
        return credit(n, degree)-cost(n, degree)-n*false-LOSS

    return cost, net


def prices():
    caps = circuit_caps(24)
    lower, upper, false = sieve_checks()
    cost, net = floor_functions(caps, lower, upper)
    print("circuit caps", caps)
    print("dependent counts", [exceptions(KEEP, r, caps) for r in range(4, 8)])
    d7 = exceptions(KEEP, 7, caps)
    joint = d7*4_000_000*upper**7
    split = d7*(1+EPS)*upper**6+sum(low_rank(KEEP, r) for r in (4, 5))*4_000_000*upper**7
    assert joint < split
    print("seventh moment joint, rank split, weighted joint", float(joint), float(split), float(14*joint))
    print("ordinary five, seven with old debit", float(net(KEEP, false, 5)),
          float(net(KEEP, F(".000271463")/FULL)))
    if net(KEEP, 0) <= F(1, 2):
        print("primitive target failed")
        return
    for debit in (0, false):
        # Forward differences of the cost are nondecreasing for all n >= 7.
        slope = (1-EPS)*lower-(cost(KEEP, 7)-cost(KEEP-1, 7))-debit
        assert slope > 0
        print("positive forward difference, retained net", float(slope), float(net(KEEP, debit)))
        if net(KEEP, debit) <= F(1, 2):
            print("ordinary target failed")
            continue
        a, b = 7, KEEP
        while b-a > 1:
            mid = (a+b)//2
            if net(mid, debit) > F(1, 2):
                b = mid
            else:
                a = mid
        assert net(a, debit) <= F(1, 2) < net(b, debit)
        print("crossing", b, float(net(a, debit)), float(net(b, debit)))
        for step in (2**16, 2**15):
            count = ((b+step-1)//step)*step
            assert count <= KEEP
            print("block, count, floor, seconds per tag", step, count, float(net(count, debit)),
                  16_720_764/count, 18_381_740/count)


def support_checks():
    count = rejected = 0
    for field, order, indices in (
        (Field(8), 17, range(16)),
        (Circle48(), FULL+1, (0, 1, 2, 6, 7, 8, 9, KEEP-1, KEEP, FULL-9, FULL-8, FULL-2, FULL-1)),
    ):
        generator = field.generator(order)
        basis = artin_schreier_basis(field)
        tags = {field.power(generator, i): i for i in indices}
        for size in (1, 2):
            for support in combinations(tags, size):
                word = support[0] if size == 1 else support[0] ^ support[1]
                recovered = decode(field, basis, word)
                assert recovered == set(support)
                rejected += any(tags[t] % 8 == 7 for t in recovered)
                count += 1
    assert 0 < rejected < count
    print("exact support controls, rejected for discarded classes", count, rejected)


def gates(field, tags, shift, array, target):
    """Compute yD at one requested position, retaining both halves of bit three."""
    x, y, z, top = (shift[i] for i in (1, 2, 4, 8))

    def t(j):
        return array[j % len(array)] ^ (tags[8]*array[(j-top) % len(array)])

    def a(j):
        return t(j) ^ field.mul(tags[1], t(j-x))

    def b(j):
        return field.mul(field.inverse(tags[2]), a(j+y))

    i = target-y
    d = a(i) ^ b(i) ^ field.mul(tags[4], t(i-z) ^ b(i-z))
    return field.mul(tags[2], d)


def masks():
    field = Field(8)
    generator = field.generator(17)
    tags = [field.power(generator, j) for j in range(16)]
    primes = (137, 167, 263, 383)
    p = prod(primes)
    stats = Counter()
    for k in range(6, 10):
        x = 1 << (2*k)
        _, _, ordinary, primitive = triangular(k, p)
        for b in (1, 2):
            _, lows, shifts = addresses(48, 8*x, 128, primes, (1, 1, b, 1))
            assert all(u % 8 == 0 for u in lows)
            low = [u//8 for u in lows]
            for anchor in range(5):
                base = 3*x//4+7+48*anchor
                target = p*((base-7)//8) % x
                assert base+48*shifts[-1] < x
                words = [0, 0]
                wrong = [0, 0]
                for i, step in enumerate(shifts):
                    value = base+48*step
                    raw = pairs(value) % 2
                    clean = sum(gcd(a, b) == 1 for a, b in eisenstein(value)) % 2
                    index = (target-low[i]) % x
                    assert (ordinary[index], primitive[index]) == (raw, clean)
                    stats["visits"] += 1
                    stats["extra marks"] += raw != clean
                    for j, bit in enumerate((raw, clean)):
                        if i % 8 != 7:
                            words[j] ^= tags[i]*bit
                        if i % 8 != 6:
                            wrong[j] ^= tags[i]*bit
                for j, array in enumerate((ordinary, primitive)):
                    assert gates(field, tags, low, array, target) == words[j]
                    stats["words"] += 1
                    stats["wrong class"] += wrong[j] != words[j]
    assert stats["wrong class"] and stats["extra marks"]
    print("triangular panels", dict(stats))


if __name__ == "__main__":
    census()
    prices()
    support_checks()
    masks()

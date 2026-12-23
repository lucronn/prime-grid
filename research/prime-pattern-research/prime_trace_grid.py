"""Finite checks for first-reduction rankings on the full affine grid."""

from cmath import exp
from fractions import Fraction as F
from math import comb, gcd, isqrt, pi, prod, sqrt
from itertools import product

from character import jacobi
from prime_trace_symbols import basis
from probe import HI, LO, exp_upper
from structure import primes_through
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube import dependent


SLOTS = 2**24
WHEEL = primes_through(1129)
ADDED = primes_through(1259)[len(WHEEL):]
assert len(ADDED) == 16 and ADDED[0] == 1151 and ADDED[-1] == 1259


def rank_witnesses():
    """Independent finite nonsquare proof using modular periodicity."""
    period = 27_720
    candidates = [p for p in primes_through(period+1) if p > 3 and period % (p-jacobi(3, p)) == 0]
    for second in (5, 3):
        # Index q=2j+1. Check the period at each witness modulus directly.
        possible = [j for j in range(period) if gcd(2*j+1, period) == 1]
        for p in candidates:
            length = p-jacobi(3, p)
            residues = {x*x % p for x in range(p)}
            x, y = 1, second % p
            flags = []
            for _ in range(length):
                flags.append(x in residues)
                x, y = y, (4*y-x) % p
            assert (x, y) == (1, second % p) and period % length == 0
            possible = [j for j in possible if flags[j % length]]
            if len(possible) <= 2:
                break
        remaining = [2*j+1 for j in possible]
        assert remaining == ([1, 41581] if second == 5 else [1, 55439])
        points = [q for start in remaining for q in range(start, 469_762_050, 2*period) if q > 630]
        print("second term, first-pass last modulus, remaining residues and index count",
              second, p, remaining, len(points))
        for p in primes_through(167)[2:]:
            length = p-jacobi(3, p)
            x, y = 1, second % p
            residues = {i*i % p for i in range(p)}
            passed = set()
            for j in range(length):
                if x in residues:
                    passed.add(j)
                x, y = y, (4*y-x) % p
            assert (x, y) == (1, second % p)
            points = [q for q in points if (q//2) % length in passed]
            if not points:
                break
        assert not points
        print("second-pass last modulus", p)
    u, v, a, b = basis(650)
    def rough(value):
        for p in WHEEL+ADDED:
            while value % p == 0:
                value //= p
        return value != isqrt(value)**2
    thresholds = {3: 27, 5: 125, 7: 49, 11: 121, 17: 289}
    for row in (a, b):
        missed = {p for p in primes_through(630)[1:] if not rough(row[p//2])}
        assert missed == set(thresholds)
        for index in thresholds.values():
            assert rough(row[index//2])
    assert prod(index//p for p, index in thresholds.items()) == 294_525
    assert 294_525 < 3*2**27-1
    print("wheel exceptions and certified power indices", thresholds)
    for m in range(1, 99, 2):
        for n in range(1, 99, 2):
            if gcd(m, n) == 1:
                assert jacobi(v[m], v[n]) == jacobi(m, n)
    # Recurrence and reciprocity checks for every branch of the 3-adic descent.
    cases = set()
    for r in (3, 9, 27, 81):
        for delta in (-1, 1):
            n = next(x for x in range(25, 1298, 24) if (x-1-2*r*delta) % (6*r) == 0)
            j = n//2
            if r % 8 == 3:
                fmod = a[3*r//2]
                gmod = a[3*r//2] if delta == 1 else b[3*r//2]
            elif delta == 1:
                fmod, gmod = b[3*r//2], a[3*r//2]
            else:
                fmod = gmod = u[3*r]//2
            assert jacobi(a[j], fmod) == jacobi(b[j], gmod) == -1
            cases.add((r % 8, delta))
    assert len(cases) == 4
    for q in primes_through(31)[1:]:
        for h in range(1, 32, 2):
            for row, sign in ((a, 1), (b, (-1)**(h//2))):
                divisor = row[q//2]
                ratio, rem = divmod(row[q*h//2], divisor)
                assert rem == 0 and (ratio-sign*h) % divisor == 0
    assert a[1] == 5 and a[7] % 25 == 0


def windows():
    u, v, a, b = basis(82)
    def sc(index):
        row = (a, b) if index % 2 else (v, u)
        return row[0][index//2], row[1][index//2]
    assert max(max(sc(j)) for j in range(1, 12)) == 989 and sc(12) == (780, 7*193)
    for i in range(60):
        j, bit = divmod(i, 2)
        l = j+bit
        assert a[i]+(-1)**bit == 2*u[l]*a[j]
        assert a[i]-(-1)**bit == 6*v[l]*b[j]
        assert b[i]+1 == 2*u[l]*b[j] and b[i]-1 == 2*v[l]*a[j]
        assert (a[i]**2-1)*(b[i]**2-1) == 3*(b[i]**2-1)**2
    count = 0
    for label in (7, 31, 55, 79, 247):
        for j in (0, 1, 5, 16, 24):
            for r in range(1, 13):
                for s in range(r):
                    gap = r-s
                    x, y = sc(2*j+r+s)
                    g, h = sc(gap)
                    for sign, factor in ((1, (3 if gap % 2 else 2)*y*h),
                                         (-1, (1 if gap % 2 else 6)*x*g)):
                        raw = u[j+r]+sign*u[j+s]
                        assert raw == factor and jacobi(raw, label) == jacobi(factor, label)
                        count += 1
    print("reconstructed signed window comparisons", count)


def odd_rank_sum():
    small = primes_through(65_536)
    mass_bits = prod(small).bit_length()-1
    assert mass_bits == 94_026 and mass_bits*LO > 65_000
    by_order = {}
    for p in small[len(WHEEL):]:
        by_order.setdefault((p-jacobi(3, p))//2, []).append(p)
    def is_zero(r, p):
        x, y = 1, 0
        for digit in bin(r)[2:]:
            x, y = (x*x+3*y*y) % p, 2*x*y % p
            if digit == "1":
                x, y = (2*x+3*y) % p, (x+2*y) % p
        return y == 0
    ranks = {}
    for rank in range(1, 32_769, 2):
        for multiple in range(rank, 32_769, rank):
            for p in by_order.get(multiple, ()):
                if p not in ranks and is_zero(rank, p):
                    ranks[p] = rank
    _, v, _, _ = basis(1024)
    for p in primes_through(2047)[len(WHEEL):]:
        first = next((j for j in range(1, 1025, 2) if v[j] % p == 0), None)
        assert ranks.get(p) == first
    units = 10**16
    small_sum = F(sum((units+p*r-1)//(p*r) for p, r in ranks.items()), units)
    assert small_sum < F(".00053903")
    assert 441**2 < 3*65_000
    tail = F("1.017")*F(22, 7)/(441*16*LO)
    bound = small_sum+tail+F(32, 2**19)+F(1, 2**100)
    assert bound < F(".00127")
    print("odd ranks, least rank, reciprocal sum, tail and full upper", len(ranks),
          min(ranks.values()), float(small_sum), float(tail), float(bound))
    return bound


def zero_checks():
    assert prod(ADDED) < 2**165 and prod(WHEEL).bit_length() == 1591
    assert 1590*LO > 1102 and 10*LO < 7
    assert 10*LO+F(105, 1129) > 7  # log(1129/1024) >= 105/1129.
    assert F("57.49")**2 < 3306
    assert F("1.017")*F(22, 7)/(F("57.49")*7)+F(32, 2**20)+F(1, 2**100) < F(".008")
    assert F(16, 1259)-F(120, 1129**2)-F(1, 2**100) > F(".0126")
    assert 2*(1+15*HI+F(2**15, 2**20)) < 23
    assert F("1.317")/(2**45*45*LO) < F("1.21e-15") < F("3.48e-8")**2
    deep = F(46, 2**45)+F("1.011")*(F(11, 7)*F("3.48e-8")+22*512*F("1.21e-15"))
    assert deep+F(1, 2**100) < F("5.54e-8") and SLOTS*F("5.54e-8") < F(".93")
    # Discriminant for the quadratic at every nonnegative k in the rank argument.
    assert (F(4, 3)-F("1.24"))**2 < 4*(F(4, 3)-F("1.317"))/3
    print("deep extra removals", float(SLOTS*deep))


def short_sums():
    n, a, b, w = 166_096_853, 122_200_000, 42_400_000, 19_000_000
    assert F(38_000_000, 3) > 2**23*F(3, 2) and F(3, 2)**12 > 2**7
    assert w*F(283, 12) > 447_000_000 and 4*w < 8800**2
    assert 7**16 < 2**45 and 7*8800 < 90_000*LO
    assert 16+447_000_000+4*b == 616_600_016
    assert 3+45*w//16+223_500_000+8*b+90_000 == 616_227_503
    assert 2**28 > 3+2*a*HI
    assert a+n+1 < 300_000_000 and a+n+8*b == 627_496_853
    assert 80+200_000+616_600_017-a-n-8*b == -10_696_756
    assert n-a-b-1 == 1_496_852 and 8800 < 12_700*LO
    assert 668_547-12_700 > 655_801
    assert F("1.782")*(28*HI)*(1+1/(2*(28*LO)**2))*exp_upper(F(447_000_000, 28*2**28)) < 38
    assert 6*(38/(100_000*LO)+F(1, 2**200)) < F(".0033")
    # Exhaust the tuple and moment majorants at a small composite conductor.
    c, length = 11*13, 3
    char = [jacobi(x, c) for x in range(c)]
    powers = sum(sum(char[(x+j) % c] for j in range(length))**8 for x in range(c))
    absolute = diagonal = nonzero = 0
    for shifts in product(range(length), repeat=8):
        value = sum(prod(char[(x+j) % c] for j in shifts) for x in range(c))
        absolute += abs(value)
        unique = next((j for j in shifts if shifts.count(j) == 1), None)
        if unique is None:
            diagonal += 1
            continue
        delta = prod(j-unique for j in shifts if j != unique)
        assert value**2 <= 7**4*c*gcd(c, delta)
        nonzero += 1
    assert powers <= absolute and diagonal <= 4**8*length**4
    print("eighth moment, triangle bound, singleton tuples", powers, absolute, nonzero)


def preferred(fraction):
    n = SLOTS
    inverse = prod(F(p, p-1) for p in WHEEL)
    assert inverse < F("12.59690")
    lower = fraction*inverse/(332_192_808*HI)
    upper = fraction*inverse/(332_192_808*LO)
    # At most two prefix pieces and 4*2^165 cell and residue choices per coordinate.
    assert 166_096_113+2+F(19, 10)*469_762_049 < 2**30
    assert 2**24+1+F(2**30, 5) < 2**28
    assert 29+1+2+165+2+27-316 < -89 and lower > F(1, 2**27)
    assert 151*2**5 < 2**132
    assert (1+F(151, 2**132))*((1+F(1, 2**28)+F(1, 2**89))**5) < 1+F(1, 2**25)
    four, five_a, five_b = dependent(24)
    positive = n*upper+comb(n, 3)*upper**3+(comb(n, 5)-five_a-five_b)*upper**5
    positive += (five_a+five_b)*upper**4
    negative = comb(n, 2)*lower**2+(comb(n, 4)-four)*lower**4
    risk = F(1, 2**25)
    result = (1+risk)*positive-(1-risk)*negative+F(1, 2**36)
    print("eligible cell share and five-term bound", float(fraction), float(result))
    return result


def prices(zeros):
    two, three = preferred(F(1, 2)), preferred(F(3, 4))
    assert two < F(".3681") and three < F(".49780")
    for hits in range(17):
        estimate = sum((-1)**(r-1)*comb(hits, r) for r in range(1, 6))
        assert estimate >= (hits > 0)
        if hits:
            assert estimate == 1+comb(hits-1, 5)
    passed = prod(F(p-1, p) for p in ADDED)
    assert passed/2 > F(".493")
    for count, attempts, cutoff, prime, threshold in (
        (8192, 6, F(".25"), two, ".369052"),
        (SLOTS, 7_500_000, F(".030"), three, ".499590"),
    ):
        gap = F(".493")-F(attempts, count)-cutoff
        assert gap > 0
        variance = F(1, 4*count)+F(1, 2**40)
        few = variance/gap**2
        excess = (zeros**2+F(1, 2**40))/(cutoff*(cutoff-F(1, count)))
        extra = count*F(".00000005471") if count < SLOTS else 0
        result = prime+few+excess+extra+F(1, 2**80)
        print("list, gap, low count, zero excess, extra, total",
              attempts, float(gap), float(few), float(excess), float(extra), float(result))
        assert result < F(threshold)
    for linear in (F(0), F(".001")):
        path = 498_291_255*F(".0066899224")+830_488_157*linear
        years = ((7_500_002)*path+75*86400+7200)/(86400*F("365.25"))
        print("necessary complete-list T4 years", float(years))


def shift_controls():
    # The zero-padded functions are supported on K and K+Y-1 positions.
    # Test their products on the real rounded shifts and on uniform integers.
    k, scale = 16, 4
    primes = (17, 23, 29, 41)
    count = collisions = 0
    largest = 0
    for width in (6, 9, 11):
        delta = [-F(1, width) for _ in range(width)]
        for p in primes:
            for b in range(1, p//scale+1):
                delta[scale*width*b//p] += F(1, len(primes)*(p//scale))
        assert sum(delta) == 0
        spectrum = [sum(float(w)*exp(2j*pi*j*h/(2*k)) for j, w in enumerate(delta))
                    for h in range(2*k)]
        norm = max(map(abs, spectrum))
        for other in range(width):
            for x, y in ((7, 11), (11, 11), (13, 17)):
                f = [jacobi(i+other+1, x) for i in range(k)]
                g = [jacobi(i+1, y) for i in range(k+width-1)]
                actual = sum(w*sum(f[i]*g[i+d] for i in range(k))
                             for d, w in enumerate(delta))/k
                bound = norm*sqrt(sum(v*v for v in f)*sum(v*v for v in g))/k
                assert abs(actual) <= bound+1e-12
                largest = max(largest, float(abs(actual))/bound)
                collisions += actual != 0
                count += 1
    assert collisions
    print("replacement tests, failures of exact uniformity, largest bound fraction",
          count, collisions, largest)
    # Check the preferred-cell implication and arbitrary fixed tie order on
    # every five-slot pattern, including zero and ordinary sieve rejects.
    validations = 0
    for scores in product(range(1, 6), repeat=5):
        order = sorted(range(5), key=scores.__getitem__)
        for first in (2, 3, 5):
            if sum(v <= 3 for v in scores[:first]) >= 2:
                assert all(scores[i] <= 2 or (scores[i] == 3 and i < first) for i in order[:2])
                validations += 1
    print("eligible list implications", validations)


if __name__ == "__main__":
    rank_witnesses()
    windows()
    zero_checks()
    short_sums()
    shift_controls()
    prices(odd_rank_sum())

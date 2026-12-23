"""Integer checks for exact rank, signed contractions and local XOR overlaps."""

from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

from flint import fmpz

from prime_norm_prefix import H, K_BITS, L, rates


def physical():
    count = 1_500_000
    log2 = F(".69315")
    supply = F(2**27-2**25, 54)/log2
    supply -= F(".11")*log2*(27*11586+25*5793)
    assert supply > count
    short = (K_BITS-32)//2
    spare = short-54*count
    assert spare > 2_000_000
    u, _, c, extra = rates()
    density = u-c-extra
    assert density > F(".2012")
    assert F(".2012")*8 > (1+F(1, 2**100))**4
    # Every nonempty prefix has at least (u-c-extra)/L probability of one.
    assert F(".2012")/L > F(1, 2**24)
    degree = 16001
    assert degree*81+degree.bit_length() < count-200_000
    assert 320*10**9*8*365*86400 < 2**67
    print("prime supply lower, spare bits, root lower, overlap exponent",
          int(supply), spare, float(density), degree*81+degree.bit_length())


def check_kernel():
    for n in (2, 3, 4, 5, 7, 11):
        for shift in (0, 1):
            kernel = [[2-(n+shift)*(i == j) for j in range(n)] for i in range(n)]
            orthogonal = all(sum(a*b for a, b in zip(kernel[i], kernel[j])) == n*n*(i == j)
                             for i, j in product(range(n), repeat=2))
            assert orthogonal == (shift == 0)
    # Lifts of the product alphabet, with nonuniform multiplicities.
    alphabet = list(product(range(3), range(5)))
    rows, cols = alphabet*2+alphabet[:4], alphabet*3+alphabet[9:]
    left = [(7*i+2) % 9-4 for i in range(len(rows))]
    right = [(5*i+3) % 13-6 for i in range(len(cols))]
    terms = [a*b*(2-3*(i == u))*(2-5*(j == v))
             for (i, j), a in zip(rows, left) for (u, v), b in zip(cols, right)]
    assert min(terms) < 0 < max(terms)
    assert sum(terms)**2 <= 15**2*3*4*sum(a*a for a in left)*sum(b*b for b in right)
    print("kernel checks, signed products and sum", 12, len(terms), sum(terms))


def extrapolate():
    nodes = (1, 180, 709, 1565, 2711, 4097, 5661, 7336, 9049, 10724,
             12288, 13674, 14820, 15676, 16205, 16384)
    weights = [prod(F(y, y-x) for y in nodes if x != y) for x in nodes]
    for degree in range(len(nodes)):
        assert sum(w*comb(x, degree) for x, w in zip(nodes, weights)) == (degree == 0)
    mass = sum(map(abs, weights))
    op = mass*F(max(nodes), 1_500_000)**len(nodes)
    inflation = 1+F(1, 2**100)
    assert op*inflation**2 < F(1, 2**104)
    positive = sum(w for w in weights if w > 0)
    assert positive*inflation**2 < F("1.014")
    lost = F(".002002")
    covered = 2**80*op*inflation**2+positive*lost*inflation**4
    assert covered < F(".00203")
    assert F(".2012")*(1-lost)-covered > F(".1987")
    assert F(1_500_000, 2**100)*inflation**4 < F(1, 2**79)
    print("weight mass, positive sum, scaled norm, positive coverage",
          float(mass), float(positive), float(op*2**80), float(covered))
    # Average a Walsh character over each equality subset with the other side free.
    tests = 0
    for r in range(7):
        support = (1 << r)-1
        for x in (0, 23, 63):
            averages = [F(0)]*7
            for subset in range(64):
                j = subset.bit_count()
                total = sum((-1)**((y & support).bit_count()) for y in range(64)
                            if (x ^ y) & subset == 0)
                averages[j] += F(total, 2**(6-j)*comb(6, j))
            sign = (-1)**((x & support).bit_count())
            for j, value in enumerate(averages):
                assert value == sign*F(comb(j, r), comb(6, r))
                tests += 1
    print("cube eigenvalue checks", tests)


def norm(n):
    result = 0
    for x in range(1, isqrt((n-3)//4)+1, 2):
        y2, r = divmod(n-4*x*x, 3)
        if r == 0 and isqrt(y2)**2 == y2:
            result += 1
    return result


def crt(values, moduli):
    base = prod(moduli)
    return sum(x*(base//p)*pow(base//p, -1, p) for x, p in zip(values, moduli)) % base


def coordinates(bits, seed):
    """Swap the two signature vectors at each inert prime."""
    moduli = (25, 121)
    result = []
    for low in (True, False):
        anchors, slopes = [], []
        for i, p in enumerate((5, 11)):
            side = bits[i] ^ (not low)
            a = seed*(i+1)+1+side
            s = seed*(i+3)+side
            if low:
                anchors.append((a-31)*pow(96, -1, p*p))
                slopes.append(s*pow(96, -1, p*p)-2**24)
            else:
                anchors.append((p-a)*pow(96*4096, -1, p*p))
                slopes.append(s*pow(-96*4096, -1, p*p))
        result.append((crt(anchors, moduli), crt(slopes, moduli)))
    return result


def labels(low, high):
    a = 31+96*(low[0]+4096*high[0])
    step = 96*(2**24+low[1]+4096*high[1])
    assert 0 < a < step
    return a, a+step


def minor():
    words = list(product((0, 1), repeat=2))
    for seed in range(512):
        sides = [coordinates(w, seed) for w in words]
        diagonal = [labels(*pair) for pair in sides]
        if not all(sum(fmpz(n).is_prime() for n in pair) == 1 for pair in diagonal):
            continue
        if all(sum(map(norm, pair)) % 2 for pair in diagonal):
            break
    else:
        raise AssertionError("missing positive diagonal")
    zeros = common = 0
    for i, j in product(range(4), repeat=2):
        if i == j:
            continue
        pair = labels(sides[i][0], sides[j][1])
        for bit, p in enumerate((5, 11)):
            if words[i][bit] != words[j][bit]:
                assert all(n % (p*p) == p for n in pair)
                common += 1
        assert all(norm(n) == 0 for n in pair)
        zeros += 1
    assert all(norm(p*p*31) > 0 for p in (5, 11))
    print("minor seed, diagonals, crossed zeros, common-prime checks",
          seed, len(diagonal), zeros, common)


def interpolation():
    values = [0]*18
    comparisons = wrong = 0
    for t in range(65):
        for degree in range(1, len(values)):
            direct = sum((-2)**(i-1)*comb(t, i) for i in range(1, degree+1))
            assert values[degree] == direct
            if t <= degree:
                assert direct == t % 2
            if degree % 2:
                assert direct >= t % 2
            else:
                assert direct <= t % 2
                wrong += direct < t % 2
            comparisons += 1
        values = [0]+[values[j]+1-2*values[j-1] for j in range(1, len(values))]
    tests = 0
    for x, y in product(range(32), repeat=2):
        shared = (x & y).bit_count()
        for degree in (1, 3, 5):
            total = sum((-2)**(s.bit_count()-1) for s in range(1, 32)
                        if s.bit_count() <= degree and (s & x) == s and (s & y) == s)
            assert total == sum((-2)**(j-1)*comb(shared, j) for j in range(1, degree+1))
            tests += 1
    print("difference checks, even-degree failures, subset products", comparisons, wrong, tests)


if __name__ == "__main__":
    physical()
    check_kernel()
    extrapolate()
    interpolation()
    minor()

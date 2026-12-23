"""Local information bounds for the ten-limb reciprocal progression."""

from fractions import Fraction
from itertools import product
from math import factorial, gcd


R = 166_096_404
SIZE = 2**27
ORIGINS = 2**357-SIZE*2**325-2*2**318
Q = (2**31-1)*(2**61-1)
LOG2_UPPER = Fraction(693147181, 10**9)


def bits_floor(count):
    """The floor of 1,000 log2(count), by integer comparisons."""
    return (count**1000).bit_length()-1


def exceptional():
    assert sum(LOG2_UPPER**k/factorial(k) for k in range(13)) > 2
    assert ORIGINS > 2**356
    assert (6*2**318)**2-4 > 2**641
    assert 3+6*2**357+2 < 2**360
    assert 32*(2**63)**8 == 2**509
    limit = 2**96
    threshold = 2**66
    assert threshold**2*2**509 == 2**641
    mass = (2*(1+66*LOG2_UPPER)+2)/threshold
    rounding = Fraction(limit**2, ORIGINS)
    large = 2*(Fraction(1, limit)+Fraction(2**180, ORIGINS))
    risk = SIZE*(mass+rounding+large)
    assert risk < Fraction(1, 2**32)
    print("exceptional panel probability upper bound", float(risk))


def arbitrary_basis(n):
    # A width-32 digit of either sign includes [-X,X]. Intersect its
    # support with the partner permutation and discard the fixed points.
    q, t = divmod(R, n)
    assert q >= 31
    eligible = n if q >= 32 else t
    triples = (2*eligible-n-2)//6
    x = 2**31-1
    assert 2*x*x < 2**63
    products = x*x//(1+31*LOG2_UPPER)+1
    count = 1+triples*(products**3-1)
    assert count > 2**186 > 4*Q**2
    return triples, count


def native_radius(n, r):
    q, t = divmod(r, n)
    g = gcd(n, r)
    assert n % 4 == g % 4 == 0 and t > g and q >= 2
    high_pairs = (t-g)//4
    low = 2**(q-1)-1
    high = 2*low+1
    return high+(high_pairs-1)*high**2+(n//4-high_pairs)*2*low**2


def physical():
    for width in (6, 8, 9, 10):
        n = width*2**19
        triples, general = arbitrary_basis(n)
        radius = native_radius(n, R)
        assert 2*radius+1 < 6*2**318
        native = (2*radius+1)**4
        supplement = ((native-1)//(Q*Q)).bit_length()
        assert Q*Q << (supplement-1) < native <= Q*Q << supplement
        budget = Fraction(18*184, width)
        if width == 10:
            assert native**5 > 2**1656 and supplement == 149
        if width == 9:
            assert supplement == 178 and budget == 368
        print("width, triples, general bits, native bits, supplement, budget",
              width, triples, bits_floor(general)/1000, bits_floor(native)/1000,
              supplement, float(budget))


def miniature(n, r):
    """Build interval sums directly and compare actual signed square coefficients."""
    site = n//2-1
    heights = [(j*r+n-1)//n for j in range(4*n+1)]
    bounds = [(1 << (heights[j+1]-heights[j]-1))-1 for j in range(2*n)]
    unit = max(bounds)
    radius = native_radius(n, r)
    groups = [[], []]
    for j in range(n):
        k = (site-j) % n
        if j < k:
            groups[(j+k)//n].append((j, k))
    anchors = []
    for wrap, pairs in enumerate(groups):
        covered = 0
        # Choose the two-wide pair for a unit anchor by actual digit sizes.
        pairs.sort(key=lambda pair: bounds[pair[0]]+bounds[pair[1]], reverse=True)
        for index, (j, k) in enumerate(pairs):
            weight = 1 << (heights[j]+heights[k]-heights[j+k])
            if not index:
                assert weight == 1 and bounds[j] == bounds[k] == unit
            anchor = bounds[j] if index else 1
            assert weight*anchor <= 2*covered+1
            covered += weight*anchor*bounds[k]
            anchors.append((j+wrap*n, k, anchor, 2*wrap))
        assert covered >= radius
    for signs in product((-1, 1), repeat=4):
        digits = [0]*(2*n)
        for j, k, anchor, column in anchors:
            digits[j] = anchor
            digits[k] = bounds[k]*signs[column]
            digits[k+n] = bounds[k+n]*signs[column+1]
        for column, sign in enumerate(signs):
            position = site+column*n
            value = 0
            for j, digit in enumerate(digits):
                k = position-j
                if 0 <= k < 2*n:
                    weight = 1 << (heights[j]+heights[k]-heights[position])
                    value += weight*digit*digits[k]
            assert value*sign >= 2*radius and value % 2 == 0


def controls():
    cases = 0
    for n in range(16, 65, 4):
        for t in range(4, n, 4):
            if t > gcd(n, t):
                miniature(n, 3*n+t)
                cases += 1
    # The two free coordinate intervals cannot cancel a larger change.
    for radius in range(1, 5):
        u = 2*radius+2
        outputs = {(b-u*a-d, c-a-u*d)
                   for a, b, c, d in product(range(-radius, radius+1), repeat=4)}
        assert len(outputs) == (2*radius+1)**4
    print("miniatures, signed corners, coefficient checks", cases, 16*cases, 64*cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    exceptional()
    physical()
    controls()

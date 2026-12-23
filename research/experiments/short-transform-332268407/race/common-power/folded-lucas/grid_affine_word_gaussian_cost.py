"""Representation checks for one fixed-parent Gaussian orbit."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz_poly

from grid_affine_word_gaussian_orbit import A, B, P, admissible


LOW = 166_096_347
HIGH = 2*LOW-57
SPAN = (HIGH-LOW)//4
G = P.bit_length()+6
STATES = 2*LOW
BLOCK = 64
BYTES_PER_YEAR = 320_000_000_000 * 31_557_600


def pair_check():
    """Eliminate t between two quadratic norms before taking the gcd."""
    shift = 72
    k = 1 << shift
    assert admissible(LOW) and admissible(LOW+shift)
    bound = (k-1)**2 * (P*(k+1)**2 - 4*A*A*k)
    t = pow(2, LOW, bound)
    left = (1+A*t)**2+(B*t)**2
    right = (1+A*k*t)**2+(B*k*t)**2
    assert gcd(bound, left, right) == 1
    assert 2*A+1 < 1 << 60 and LOW > 60
    offset = 4*LOW+2*shift
    bits = offset+(P*P).bit_length()
    assert bits == offset+((P+1)**2).bit_length() == 664_385_758
    print("Pair gcd and exact LCM bit length", 1, bits)
    return bits-1


def repeated_levels(limit):
    """Bit budget for the distinct valuation levels of order at most limit."""
    rows = isqrt(8*limit//G)
    cols = limit//(rows+1)
    assert (cols+1)*(rows+1) > limit
    a = 4*cols*(cols+1)
    b = G*rows*(rows+1)//2
    rectangle = (2*rows+1)*a+(2*cols+1)*(b+2*rows)
    return min(4*limit*(limit+1), rectangle)


def overlap_loss(span):
    """Sum repeated_levels(span//i), grouping equal quotients."""
    loss = 0
    i = 1
    while i <= span:
        limit = span//i
        last = span//limit
        loss += (last-i+1)*repeated_levels(limit)
        i = last+1
    return loss


def dyadic_examples():
    """Check the two slow local branches exactly in Q2(zeta_8)."""
    assert (A-1) % 2**45 == B % 2**45 == 0
    t = fmpz_poly([0, 1])
    modulus = (1+t)**4+1
    i = (1+t)**2

    def valuation4(element):
        # t = zeta_8 - 1 has valuation 1/4. Terms have distinct fractional parts.
        terms = map(int, (element % modulus).coeffs())
        return min((4*((c & -c).bit_length()-1)+j for j, c in enumerate(terms) if c),
                   default=float("inf"))

    distances = []
    for sign in (1, -1):
        unit = 1+sign*2*i
        for depth in (7, 9):
            x, z = 1+unit*t**depth, unit
            assert valuation4(unit*x-z) == depth
            for _ in range(8):
                x, z = (x-z)**2 % modulus, (-4*x*z) % modulus
            distance = max(valuation4(unit*x-z)-valuation4(z),
                           valuation4(z)-valuation4(x))
            assert distance >= 24
            distances.append(distance)
    print("Step 8 distance valuations, in quarters", distances)


def sizes(count, weight, degree):
    """Charge one dense coefficient in each disjoint block."""
    assert 0 < weight < 2**55
    assert 12*(3+2**54) > weight
    width = weight//12-29*degree-(degree+1).bit_length()-2
    assert width > 0
    years = (STATES//BLOCK)*width/(8*BYTES_PER_YEAR)
    print(count, weight, degree, width, round(years, 8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    pair = pair_check()
    dyadic_examples()
    assert LOW % 12 == 3
    assert overlap_loss(18) == sum(repeated_levels(18//i) for i in range(1, 19))
    loss = overlap_loss(SPAN)
    assert loss == 43_004_607_131_938
    base = 2*LOW+P.bit_length()-1
    assert (SPAN+1)*(base+4*SPAN) < 2**55
    print("Span, loss bound, disjoint blocks", SPAN, loss, STATES//BLOCK)
    print("Labels, lower log2 norm, degree limit, coefficient bits, write years")
    sizes(2, pair, 1)
    for count in (500_000, 1_000_000, 5_000_000):
        sizes(count, count*(base+4*(count-1))-loss, 2**35)
    print("CPU seconds", round(process_time()-started, 4))

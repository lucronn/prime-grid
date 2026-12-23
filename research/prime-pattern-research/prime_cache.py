"""Rational parity-sign and selection bounds on the physical first arm."""

from fractions import Fraction as F
from functools import cache
from math import comb, factorial, prod

from prime_cube_compact import (
    H, HEIGHT, INFLATE, SLOTS, density, marker_losses, prefix_data, primes_through,
)


N = SLOTS//2
DEGREE = 16
EPS = F(1, 2**24)
DENSITY_LOW = 1-F(1, 2**50)
SCALE = 10**55


def ceiling(x):
    return -(-x.numerator//x.denominator)


def setup():
    for row in prefix_data(primes_through(2**20)):
        pass
    low, high = density(row)
    assert row[:2] == (1048573, 1510927) and high == low*INFLATE
    assert H == 2*HEIGHT and H == 332192808
    for r in range(1, DEGREE+1):
        assert r**r <= (2**17*2**(r-1))**2
    assert 17+59 <= 76 and 200-76 >= 124
    assert 22+200-390 <= -168
    assert 29+25-123 < -68
    assert (1+F(1, 2**150))*(F(H, H-1)+F(1, 2**68))**16 < 1+EPS
    assert (1-F(1, 2**150))*(1-F(1, 2**68))**16 > DENSITY_LOW
    assert 2*83_047_000+30*26-HEIGHT-123 < -1700
    assert F(H, 83_047_000) < F("4.0001")
    log_hi = 28*F(".69315")
    singular = F("1.782")*(log_hi+1/(2*log_hi))/F("24.69")
    tail = F(H+77, 28*(2**28-1))
    assert singular/(1-tail) < F(3, 2)
    assert (H-258)*F(".69314")*high > F("24.69")
    ordinary = marker_losses(N, row[0], high)[0]
    assert ordinary < F(".00000043")
    assert 2*23**2 < 2**11
    return low


@cache
def deficit_price(d):
    # Product over nonsingleton groups with a total of d extra rows.
    if d == 0:
        return F(1)
    return max(factorial(j+1)*F("4.0001")**(j+1)*F(3, 2)**comb(j+1, 2)
               *deficit_price(d-j) for j in range(1, d+1))


def ternary_cap(n, copies, r, fixed):
    """Union over nonzero ternary dependencies, up to common sign."""
    total = n*copies
    repeat = F(comb(r, 2)*(copies-1), total-1)+F(fixed*r, n)
    size = r+fixed
    excess = F(0)
    for j in range(3, size+1):
        patterns = (2**j+2*(-1)**j)//3
        prob = F(patterns, 2**j)**(n.bit_length()-1)
        excess += comb(size, j)*(patterns//2)*prob
    return min(F(1), repeat+excess*F(total**r, prod(total-i for i in range(r))))


@cache
def rank_tails(n, copies, fixed, refine, degree):
    """Dominate Pr(deficit >= d) after each draw, with an optional fixed row."""
    total = n*copies
    tables = [(F(1),)]
    for i in range(degree):
        prev = (*tables[-1], F(0))
        curr = [F(1)]
        for d in range(1, i+2):
            # A change across threshold d requires prior deficit d-1.
            t = i+fixed-(d-1)
            cap = min(total, copies*2**(t-1)) if t else 0
            hit = F(max(0, cap-i), total-i)
            curr.append(prev[d]+(prev[d-1]-prev[d])*hit)
        if refine:
            curr[1] = min(curr[1], ternary_cap(n, copies, i+1, fixed))
        for j in range(2, len(curr)):
            curr[j] = min(curr[j], curr[j-1])
        tables.append(tuple(curr))
    return tables


def scaled_bounds(low, copies, fixed, refine):
    """Outward rounding of the weighted binomial moments in common units."""
    degree = DEGREE-fixed
    total = N*copies
    table = rank_tails(N, copies, fixed, refine, degree)
    terms = []
    for j, tails in enumerate(table):
        r = j+fixed
        bad = tails[1] if j else 0
        factor = 1+sum(tails[d]*(deficit_price(d)-deficit_price(d-1))
                       for d in range(1, j+1))
        main = comb(total, j)*(2*low)**j
        left = main*(1-bad)*DENSITY_LOW
        right = main*factor*(1+EPS)*INFLATE**r
        if not r:
            left = right = F(1)
        terms.append((int(left*SCALE), ceiling(right*SCALE)))
    return terms


def sign_interval(low, copies, fixed, refine):
    if not copies:
        return (DENSITY_LOW, (1+EPS)*INFLATE) if fixed else (F(1), F(1))
    terms = scaled_bounds(low, copies, fixed, refine)
    # With a distinguished prime the normalization uses its nominal density.
    cap = ceiling(SCALE*(1+EPS)*INFLATE) if fixed else SCALE
    lower, upper = -cap, cap
    a = b = 0
    for j, (lo, hi) in enumerate(terms):
        if j % 2:
            a -= hi
            b -= lo
            lower = max(lower, a)
        else:
            a += lo
            b += hi
            upper = min(upper, b)
    assert lower <= upper
    return F(lower, SCALE), F(upper, SCALE)


def transfer(bits):
    return 22*F("1.415")*2**(bits//2)*F(1, 2**42)*(F("1.415") if bits % 2 else 1)


def margins(signs, depth):
    """Each observed response pattern has its own conditional numerator."""
    output = []
    for minus in range(depth+1):
        bound = F(0)
        for j in range(depth+1):
            negative = sum(comb(minus, i)*comb(depth-minus, j-i)
                           for i in range(1, j+1, 2))
            lo, hi = signs[j+1]
            bound += (comb(depth, j)-negative)*lo-negative*hi
        output.append(bound/2**depth)
    return output


def selection(low, signs, depth, bits):
    upper = signs[0][1]
    for j in range(1, depth+1):
        lo, hi = signs[j]
        upper += comb(depth, j)*(hi-lo)/2
    # Center against the complementary list. The full-list contribution
    # cancels at the last included reply in each nonempty Walsh term.
    per_leaf = F(".84")*transfer(bits)
    return N*low*upper+(2**depth-1)*(per_leaf+F(".00000043"))+F(1, 2**35)


def rms_check(low):
    # After splitting off one of 22 free shifts, the fixed candidate list can
    # contain two occurrences of a projected vertex (one in each full arm).
    h = low*INFLATE*(1+EPS)
    same = N*F("48.02")*h**2
    delta = F("1.415")*2**29*F("1.415")/2**42
    pair = N*(N-1)*(2*h*h-(low*DENSITY_LOW)**2+F(2, 2**84)*2**30*h)
    near = N*2*(21+comb(21, 2))*delta*h
    rms2 = N*h+same+pair+near
    assert rms2 < F(".84")**2
    print("list mean square cap", float(rms2))


def report():
    low = setup()
    rms_check(low)
    for refined in (False, True):
        signs = [sign_interval(low, k, 0, refined) for k in range(8)]
        marked = [sign_interval(low, k, 1, refined) for k in range(7)]
        print("ternary union refinement", refined)
        for j in range(1, 8):
            print("copies, ordinary prime sign, weighted", j,
                  *(f"{float(x):.9f}" for x in (*signs[j], *(marked[j] if j <= 6 else ()))))
        for depth in range(1, 7):
            vals = margins(signs, depth)
            margin = min(vals)-2*(depth+1)*F(".00000043")-F(1, 2**35)
            bits = max((b for b in range(60) if margin > transfer(b)), default=None)
            passes = max((b for b in range(60) if selection(low, marked, depth, b) < F(1, 2)),
                         default=None)
            print("depth, smallest margin, passing bits predictor and selection, selection 0/48/56",
                  depth, float(margin), bits, passes,
                  *(f"{float(selection(low, marked, depth, b)):.9f}" for b in (0, 48, 56)))
        print("two and three leaf margins before ordinary and transfer")
        for d in (2, 3):
            print(d, *map(float, margins(signs, d)))
    print("transfer 0/48/56/59", *[float(transfer(b)) for b in (0, 48, 56, 59)])


if __name__ == "__main__":
    report()

"""Simultaneous costs of all complete rectangle settings on a uniform start."""

from collections import Counter
from cmath import exp, pi
from math import gcd, isqrt, prod

from gfn_theta_line_circle_floor import represented
from gfn_theta_line_circle_rectangle import box


def rows(modulus, n):
    squares = {v*v % modulus for v in range(modulus)}
    return [[u for u in range(modulus) if (2*u*u-n*d) % modulus in squares]
            for d in range(modulus)]


def fourier_checks():
    shifts = composite = singular = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        size = (p+1)//2
        for n in (1, 2, p-1):
            table = rows(p, n)
            correlation = Counter((u-v) % p for row in table for u in row for v in row)
            assert correlation[0] == p*size
            for x in range(1, p):
                assert correlation[x] == size**2
            assert 4*(correlation[0]-correlation[1]) == p*p-1
            shifts += p
    for factors in ((5, 7), (5, 11), (7, 11)):
        modulus = prod(factors)
        roots = [exp(2j*pi*j/modulus) for j in range(modulus)]
        for n in (1, 2, factors[0]):
            table = rows(modulus, n)
            for h in range(modulus):
                observed = sum(abs(sum(roots[h*u % modulus] for u in row))**2 for row in table)
                expected = 1
                for p in factors:
                    size = (p+1)//2
                    expected *= (p*size+(p-1)*size**2 if h % p == 0 else (p*p-1)//4)
                if gcd(n, modulus) == 1:
                    assert abs(observed-expected) < 1e-6
                    g = gcd(h, modulus)
                    assert expected*4**len(factors) <= modulus**2*g*4**sum(g % p == 0 for p in factors)
                    composite += 1
                else:
                    singular += abs(observed-expected) > 1e-6
    assert singular
    print("Local shifts, composite frequencies, singular failures", shifts, composite, singular)


def resonances():
    """Count both axes exactly by squaring the nonnegative difference bound."""
    totals = Counter()
    for width in (2, 4, 8, 11):
        size = width**2
        for h, k in ((1, 1), (1, 3), (2, 3), (5, 2), (4, 6)):
            left = [h*h*d for d in range(1, size+1)]
            right = [k*k*d for d in range(1, size+1)]
            ties = len(set(left) & set(right))
            totals["ties"] += ties
            totals["ties_off_diagonal"] += ties if h != k else 0
            for scale in (1, 4, 16, 64, 256, 1024):
                columns = [0]*size
                pairs = 0
                for a in left:
                    row = 0
                    for j, b in enumerate(right):
                        term = (a+b)*scale**2-size
                        if term <= 0 or term**2 <= 4*a*b*scale**4:
                            columns[j] += 1
                            row += 1
                    assert (row-1)*scale <= 4*size
                    pairs += row
                assert (max(columns)-1)*scale <= 4*size
                assert pairs >= ties
                if scale > 4*size*max(h, k):
                    assert pairs == ties
                totals["rows_and_columns"] += 2*size
                totals["needs_one"] += pairs > 0 and scale > 4*size
    assert totals["ties_off_diagonal"] and totals["needs_one"]
    print("Resonance tests", dict(totals))


def intermediate_orders():
    totals = Counter()
    full_modulus = 5*7*11*13
    full_squares = {j*j % full_modulus for j in range(full_modulus)}
    for width in (1, 2, 4, 8, 16, 32):
        degrees = represented(width)
        for w in (1, 7, 31):
            for k in (1, 4, 7):
                n = 1+(35 << 34)*w*k
                scale = 512*width**3
                length = isqrt(n)//scale
                for order in range(width, 2*width):
                    u, v = box(n, order)
                    for d in degrees:
                        room = min(2*u*u-d*n, v*v)
                        slack = room*scale**2-2*n
                        assert slack > 0 and slack**2 >= 8*d*n*n*scale**2
                        totals["intervals"] += 1
                for d in degrees:
                    low = isqrt((d*n-1)//2)+1
                    high = isqrt(d*n//2)+length
                    previous = None
                    for prime in (5, 7, 11, 13):
                        squares = {v*v % prime for v in range(prime)}
                        values = range(low, high+1) if previous is None else previous
                        passed = {u for u in values if (2*u*u-d*n) % prime in squares}
                        if previous is not None:
                            totals["lost"] += len(previous)-len(passed)
                        previous = passed
                    assert previous == {u for u in range(low, high+1)
                                        if (2*u*u-d*n) % full_modulus in full_squares}
                    totals["passes"] += len(previous)
                    totals["empty"] += not previous
    assert totals["lost"] and totals["passes"] and totals["empty"]
    print("All orders in dyadic bins", dict(totals))


def bounds():
    q, q1 = 292_992, 2_900_000
    count, maximum = 2_063_687+q, 2_063_687+q1
    b0, b1 = 54_579_899, 28_000_000
    m_lo, m_hi = 55_758_314, 55_852_000
    q_hi = 101*295_000//4
    assert (2**23-q1) == 5_488_608 and maximum+1 < 2**24
    assert 2*b1 > m_hi and 166_096_395-3*b0-m_hi > -53_500_000
    assert count < 1536**2
    # The joint derivative and progression length bounds retain Q in both terms.
    lower = 2*(2+224_000_000+48_402_916)-3*332_192_835
    upper = 2*(4+224_000_000+m_hi+50+b0)-3*332_192_808
    assert lower > -2*225_886_340 and upper < -2*163_850_000
    height = 54_000_000
    assert 6*2+height+1-163_850_000 < -2*54_900_000
    assert 6*2-2*171_699_999+225_886_340+q_hi-b1 < -2*68_000_000
    assert 1+height+256*(8+53_500_000-height) < -10_000_000
    assert 2*b1 > 54_900_000+10 and 68_000_000 > 54_900_000+10
    # Two signs, a relaxed product cost of 10,000 bits, at most two full periods.
    exponent = -54_899_998+2*(height+1+10_000)+206-m_lo
    assert exponent+4+23+26 < -2_000_000
    margins = {
        "queries": 2*b0-91,
        "prefix": 48_402_916+25*q1-maximum-12,
        "long": 166_096_395-b1-maximum-104,
        "lists": 2*m_lo-count-104,
        "short": 166_096_395-b0-count-91-12-9,
    }
    assert 166_096_395-3*b1 > 2*b1
    assert min(margins.values()) > 109_159_700
    print("Second moment log bound, indexed floors", exponent, margins)


if __name__ == "__main__":
    fourier_checks()
    resonances()
    intermediate_orders()
    bounds()

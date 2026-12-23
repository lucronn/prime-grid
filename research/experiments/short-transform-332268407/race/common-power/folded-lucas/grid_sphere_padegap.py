"""Check the class period, Lucas multipliers and asymmetric dyadic Padé gap."""
from fractions import Fraction
from math import comb, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_translate_family import B, E, J, R


PERIOD = E-2
SMALL_K = 5_000_000
MIN_SIZE = 10_000_000
HEIGHT = 49_500
TARGET = Fraction(4988, 10_000)


def constants():
    """Check uniform inequalities for every size S >= 10 million."""
    assert (R, B, J, E, PERIOD) == (166_096_393, 27, 189_812_531, 332_192_841, 332_192_839)
    assert PERIOD == 11*2389*12641 and PERIOD//11 < R
    assert all(fmpz(p).is_prime() for p in (11, 2389, 12641))
    assert R % 2 and J*J < 1 << 55
    # Pair indices with the closest odd squares below and above 2^53.
    closest = isqrt(1 << 53)
    gap = (1 << 53)-closest**2
    assert closest == 94_906_265 and closest % 12 == 5
    assert gap == 118_490_767 and (closest+2)**2-(1 << 53) > gap
    assert (gap-1)**3 > 1 << 80 and R > 30
    assert (3*PERIOD+2)-6*R-81 == 80
    assert J+1+(1 << 25) < 1 << 28
    assert 28*(SMALL_K-1) < R-1
    assert 3*(3*R-1) > 4*PERIOD+2 and 3*R > PERIOD
    assert SMALL_K*PERIOD+2 > R*MIN_SIZE
    assert 2*J*(1 << 29)+(1 << 55) < 1 << 58

    # h=floor(148 S/10^6), n=floor(499550 S/10^6).
    shift = Fraction(148, 10**6)
    q_degree = Fraction(499550, 10**6)
    rounding = Fraction(1, MIN_SIZE)
    assert q_degree-rounding > Fraction(499, 1000)
    assert 2+3*shift-q_degree < Fraction(1501, 1000)  # (m+L)/S
    assert 4*MIN_SIZE < 2**26 and MIN_SIZE//1000 > 26
    room = HEIGHT*(shift-2*rounding)
    needed = Fraction(29, 2)*(Fraction(1501, 2000)-Fraction(499, 1000)**2) + Fraction(1, 2000)
    assert room > needed
    assert shift < Fraction(1, 1000)
    assert 61+1+58*shift < 63 and 31+61*shift < 63
    cost = Fraction(HEIGHT+100, R)
    first = 1+3*shift-q_degree+TARGET+cost
    second = q_degree+shift+Fraction(1, 2)+cost
    limit = Fraction(999997, 10**6)
    assert max(first, second) < limit and (1-limit)*MIN_SIZE > 2
    print("Nearest eligible j, cubic gap coefficient", closest, gap)
    print("Counting capacity and requirement per S²", room, needed)
    print("Size exponents divided by rS, upper threshold", float(first), float(second), float(limit))


def lucas(t, q, k):
    """Return trace and imaginary multiplier of the k-th power."""
    x, y, a, b = 2, t, 0, 1
    for _ in range(1, k):
        x, y = y, t*y-q*x
        a, b = b, t*b-q*a
    return y, b


def labels(r, b):
    for j in range(-isqrt(2 << (2*b)), isqrt(2 << (2*b))+1):
        t = 1+(j << r)
        if j % 2 and t % 3:
            yield j, t


def direct_collisions():
    """Brute force every square multiplier through the third period."""
    samples = composite_kernels = checked = matches = 0
    for r, b in ((4, 1), (5, 2), (6, 2), (7, 1)):
        period = 2*r+2*b-1
        for j, t in labels(r, b):
            samples += 1
            n = (4 << period)-t*t
            d = 1
            for p, exponent in fmpz(n).factor():
                if exponent % 2:
                    d *= int(p)
            assert d % 8 == 7 and d*isqrt(n//d)**2 == n
            composite_kernels += not fmpz(d).is_prime()
            # Primitive norm 2^a iff x²+d y²=2^(a+2) for odd coordinates.
            for a in range(1, period+1):
                if period % a:
                    continue
                represented = False
                for y in range(1, isqrt((4 << a)//d)+1, 2):
                    rem = (4 << a)-d*y*y
                    represented |= isqrt(rem)**2 == rem
                assert represented == (a == period)
            for f in range(3, 3*period+3):
                expected = set()
                if (f-2) % period == 0:
                    u, v = lucas(t, 1 << period, (f-2)//period)
                    expected.add((abs(u), abs(v)))
                actual = set()
                for v in range(1, isqrt(((1 << f)-1)//n)+1, 2):
                    rem = (1 << f)-n*v*v
                    u = isqrt(rem)
                    if u*u == rem:
                        actual.add((u, v))
                    checked += 1
                assert actual == expected, (r, b, j, f, actual, expected)
                for u, v in actual:
                    s = isqrt(n//d)
                    y = v*s
                    w = s if (u*s-y*t) % 4 == 0 else -s
                    divisor = 1 << (period+1)
                    a, rem = divmod(u*t+d*y*w, divisor)
                    c, rem2 = divmod(y*t-u*w, divisor)
                    assert rem == rem2 == 0 and a*a+d*c*c == 1 << (f-period)
                    if f > period+2:
                        assert a % 2 == c % 2 == 1
                    else:
                        assert abs(a) == 2 and c == 0
                matches += len(actual)
    assert composite_kernels > 0
    print("Reduced labels, composite kernels, multipliers checked, matches",
          samples, composite_kernels, checked, matches)


def square_series(linear, quadratic, count):
    """Exact square root with constant one by repeated coefficient comparison."""
    result = [1]
    for k in range(1, count):
        wanted = linear if k == 1 else quadratic if k == 2 else 0
        rest = wanted-sum(result[i]*result[k-i] for i in range(1, k))
        assert rest % 2 == 0
        result.append(rest//2)
    return result


def approximant(series, m, n, order, t):
    """Build a reduced control and force the first determinant to vanish at t."""
    # Reserve one degree on each side for a common factor X-t.
    system = fmpz_mat([[series[k-i] for i in range(n)] for k in range(m, order)])
    columns, dimension = system.nullspace()
    assert dimension > 0
    base = [int(columns[i, 0]) for i in range(n)]
    q = [a-t*b for a, b in zip([0]+base, base+[0], strict=True)]
    product = [sum(q[i]*series[k-i] for i in range(min(k, n)+1))
               for k in range(order)]
    assert any(q) and any(product) and not any(product[m+1:])
    return product[:m+1], q


def translated(poly, point, k):
    return sum(comb(i, k)*a*point**(i-k) for i, a in enumerate(poly) if i >= k)


def derivative_checks():
    """Test the nonzero derivative and each congruence on actual Lucas powers."""
    cases = checks = 0
    worst = 0
    for r, b in ((9, 2), (12, 3), (15, 3)):
        t = 1 << r
        period = 2*r+2*b-1
        for j, z in labels(r, b):
            a = j*j-(2 << (2*b))
            value = 1+2*j*t+a*t*t
            slope = 2*j+2*a*t
            for power in (4, 5, 7, 11):
                f = power*period+2
                u, v = lucas(z, 1 << period, power)
                assert u*u-value*v*v == 1 << f
                s = (f+r-1)//r
                h = 5
                order = s+h
                n = s//2
                m = s+2*h-3-n
                series = square_series(2*j, a, order)
                p, q = approximant(series, m, n, order, t)
                sign = sum(c*t**i for i, c in enumerate(series))
                modulus = 1 << (f-1)
                if (sign*v-u) % modulus:
                    u = -u
                assert (sign*v-u) % modulus == 0
                # sqrt(G(T+4G(T)Y)/G(T)) has integral coefficients.
                jets = square_series(4*slope, 16*a*value, h+1)
                determinants = []
                for k in range(h+1):
                    first = (4*value)**k*translated(p, t, k)
                    second = sum((4*value)**i*translated(q, t, i)*jets[k-i]
                                 for i in range(k+1))
                    delta = first*v-second*u
                    assert delta % modulus == 0
                    determinants.append(delta)
                    checks += 1
                assert determinants[0] == 0 and any(determinants)
                worst = max(worst, next(i for i, d in enumerate(determinants) if d))
                cases += 1
    print("Forced-zero controls, derivative congruences, last first hit", cases, checks, worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    constants()
    direct_collisions()
    derivative_checks()
    print("CPU seconds", process_time()-start)

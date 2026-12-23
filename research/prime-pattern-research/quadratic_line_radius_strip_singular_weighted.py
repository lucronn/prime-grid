"""First-prime Selberg bounds and exact signed Riesel row controls."""

from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb
from operator import xor

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, mark, trace_ladder
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_singular_twist import signed, timing
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, pairs, trial
from theta_decode import Field, locator

EPS = F(1, 2**120)
LOG_LO, LOG_HI = log_interval(3)
RIESEL_A = 110_730_944
GRID = 10**16


def schedule(n, rows, mode, bits, height, level, k=None):
    y = 1 << bits
    if k is None:
        lower, upper = 332_192_809, 332_192_831
        assert 2*n-2 < y
        extra = F(1)
    else:
        lower, upper = 332_192_807, 332_192_829
        counts, _ = prime_quotients(bits)
        wheel = sum(j*(counts[1 << j]-counts[1 << (j-1)]) for j in range(3, bits+1))
        assert lower-RIESEL_A-2-wheel-1 >= height
        assert upper <= 3*RIESEL_A-2 and k >= RIESEL_A
        assert 8*n*3 > 2**(lower+1-k)
        assert 3*(2*n-1)**2+2**(lower+1-k) < 2**(upper-k)
        assert 2*n < y*y
        extra = F(y+1, y)**2
        print("Wheel count and bit cap", counts[y]-2, wheel)
    assert 2*level+(upper+1)//2+120+30 < height
    assert upper*LOG_HI < 2**28
    assert height > (upper+1)//2+60+120+30
    delta = 1/(2*(bits*LOG_LO)**2)
    low = F("1.781")*bits*(1-delta)/upper
    high = F("1.782")*bits*(1+delta)/upper
    rho = extra*F(upper**2, lower*level)
    assert low > F(1, 2**24)
    tail = F(4, bits*y)+F(1, y*y-1)
    debit = n*(high*upper/(lower-120)*tail+F(1, 2**60)+2*EPS)+F(1, 2**128)
    triple = F(0)
    if mode == "adaptive":
        ordinary = 110_670_000
        assert 2*ordinary+4*27+120 < height
        cap = 6*(high*upper*extra**3/ordinary)**3+EPS
        triple = F(comb(n, 2), 3)*cap
    print("Mode, n, rho, debit, triple", mode, n, float(rho), float(debit), float(triple))
    continuation = F(0)
    for step in range(1, rows+1):
        assert 0 <= continuation <= F(1, 2)
        linear, pair = F(1), F(n*(n-1), 2)
        if mode == "odd":
            pair *= 2
        elif mode == "colors":
            assert n % 3 == 0
            pair += 3*comb(n//3, 2)
        elif mode == "adaptive":
            s = continuation/(1-continuation)
            linear, pair = (6+s)/8, pair*(2+s)/4
        g = min(linear*n*(1-EPS)*x-pair*(rho*x*x+EPS) for x in (low, high))
        reward = continuation+(1-continuation)*g-triple
        continuation = F(int(reward*GRID), GRID)
        if step >= rows-1:
            net = continuation-step*debit
            print("Rows, floor", step, int(net*10**12)/10**12)
            assert (net > F(1, 2)) == (step == rows)
    extra_probes = {"odd": 1, "colors": 3, "wide": 2, "adaptive": 2}[mode]
    if k is None:
        timing(rows, n, extra_probes)
        return
    prefix, end = upper-RIESEL_A-1, RIESEL_A-2
    for cost in (F(0), F(1, 1000)):
        both = 2*SQUARE*(2*prefix+end)+cost*(8*prefix+3*end)
        count = rows+extra_probes
        free = 290*86400-both-F(count*n, 1000)
        print("Proof days, acquisition seconds, per probe", float(both/86400), int(free), free//count)


class SignedField(Field):
    def __init__(self, degree):
        self.degree = degree
        self.order = 2**degree-1
        self.modulus = 2**degree + {19: 0x27, 20: 0x9}[degree]
        factors = (self.order,) if degree == 19 else (3, 5, 11, 31, 41)
        assert all(trial(p) for p in factors)
        remaining = self.order
        assert self.mul(2, self.power(2, self.order-1)) == 1
        for p in factors:
            assert self.power(2, self.order//p) != 1
            while remaining % p == 0:
                remaining //= p
        assert remaining == 1


def tags(field, n):
    return [field.power(2, (signed(2*i+1)-1)//4) for i in range(n)]


def controls(field):
    domain = tags(field, 8)
    words = {x: [1, x, field.power(x, 3), field.power(x, 5)] for x in domain}
    decodes = 0
    for k in range(4):
        for chosen in combinations(domain, k):
            moments = [reduce(xor, (words[x][j] for x in chosen), 0) for j in (1, 2, 3)]
            polynomial = locator(field, moments)
            roots = []
            for x in domain:
                val = 0
                for c in reversed(polynomial):
                    val = field.mul(x, val) ^ c
                if not val:
                    roots.append(x)
            assert tuple(roots) == chosen
            decodes += 1
    print("Degree, full order, small decodes", field.degree, field.order, decodes)
    for heights in ((6, 7), (8, 9)):
        centers = primes = flags = 0
        for a in heights:
            D = 1 << a
            B = 3*D
            X = 16*B
            largest = 49*B+X
            assert largest < D**3//4
            euler = euler_product(largest//24, (1, 2, 4))
            regular = euler_product(largest//24, (1, 2, 4, D, 2*D))
            for A in range(49*B+X//2+D-1, largest, D):
                if A % 3 != 1 or (A-2*B) % 5:
                    continue
                assert A-81*B < 0
                centers += 1
                direct = [0]*4
                for i in range(4):
                    label = A-B*(2*i+1)**2
                    assert label % 24 == 7 and label % 5
                    prime, t = trial(label), (label+1)//D
                    assert (not half_ladder(a, t, label) and gap(a, t)) == prime
                    assert (not trace_ladder(a, t, label) and gap(a, t)) == prime
                    flag = mark(label)
                    assert flag == pairs(label) % 2 and (flag or not prime)
                    primes += prime
                    flags += flag
                    if flag:
                        direct = [x ^ y for x, y in zip(direct, words[domain[i]])]
                top = (A-B-7)//24
                coeffs = [0]*4
                for j in range(-4, 5):
                    index = top-D*j*(2*j+1)
                    if index >= 0 and (euler >> index) & 1:
                        word = [field.power(2, j*b) for b in (0, 1, 3, 5)]
                        coeffs = [x ^ y for x, y in zip(coeffs, word)]
                assert direct == coeffs and direct[0] == (regular >> top) & 1
        assert centers >= 2
        print("Heights, centers, labels, marks, primes, words",
              heights, centers, 4*centers, flags, primes, 4*centers)


if __name__ == "__main__":
    schedule(2**18, 39, "odd", 19, 220_686_900, 27_295_000)
    schedule(510_000, 19, "wide", 20, 219_801_000, 26_850_000)
    schedule(382_500, 26, "colors", 20, 219_801_000, 26_850_000)
    schedule(485_000, 33, "odd", 16, 221_360_000, 27_631_500, 332_192_785)
    schedule(1_000_000, 17, "wide", 16, 221_360_000, 27_631_500, 332_192_784)
    schedule(1_048_500, 16, "adaptive", 16, 221_360_000, 27_631_500, 332_192_784)
    for degree in (19, 20):
        controls(SignedField(degree))

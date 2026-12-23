"""Forced interlacing, polynomial cancellation, and the residue-class margin."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import comb, gcd
from operator import xor

from primitive import divide
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    A, EPS, FALSE, HIGH, L, LOG_HI, SQUARE, START, STRIDE, V_HI, Y,
)
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import pairs, trial
from theta_check import shift_power
from theta_decode import Field, poly_gcd


TUNED, DYADIC = 3_730_208, 2**22


def lower_rate(upper):
    return 1/(V_HI*upper*LOG_HI)-EPS


def geometry(r, n):
    last = r*n-1
    upper = L+(1+2*last).bit_length()
    cap = A+2+48_574_161
    assert 1+2*last < 2**(upper-L)
    assert upper <= 3*A-2 and upper*LOG_HI < 2**28
    assert (upper+1)//2+30+300 < STRIDE
    assert STRIDE+last.bit_length()+300 < START
    assert cap+START+300 < L and cap+last.bit_length() < L
    assert last < Y**2
    prefix, tail = upper-A-1, A-2
    squares = 2*prefix+tail
    free = 290*86400-2*squares*SQUARE-F(2*n, 1000)
    extra = F(8*prefix+3*tail, 1000)
    print("Classes, visits, upper, squares, fused/separate seconds",
          r, 2*n, upper, squares, int(free), int(free-extra))
    return upper


def display(value):
    return int(value*10**15)/10**15


def simple(r, n):
    upper = geometry(r, n)
    assert r*n <= Y
    low = lower_rate(upper)
    visits = 2*n
    error = max(abs(1-visits*low), abs(1-visits*HIGH))
    gain = visits*low**2/2
    debit = visits*FALSE+visits**2*EPS
    bound = F(1, 2)+gain-error**2/2-debit
    print("Diagonal, mean loss, debit, floor", float(gain), float(error**2/2),
          float(debit), display(bound))
    assert (bound > F(1, 2)) == (n == TUNED)


def many(r):
    n = DYADIC
    upper = geometry(r, n)
    assert Y < r*n < 2**26+1
    low = lower_rate(upper)
    pair = (1+F(1, Y))*HIGH**2+EPS
    arms = comb(r, 2)
    mean = r*n*low
    within = r*comb(n, 2)*pair
    across = arms*n*n*pair
    basic = ((r-1)*(mean-within)-across)/arms
    slack = (2*within-2-(2*(within+across)-17*mean+81)/9)/arms
    debit = 2*n*FALSE+F(arms, 2**128)
    net = basic+slack-debit
    print("Classes, basic, slack at moment endpoints, debit, net",
          r, float(basic), float(slack), float(debit), display(net))
    assert (net > F(1, 2)) == (r == 13)
    if r == 13:
        assert net > F(".504")


def surplus(k):
    return int(1 <= k <= 2)-k+comb(k, 2)


def count_check():
    for i in range(4, 101):
        assert 3*surplus(i) >= comb(i, 2)
        for j in range(101):
            extra = 2*comb(j, 2) if j <= 3 else 0
            assert surplus(i+j) >= surplus(i)+surplus(j)+extra
    checked = stronger_fails = 0
    exceptions = set()
    for r in (12, 13):
        for row in combinations_with_replacement(range(5), r):
            total = sum(row)
            within = sum(comb(k, 2) for k in row)
            slack = sum(surplus(i+j) for i, j in combinations(row, 2))
            deficit = 2*(within-1)-slack
            if deficit > 0:
                exceptions.add((total, deficit))
            assert 9*deficit <= (total-9)**2
            stronger_fails += 10*deficit > (total-9)**2
            checked += 1
    assert exceptions == {(3, 4), (4, 2), (5, 1), (6, 1)} and stronger_fails
    print("Count vectors, exceptions, stronger failures", checked, sorted(exceptions), stronger_fails)


class Circle(Field):
    def __init__(self, degree):
        self.degree = degree
        self.order = (1 << degree)-1
        proper = [degree//p for p in range(2, degree+1) if degree % p == 0 and trial(p)]
        for low in range(3, 1024, 2):
            if shift_power(degree, low, 1 << degree) != 2:
                continue
            self.modulus = (1 << degree)+low
            for d in proper:
                a, b = self.modulus, shift_power(degree, low, 1 << d) ^ 2
                while b:
                    a, b = b, divide(a, b)[1]
                if a != 1:
                    break
            else:
                return
        raise AssertionError("No field modulus found")


def literal_gcd():
    f = Field(8)
    alpha = f.generator(17)
    tried = cancelled = 0
    for r in (*range(2, 10), 17):
        bottom = [1]+[0]*(r-1)+[alpha]
        for d in range(1, r):
            g = gcd(r, d)
            for c in range(17):
                top = [1]+[0]*(d-1)+[f.power(alpha, c)]
                actual = len(poly_gcd(f, top, bottom))-1
                assert actual == (g if (r//g*c-d//g) % 17 == 0 else 0)
                if r == 2 and c == 1:
                    assert not actual
                tried += 1
                cancelled += bool(actual)
    print("Literal small gcds and nontrivial ones", tried, cancelled)


def endpoints(f, r, n):
    order = (1 << (f.degree//2))+1
    assert gcd(order, r) == 1 and order > r*n
    beta = f.generator(order)
    alpha = f.power(beta, r)
    basis = artin_schreier_basis(f)
    tested = 0
    for delta in range(1, r):
        c = delta*pow(r, -1, order) % order
        assert n <= c <= order-n and f.power(alpha, c) == f.power(beta, delta)
        tags = [f.power(alpha, j) for j in (0, n-1, c, c+n-1)]
        for k in (1, 2):
            for selected in combinations(tags, k):
                assert decode(f, basis, reduce(xor, selected, 0)) == set(selected)
                tested += 1
    print("Classes, modulus, beta, alpha, endpoint decodes",
          r, hex(f.modulus), hex(beta), hex(alpha), tested)


def cancelled(flags, f, beta, r, delta):
    # Substitute z = beta*q for the reduced denominator. Both residual
    # polynomials are sums of consecutive powers of z^g.
    g = gcd(r, delta)
    source = [f.power(beta, -i) if b else 0 for i, b in enumerate(flags)]
    out = []
    for i in range(len(flags)):
        value = reduce(xor, (source[i-j] for j in range(0, min(i+1, delta), g)), 0)
        for j in range(g, min(i+1, r), g):
            value ^= out[i-j]
        out.append(value)
    return f.mul(out[-1], f.power(beta, len(flags)-1))


def miniature(heights):
    f = Circle(16)
    beta = f.generator(257)
    basis = artin_schreier_basis(f)
    stats = Counter()
    n = 2
    for a in heights:
        D = 2**a
        m = 15*D
        C = D*(2*pow(D, -1, 15) % 15)-1
        series = euler_product((C+76*m-7)//24, (1, 2, 4))
        seen = {}
        for b in range(2):
            step = (2+b)*m
            conditional = []
            for u in range(2):
                first = C+u*m
                assert first < step
                labels = [first+i*step for i in range(13*n)]
                flags = [(series >> ((N-7)//24)) & 1 for N in labels]
                for N, flag in zip(labels, flags):
                    assert 1 < N < D**3//4 and N % 24 == 7 and N % 5 == 1
                    assert flag == pairs(N) % 2
                    if N not in seen:
                        k = (N+1)//D
                        verdict = trial(N)
                        assert (not half_ladder(a, k, N) and gap(a, k)) == verdict
                        assert (not trace_ladder(a, k, N) and gap(a, k)) == verdict
                        assert not verdict or flag
                        seen[N] = verdict
                        stats["primes"] += verdict
                        stats["extras"] += flag and not verdict
                conditional.append(tuple(any(seen[N] for N in labels[j:2*n:2]) for j in range(2)))
                for r in (2, 3, 13):
                    alpha = f.power(beta, r)
                    for p, q in combinations(range(r), 2):
                        top = q+r*(n-1)
                        delta = q-p
                        scale = f.power(beta, delta)
                        raw = 0
                        for i in range(q, top+1, r):
                            raw = f.mul(alpha, raw) ^ flags[i] ^ (scale if flags[i-delta] else 0)
                        tags = [f.power(beta, top-j) for j in range(top+1)
                                if j % r in (p, q) and pairs(labels[j]) % 2]
                        word = cancelled(flags[:top+1], f, beta, r, delta)
                        assert word == raw == reduce(xor, tags, 0)
                        if len(tags) <= 2:
                            assert decode(f, basis, word) == set(tags)
                            stats["decodes"] += 1
                        stats["answers"] += 1
                        stats["visits"] += 2*n
            x, y = zip(*conditional)
            stats["fixed strides"] += 1
            stats["dependent"] += 2*sum(i*j for i, j in conditional) != sum(x)*sum(y)
        stats["distinct labels"] += len(seen)
    print("Heights and census", heights, dict(stats))


if __name__ == "__main__":
    for r, n in ((2, TUNED), (2, DYADIC), (3, TUNED)):
        simple(r, n)
    many(12)
    many(13)
    count_check()
    literal_gcd()
    endpoints(Circle48(), 2, TUNED)
    endpoints(Circle48(), 3, TUNED)
    endpoints(Circle(52), 13, DYADIC)
    miniature((9, 11))
    miniature((13, 15))

"""Matched binary sections and checks on integer, centered and dual tuples."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddmass import form
from quadratic_line_radius_strip_singular_grid_cmspinoddraw import coefficients, terms


def centered(x, m):
    return (x + m//2) % m - m//2


def inverse(m):
    by_output = {}
    for a in range(1, m, 4):
        for c in range(m):
            q, x = (a*a + 2*c*c) % (2*m), a*c % m
            assert (q - 1 - 2*x*x) % 8 == 0 and (q, x) not in by_output
            by_output[q, x] = centered(a, m), centered(c, m)
    assert len(by_output) == m*m//4
    return by_output


def matched(table, m, first, second):
    inv = pow(5, -1, 2*m)
    for (q, x), (a, c) in table.items():
        b, d = table[(first-q)*inv % (2*m), (second-x)*inv % m]
        yield a, b, c, d


def low_boxes():
    count = 0
    for m in (4, 8, 16, 32):
        table = inverse(m)
        for first, second in ((0, 1), (8 % (2*m), 3)):
            direct = set()
            for a, b, c, d in product(range(1, m, 4), range(1, m, 4), range(m), range(m)):
                q, x = form(a, b, c, d)
                if q % (2*m) == first and x % m == second:
                    direct.add(tuple(centered(n, m) for n in (a, b, c, d)))
            assert set(matched(table, m, first, second)) == direct
            count += len(direct)
    print("Matched residue tuples vs direct enumeration", count)


def shifts(a, c, m, limit):
    radius = isqrt(2*m*limit + a*a + 2*c*c)//m + 2
    for u, v in product(range(-radius, radius+1), repeat=2):
        q = a*u + 2*c*v + m//2*(u*u + 2*v*v)
        x = c*u + a*v + m*u*v
        assert q >= 0
        if q <= limit:
            yield q, x


def section(first, second, m, period, max_q):
    totals, omit_q, omit_x = Counter(), Counter(), Counter()
    limit = (max_q - first)//(2*m)
    for a, b, c, d in matched(inverse(m), m, first, second):
        q, x = form(a, b, c, d)
        base_q, base_x = (q - first)//(2*m), (x - second)//m
        left = list(shifts(a, c, m, limit))
        right = list(shifts(b, d, m, limit//5))
        for (j, u), (k, v) in product(left, right):
            delta = j + 5*k
            if delta > limit:
                continue
            h = (base_x + u + 5*v) % period
            omit_q[delta, h] += 1
            if base_q + delta <= limit:
                totals[base_q + delta, h] += 1
                omit_x[base_q + delta, (u + 5*v) % period] += 1
    return totals, omit_q, omit_x


def integer_counts():
    source = terms(512)
    by_q = {q: coefficients(source, q//4)[0] for q in range(8, 513, 8)}
    for m, k, max_q in ((8, 7, 256), (16, 9, 512)):
        period = (1 << k)//m
        bins = changed_q = changed_x = 0
        for first in range(0, 2*m, 8):
            for second in (1, 3):
                expected = Counter()
                for q in range(first, max_q+1, 2*m):
                    for x, count in by_q.get(q, {}).items():
                        if x % m == second:
                            expected[(q-first)//(2*m), (x-second)//m % period] += count
                totals, omit_q, omit_x = section(first, second, m, period, max_q)
                assert totals == expected
                for point in set(totals) | set(omit_q) | set(omit_x):
                    changed_q += (totals[point] ^ omit_q[point]) & 1
                    changed_x += (totals[point] ^ omit_x[point]) & 1
                bins += (1 + (max_q-first)//(2*m))*period
        assert min(changed_q, changed_x) > 0
        print("Section m, bins, omit Q carry, omit H carry", m, bins, changed_q, changed_x)


def frequency_checks():
    tested = periods = 0
    for D, T in ((8, 2), (16, 4), (32, 8)):
        multiplicity = Counter()
        for a, b, c, d in matched(inverse(D), D, 0, 1):
            for l, e in product(range(D), range(T)):
                if l == e == 0:
                    continue
                s = gcd(l, e*(D//T), D)
                q, j, t = D//s, l//s, e*(D//T)//s
                eta = ((j*c + t*a) % q, (5*j*d + 5*t*b) % q,
                       (j*a + 2*t*c) % q, (5*j*b + 10*t*d) % q)
                assert any(k % 2 for k in eta)
                if q <= T:
                    periods += 1
                    continue
                assert j % 2 and not t % (q//T) and eta[2] % 2
                aa, bb = eta[2], eta[3]*pow(5, -1, q)
                cc, dd = eta[0], eta[1]*pow(5, -1, q)
                norm, cross = form(aa, bb, cc, dd)
                assert (norm - 8*j*t) % q == (cross - j*j - 2*t*t) % q == 0
                assert norm % (q//T) == 0
                multiplicity[s, eta] += 1
                tested += 1
        assert all(n <= 256*s*s for (s, _), n in multiplicity.items())
    print("Nontrivial dual images, complete periods", tested, periods)


def leading_counts():
    for D, T in ((8, 2), (16, 4), (32, 4), (32, 8), (64, 8)):
        m = D*T
        table = inverse(m)
        x0 = 1 + D*D//2
        for first in (0, 2*D):
            leading = Counter()
            ties = descended = 0
            for a, b, c, d in matched(table, m, first, x0 % m):
                q, x = form(a, b, c, d)
                assert (q-first) % (2*m) == (x-x0) % m == 0
                if (x-x0) % (D*D):
                    continue
                if c == -m//2 or d == -m//2:
                    ties += 1
                    assert (x + m*(a if c == -m//2 else 5*b) - x0) % (D*D)
                if q % 5 == 0:
                    assert a % 5 == c % 5 == x % 5 == 0
                    assert form(b, a//5, d, c//5) == (q//5, x//5)
                    descended += 1
                leading[q, x] += 1
            print("D, T, Q low, mean term, counted, monomials, ties, fives",
                  D, T, first, D*T**3//4, leading.total(), len(leading), ties, descended)


def production():
    h, r, k0, K = 55745323, 83245305, 166490620, 166490646
    t = r-h
    assert t < h and 2*r+3 < k0 < K
    assert 3+h < 2**26
    error = 13 + 4*26 + h - 3*t
    count_bits = h + 3*t - 3
    tau_N = (2*K+3+19)//20 + 5*2**19
    tau_g = (K+1+19)//20 + 5*2**19
    rank_bits = count_bits - tau_N - tau_g
    assert error < -26000000 and rank_bits > 108000000
    print("Error exponent, count bits, tau(N), tau(g), rank bits",
          error, count_bits, tau_N, tau_g, rank_bits)


if __name__ == "__main__":
    low_boxes()
    integer_counts()
    frequency_checks()
    leading_counts()
    production()

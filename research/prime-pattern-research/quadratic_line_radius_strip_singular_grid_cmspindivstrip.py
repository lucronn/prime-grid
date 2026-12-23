"""Alternating primitive counts by two signed divisor sums and explicit CRT classes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def chi(n):
    assert n % 2 and n % 5
    minus = 1 if n % 4 == 1 else -1
    two = 1 if n % 8 in (1, 7) else -1
    five = 1 if n % 5 in (1, 4) else -1
    return minus*two*five


def squarefree(n):
    terms = [(1, 1)]
    for p, _ in factors(n):
        terms += [(p*d, -mu) for d, mu in terms]
    return terms


def labels(k, stats):
    bound = 8 << (2*k)
    radius = isqrt(bound-1)
    primitive = Counter()
    for signs in product((1, -1), repeat=k):
        a, z, b = spin(signs, False)
        primitive[z] += int(gcd(a, b) == 1)
        stats["spin words"] += 1
    for x in range(1, radius+1, 2):
        z = x if x % 4 == 1 else -x
        n = bound-z*z
        long_sum = sum(chi(d) for d, _ in squarefree(n))
        assert long_sum == 2*primitive[z]
        selected = n % 5 in (2, 3)
        contributions = []
        short_sum = ordinary = 0
        for d in divisors(n):
            if d*d >= n:
                continue
            common = gcd(d, n//d)
            correction = 0
            for q, mu in squarefree(common):
                correction += mu*chi(q)
                if selected:
                    contributions.append((d, q, chi(d)*mu*chi(q)))
                    stats["nontrivial q"] += int(q > 1)
            assert correction == prod(1-chi(p) for p, _ in factors(common))
            ordinary += chi(d)
            short_sum += chi(d)*correction
        assert short_sum*selected == primitive[z]
        stats["labels"] += 1
        stats["no correction errors"] += selected and ordinary != primitive[z]
        stats["no selection errors"] += short_sum != primitive[z]
        yield z, n, primitive[z], contributions


def alternating(bound, d, q, origin, stride):
    # Signed count on each forbidden-root progression, clipped by the circle.
    radius = isqrt(bound-d*d-1)
    modulus = d*q
    roots = [x for x in range(modulus) if (bound-x*x) % modulus == 0]
    assert len(roots) == 1 << len(factors(d))
    answer = 0
    for x in roots:
        z = origin+stride*((x-origin)*pow(stride, -1, modulus) % modulus)
        jump = stride*modulus
        for offset in range(5):
            start = z+offset*jump
            if (bound-start*start) % 5 not in (2, 3):
                continue
            first = -((radius+start)//(5*jump))
            last = (radius-start)//(5*jump)
            if (last-first+1) % 2:
                answer += (-1)**(((start-origin)//stride+first) % 2)
    return answer


def checks(k, stats):
    bound = 8 << (2*k)
    population = list(labels(k, stats))
    logs = log_table(k+1)
    for j in range(1, k+2):
        stride = 2 << j
        parents = 1 << (j-1)
        truth, full = Counter(), Counter()
        errors = Counter()
        samples = Counter()
        for z, n, count, contributions in population:
            y = logs[z % (8 << k)]
            parent = y % parents
            sign = 1-2*((y//parents) % 2)
            origin = pow(5, parent, 2*stride)
            assert (z-origin) % (2*stride) == ((1-sign)//2)*stride
            truth[parent] += sign*count
            for d, q, weight in contributions:
                full[parent] += sign*weight
                if d*q <= 48 or d <= 12:
                    errors[parent] += sign*weight
                if d*q <= 48 and parent < 3:
                    samples[parent, d, q] += sign
        assert truth == full
        for parent in truth:
            assert abs(errors[parent]) <= 3*(2*48+12*(1+3))
            stats["differences"] += 1
            stats["negative"] += truth[parent] < 0
            stats["changed"] += errors[parent] != 0
        for (parent, d, q), total in samples.items():
            origin = pow(5, parent, 2*stride)
            assert total == alternating(bound, d, q, origin, stride)
            assert abs(total) <= 3*(1 << len(factors(d)))
            stats["CRT comparisons"] += 1
    # The unsigned contribution d=q=1 at the first split can exceed the signed bound.
    stats["unsigned errors"] += sum(n % 5 in (2, 3) for _, n, _, _ in population) > 3


def bounds():
    root_sum = [0]*4097
    pair_sum = [0]*4097
    weighted = [0]*4097
    for d in range(1, 4097):
        if any(p % 8 not in (1, 7) for p, _ in factors(d)):
            continue
        weight = 1 << len(factors(d))
        root_sum[d] = weight
        weighted[d] = weight**2
        for q, _ in squarefree(d):
            if d*q <= 4096:
                pair_sum[d*q] += weight
    direct = pairs = corrected = 0
    for t in range(1, 4097):
        direct += root_sum[t]
        pairs += pair_sum[t]
        corrected += weighted[t]
        assert direct <= t and pairs <= 2*t
        assert corrected <= t*(1+t.bit_length())
        if t in (2, 4, 8, 16, 32):
            assert pairs == {2: 1, 4: 1, 8: 3, 16: 3, 32: 9}[t]
            assert pairs*3 <= 2*t
    assert 1+166490646*7//10 < 1 << 27
    assert 3*(2*(1 << 28)+(1 << 27)) < 1 << 31
    print("Root, square-modulus and weighted sums at 4096", direct, pairs, corrected)


def sharper():
    # 4*zeta(2)/49 with pi rounded upwards, followed by a geometric tail.
    x = 2*Fraction(31416, 10000)**2/147
    tail = x**8/factorial(8)/(1-x/9)
    assert sum(x**i/factorial(i) for i in range(8))+tail < Fraction(1144, 1000)
    first = Fraction(3, 4)*(Fraction(1144, 1000)+Fraction(1, 1 << 14))
    second = Fraction(3, 2)*(1+Fraction(694*110994063, 4000))/(1 << 28)
    assert first+second < Fraction(967, 1000)
    assert Fraction(3, 4)*(Fraction(1144, 1000)+Fraction(1, 8)) < Fraction(952, 1000)
    for a, step_size in product((1, 2), range(1, 5)):
        selected = {0, a, 5-a}
        peak = 0
        for initial in range(5):
            total = 0
            for i in range(10):
                total += (-1)**i*int((initial+step_size*i) % 5 in selected)
                peak = max(peak, abs(total))
            assert total == 0
        assert peak == (1 if step_size in (a, 5-a) else 3)
    print("Sharper debit in units of 2^-56", float(first+second))


if __name__ == "__main__":
    for first, last in ((3, 7), (8, 11)):
        totals = Counter()
        for k in range(first, last+1):
            checks(k, totals)
        print(first, last, dict(totals))
    bounds()
    sharper()

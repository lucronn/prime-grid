"""Integer angular readout modulo sixteen and the cost of extra count bits."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd
from time import process_time

from flint import fmpz

from quadratic_angular_hecke import directions, horizontal
from quadratic_class_product import norm_cases
from quadratic_line_orbits import conjugate
from quadratic_theta_block import theta


LANE = 22
PRECISION = 16


def walk(s, r):
    """Number of positive endpoints in the required class, with multiplicity."""
    if (r-s) % 2:
        return 0
    return sum(comb(r, (r-j)//2) for j in range(s, r+1, 2*s))


def valuation(s, k):
    if s <= 2:
        return 2*k
    whole, part = divmod(k, s//4)
    return whole+part.bit_count()


def support_size(h, bits):
    if h < 2:
        return (bits+1)//2
    return sum((bits-i)*comb(h-2, i) for i in range(bits))


class AngularReadout:
    """Pack nonnegative residues with space for the largest intermediate coefficient."""

    def __init__(self, s):
        self.s = s
        self.degree = 5*s//2 if s >= 4 else s+2
        assert 6*(self.degree+1)*15**2 < 1 << LANE
        self.ones = sum(1 << (LANE*i) for i in range(self.degree+1))
        self.mask = 15*self.ones
        self.shift = self.degree*LANE
        self.weights = sum((walk(s, i) % 16) << (self.shift-i*LANE)
                           for i in range(s, self.degree+1, 2))

    def read(self, polynomial):
        return ((polynomial*self.weights) >> self.shift) & 15

    def next_power(self, a, b):
        # X(A+XB)=-B+X(A+UB) for X+1/X=U.
        return (PRECISION*self.ones-b) & self.mask, (a+(b << LANE)) & self.mask

    def check_period(self):
        s = self.s
        a, b = 1, 0
        slope = 0
        width = 128*s
        for j in range(64*s):
            trace = (2*a+(b << LANE)) & self.mask
            expected = int(j % (2*s) == s)
            assert self.read(trace) == expected
            assert expected == int(slope % (4*s) == 2*s)
            a, b = self.next_power(a, b)
            slope = (slope+2)*pow(1-2*slope, -1, width) % width
        assert (a, b, slope) == (1, 0, 0)

    def angles(self, needed):
        width = 128*self.s
        slope = 0
        a, b = 1, 0
        values = {}
        for _ in range(64*self.s):
            if slope in needed:
                values[slope] = a, b
            if len(values) == len(needed):
                break
            a, b = self.next_power(a, b)
            slope = (slope+2)*pow(1-2*slope, -1, width) % width
        assert values.keys() == needed
        return values


def weight_checks():
    checked = period = 0
    for h in range(8):
        s = 1 << h
        coefficients = [walk(s, r) for r in range(5*s+1)]
        for r, value in enumerate(coefficients):
            if r < s or (r-s) % 2:
                assert value == 0
            else:
                assert (value & -value).bit_length()-1 == valuation(s, (r-s)//2)
            checked += 1
        mod_four = {s: 1}
        mod_four.update({s+(1 << i): 2 for i in range(1, h)})
        assert {j: c % 4 for j, c in enumerate(coefficients) if c % 4} == mod_four
        for bits in range(1, 5):
            support = [j for j, c in enumerate(coefficients) if c % (1 << bits)]
            assert len(support) == support_size(h, bits)
            if h >= 2:
                assert max(support) == (bits+1)*s//2
        AngularReadout(s).check_period()
        period += 64*s
    print("Walk coefficients, angular period checks", checked, period)
    print("Target support at 1 to 4 bits", [support_size(55_365_473, a) for a in range(1, 5)])


def angular_queries(level, targets, counts):
    binary = level & -level
    odd, s = level//binary, binary//2
    reader = AngularReadout(s)
    width = 128*s
    rows = [(x, y, n, y*pow(x, -1, width) % width)
            for x, y, n, _ in horizontal(max(targets), 1)]
    weights = reader.angles({t for x, y, n, t in rows})
    counts["scans"] += len(rows)
    answer = Counter()
    for g in directions(odd):
        inverse = conjugate(g, odd)
        if inverse < g:
            continue
        series = {}
        for x, y, n, slope in rows:
            if (x*g[1]-y*g[0]) % odd:
                continue
            a, b = series.get(n, (0, 0))
            c, d = weights[slope]
            series[n] = (a+c) & reader.mask, (b+d) & reader.mask
            counts["memberships after pairing"] += 1
            counts["nonunit"] += gcd(n, odd) > 1
        if inverse == g:
            assert all(b == 0 for a, b in series.values())
        for m, (c, d) in series.items():
            for target in targets:
                n = target-2*m
                if n not in series:
                    continue
                a, b = series[n]
                if inverse == g:
                    polynomial = a*c
                    counts["packed products"] += 1
                else:
                    polynomial = 2*(a*c+b*d)+((a*d+b*c) << LANE)
                    counts["packed products"] += 4
                answer[target] = (answer[target]+reader.read(polynomial & reader.mask)) % 16
                counts["readouts"] += 1
    return answer


def recover():
    start = process_time()
    cases = list(norm_cases())
    queries = defaultdict(set)
    counts = Counter()
    for a, spacing, slots in cases:
        for t in slots:
            queries[spacing*t//2].add(a)
    values = {level: angular_queries(level, targets, counts) for level, targets in queries.items()}
    built = process_time()
    answers = {}
    for a, spacing, slots in cases:
        for t in reversed(slots):
            value = values[spacing*t//2][a]
            for u in range(3*t, slots.stop, 2*t):
                value -= answers[a, spacing, u]
                counts["subtractions"] += 1
            answers[a, spacing, t] = value % 16
    recovered = process_time()
    for (a, spacing, t), value in answers.items():
        n = a*a-2*(spacing*t)**2
        actual = len(theta(n))
        assert actual % 16 == value
        prime = bool(fmpz(n).is_prime())
        for bits in range(1, 5):
            selected = value % (1 << bits) == 1
            assert not prime or selected
            counts["composite", bits] += selected and not prime
            counts["nonsingleton", bits] += selected and actual > 1
    assert len(queries) == 21 and len(answers) == 526
    print("Levels, labels, counters", len(queries), len(answers), dict(counts))
    print("Build, inversion and reference CPU", built-start, recovered-built, process_time()-recovered)


def count_controls():
    examples = [(15, 8, 1), (319, 192, 17), (7215, 4688, 17**2),
                (59359, 24312, 17**3), (7959, 2848, 17*41),
                (159815, 77208, 17**2*41), (516495, 88448, 17*41*73)]
    counts = set()
    for a, z, w in examples:
        assert a % 8 == 7 and z % 8 == 0 and gcd(a, z) == 1
        n = a*a-2*z*z
        assert n == 97*w*w
        counts.add(len(theta(n)))
    assert counts == {1, 3, 5, 7, 9, 15, 27}
    least = next(m for m in range(2, 17, 2) if all(n % m != 1 for n in counts-{1}))
    assert least == 10
    print("Count controls, least even modulus", sorted(counts), least)
    bound = 2**25
    mass = Fraction(2, bound**2-1)+Fraction(1, 4*(bound-1))
    extra = (1+mass)*(mass**2/2+mass/bound**2)
    price = 13_332_059*Fraction(5, 4)/(1-Fraction(1, 2**100))
    price *= Fraction(bound, bound-1)**8*Fraction(693828, 10**9)+Fraction(1, 2**89)
    small = price*(mass/(1-mass)+extra)
    rest = 21*13_332_059*(Fraction(5, 2**96)+Fraction(1, 2**150))+Fraction(1, 2**150)
    assert price*extra < Fraction(320930, 10**18)
    assert small+rest < Fraction(8615, 10**8)
    print("Extra small nonsingletons, full false allowance", float(price*extra), float(small+rest))


if __name__ == "__main__":
    start = process_time()
    weight_checks()
    recover()
    count_controls()
    print("Total CPU", process_time()-start)


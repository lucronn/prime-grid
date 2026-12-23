"""A rational rectangle sum at every phase of three small Mersenne cycles."""

from collections import Counter
from functools import reduce
from itertools import product, zip_longest
from math import isqrt
from operator import xor

from flint import ctx

from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from theta_decode import Field, poly_mod, powers


class PhaseField(Field):
    """Tiny primitive polynomials, certified by visiting every nonzero word."""

    def __init__(self, degree):
        self.degree = degree
        self.order = 2**degree-1
        self.modulus = 2**degree + {7: 0b11, 9: 0b10001, 11: 0b101}[degree]
        self.table = powers(self, 2, self.order)
        assert set(self.table) == set(range(1, self.order+1))
        assert self.mul(self.table[-1], 2) == 1

    def phase(self, exponent):
        return self.table[exponent % self.order]


def polynomial_product(field, left, right):
    result = [0]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] ^= field.mul(a, b)
    return result


def derivative(poly):
    return [c if i % 2 else 0 for i, c in enumerate(poly) if i]


def rational_tree(field, fractions):
    """Two numerators sharing the same denominator at each node."""
    while len(fractions) > 1:
        parents = []
        for i in range(0, len(fractions)-1, 2):
            den, left, right = fractions[i]
            other, second_left, second_right = fractions[i+1]
            parent = [polynomial_product(field, den, other)]
            for f, g in ((left, second_left), (right, second_right)):
                a = polynomial_product(field, f, other)
                b = polynomial_product(field, g, den)
                parent.append([x ^ y for x, y in zip_longest(a, b, fillvalue=0)])
            parents.append(parent)
        if len(fractions) % 2:
            parents.append(fractions[-1])
        fractions = parents
    return fractions[0]


def multipoint(field, polynomials, points):
    """One subproduct tree and a remainder descent for each polynomial."""
    tree = [[[point, 1] for point in points]]
    while len(tree[-1]) > 1:
        level = tree[-1]
        parents = [polynomial_product(field, level[i], level[i+1])
                   for i in range(0, len(level)-1, 2)]
        if len(level) % 2:
            parents.append(level[-1])
        tree.append(parents)
    results = []
    for poly in polynomials:
        values = [poly_mod(field, poly, tree[-1][0])]
        for level in reversed(tree[:-1]):
            values = [poly_mod(field, values[i//2], child) for i, child in enumerate(level)]
        results.append([value[0] if value else 0 for value in values])
    return zip(*results)


def geometric(field, ratio, length):
    if ratio == 1:
        return length % 2
    return field.mul(1 ^ field.power(ratio, length), field.inverse(1 ^ ratio))


def rectangle(field, exponent, first, second, stats):
    """Evaluate the sum of zeta^(de) on two power-of-two-step progressions."""
    if len(first) > len(second):
        first, second = second, first
    short, long = len(first), len(second)
    outer = field.phase(exponent*first.start*second.start)
    r = field.phase(exponent*first.step*second.start)
    v = field.phase(exponent*first.start*second.step)
    q = field.phase(exponent*first.step*second.step)

    def direct(start, stop):
        total = 0
        for i in range(start, stop):
            ratio = field.mul(v, field.power(q, i))
            total ^= field.mul(field.power(r, i), geometric(field, ratio, long))
        return total

    if short == 1:
        stats["singletons"] += 1
        return field.mul(outer, geometric(field, v, long))
    block = isqrt(short-1)+1
    steps = powers(field, q, block)
    if 1 in steps[1:]:
        period = steps.index(1, 1)
        assert field.power(r, period) == 1
        stats["cycle folds"] += 1
        stats["nontrivial folds"] += period > 1
        return field.mul(outer, direct(0, short % (2*period)))

    weights = powers(field, r, block)
    shifted = powers(field, field.mul(r, field.power(q, long)), block)
    fractions = [([1, step], [a], [b]) for step, a, b in zip(steps, weights, shifted)]
    polys = rational_tree(field, fractions)
    count = short//block
    points = [field.mul(v, step) for step in powers(field, field.power(q, block), count)]
    values = multipoint(field, [*polys, *map(derivative, polys)], points)
    total = dropped = 0
    for i, (den, left, right, den_prime, left_prime, right_prime) in enumerate(values):
        point = points[i]
        power = field.power(point, long)
        weight = field.power(r, block*i)
        if den:
            numerator = left ^ field.mul(power, right)
        else:
            assert den_prime and left == field.mul(power, right)
            den = den_prime
            numerator = left_prime ^ field.mul(power, right_prime)
            if long % 2:
                term = field.mul(field.power(point, long-1), right)
                numerator ^= term
                dropped ^= field.mul(weight, field.mul(term, field.inverse(den)))
            stats["simple poles"] += 1
        total ^= field.mul(weight, field.mul(numerator, field.inverse(den)))
    tail = direct(block*count, short)
    stats["derivative errors"] += bool(dropped)
    stats["tail errors"] += bool(tail)
    stats["rational trees"] += 1
    stats["giant points"] += count
    return field.mul(outer, total ^ tail)


def progressions(j):
    if j == 1:
        yield range(3, 4)
        return
    low = 2**j
    yield range(low+1, low+2)
    yield range(2*low-1, 2*low)
    for shift in range(2, j-1):
        for sign in (-1, 1):
            yield range(low+2**shift+sign, 2*low, 2**(shift+2))


def literal(field, exponent, first, second):
    return reduce(xor, (field.phase(exponent*d*e) for d in first for e in second), 0)


def all_phases(field, a, stats):
    rectangles = []
    support = set()
    for j in range(1, 2*a):
        rows = list(progressions(j))
        divisors = [d for d in range(2**j, 2**(j+1)) if selected(d)]
        assert sorted(d for row in rows for d in row) == divisors
        others = range(1, 2**(2*a-j), 2)
        rectangles.extend((row, others) for row in rows)
        for d, e in product(divisors, others):
            assert d*e < field.order
            support.symmetric_difference_update({d*e})
    assert 3 in support and all(n % 2 for n in support)
    completed = {}
    orbits = []
    for start in range(field.order):
        if start in completed:
            continue
        value = 0
        for first, second in rectangles:
            observed = rectangle(field, start, first, second, stats)
            assert observed == literal(field, start, first, second)
            value ^= observed
            stats["rectangle checks"] += 1
        orbit = []
        index = start
        while index not in completed:
            assert value == reduce(xor, (field.phase(index*n) for n in support), 0)
            completed[index] = value
            orbit.append(index)
            index = 2*index % field.order
            value = field.mul(value, value)
        assert index == start and value == completed[index]
        orbits.append(orbit)
    assert len(completed) == field.order and completed[0] == 0
    stats["phases"] += len(completed)
    stats["orbits"] += len(orbits)
    return completed, orbits


def weighted_checks(field, a, values, orbits, tags, stats):
    width = 2**a
    for w in range(1, isqrt(width-2)+1, 2):
        terms = []
        target = 0
        for t in range(1, isqrt(width-2)//w+1, 2):
            label = (width-1)**2-width*(w*t)**2
            tag = tags[t//2]
            terms.append((label, [b for b in range(32) if tag >> b & 1]))
            if sum(selected(d) for d in range(1, label+1, 2) if label % d == 0) % 2:
                target ^= tag
        live = live_orbits = answer = 0
        for orbit in orbits:
            traces = [0]*32
            hits = 0
            for index in orbit:
                channels = [0]*32
                for label, bits in terms:
                    component = field.mul(values[index], field.phase(-index*label))
                    for b in bits:
                        channels[b] ^= component
                hits += any(channels)
                for b, value in enumerate(channels):
                    traces[b] ^= value
            assert hits in (0, len(orbit)) and all(v in (0, 1) for v in traces)
            live += hits
            live_orbits += bool(hits)
            stats["zero traces on live orbits"] += bool(hits) and not any(traces)
            answer ^= sum(v << b for b, v in enumerate(traces))
        assert answer == target
        assert live > field.order/2-width and live > width*width//2
        assert live_orbits*field.degree >= live
        stats["live products"] += live
        stats["live orbits"] += live_orbits
        stats["weighted cycles"] += 1
        stats["labels"] += len(terms)
        stats["nonzero words"] += bool(answer)


def pole_checks():
    field = PhaseField(9)
    stats = Counter()
    for order, size, offset in product((1, 7, 73, 511), (3, 7, 17, 49, 64), (1, 2)):
        exponent = field.order//order
        first = range(7, 7+16*size, 16)
        second = range(1, 2*(2*size+offset), 2)
        total = rectangle(field, exponent, first, second, stats)
        assert total == literal(field, exponent, first, second)
        stats["checks"] += 1
    for key in ("nontrivial folds", "simple poles", "derivative errors", "tail errors"):
        assert stats[key], key
    print("Additional rectangle controls", dict(stats))


def target_cost():
    a = 166_096_417
    degree = 2*a+1
    assert degree < 2**29 and degree % 2
    assert 8*320*10**9*365*86400 < 2**67
    short = min((a+1)-2-2, 2*a-(a+1)-1)
    assert short == a-3 and short % 2 == 0
    print("Central table and live orbit log2, dense field bytes",
          short//2, 2*a-30, (degree+7)//8)


if __name__ == "__main__":
    ctx.threads = 1
    stats = Counter()
    tags = Decoder(3).tags
    for a in (3, 4, 5):
        field = PhaseField(2*a+1)
        values, orbits = all_phases(field, a, stats)
        weighted_checks(field, a, values, orbits, tags, stats)
    print("Complete cycle controls", dict(stats))
    pole_checks()
    target_cost()

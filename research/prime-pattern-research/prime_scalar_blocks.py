"""Compare dyadic lines and odd residue blocks with direct quarter-product weights."""

from collections import Counter
from functools import reduce
from itertools import product
from math import gcd
from operator import xor

from inverse_lift import floor_word
from prime_row_origin import crt
from prime_row_shared import LENGTH
from prime_scalar_lift import cells
from prime_shared_quarter import phase_values
from primitive import rotate
from theta_decode import Field, powers


class Phase:
    """Tiny log tables only for the test orders 7, 15 and 31."""

    def __init__(self, order, power):
        self.order = order
        if order == 31:
            _, base = phase_values({}, order, 1)
            self.values = [base[(i*power) % order] for i in range(order)]
        else:
            field = Field(order.bit_length())
            self.values = powers(field, field.power(field.generator(), power), order)
        self.logs = {x: i for i, x in enumerate(self.values)}
        assert len(self.logs) == order

    def at(self, exponent):
        return self.values[exponent % self.order]

    def mul(self, x, y):
        return self.at(self.logs[x]+self.logs[y]) if x and y else 0

    def inverse(self, x):
        return self.at(-self.logs[x])

    def weight(self, n, v, c, step=1, parity=True):
        x, y = self.at(step*n), self.at(step*v)
        a, b = self.inverse(1 ^ x), self.inverse(1 ^ y)
        prefactor = self.mul(self.at(step*c), self.mul(a, b))
        return self.mul(prefactor, a ^ b ^ ((c & 1) if parity else 0))


def jet(phase, n, v, c, k):
    """Ordinary series division at Y(1+t), using Lucas parity for each input."""
    numerator = phase.at(c)
    terms = [(e, phase.at(e)) for e in (0, n, v, n+v)]
    bottom = [reduce(xor, (value for e, value in terms if i & e == i), 0)
              for i in range(2*k)]
    inv = phase.inverse(bottom[0])
    result = []
    for i in range(2*k):
        coefficient = numerator if i & c == i else 0
        for j in range(1, i+1):
            coefficient ^= phase.mul(bottom[j], result[i-j])
        result.append(phase.mul(coefficient, inv))
    return reduce(xor, result[k:], 0)


def line_word(order, size, slope, intercept, x, z):
    """Iterative Euclidean word in the binary cyclic ring, before field reduction."""
    def join(left, right):
        a, u = left
        b, v = right
        return (a+b) % order, u ^ rotate(v, a, order)

    def repeat(word, count):
        result = (0, 0)
        while count:
            if count & 1:
                result = join(result, word)
            count >>= 1
            word = join(word, word)
        return result

    horizontal, vertical = (x % order, 1), (z % order, 0)
    prefix = suffix = (0, 0)
    modulus = size
    while True:
        quotient, slope = divmod(slope, modulus)
        intercept %= modulus
        horizontal = join(horizontal, repeat(vertical, quotient))
        height = (slope*size+intercept)//modulus
        if height == 0:
            return join(join(prefix, repeat(horizontal, size)), suffix)[1]
        first = (modulus-intercept+slope-1)//slope
        last = (height*modulus-intercept+slope-1)//slope
        prefix = join(prefix, repeat(horizontal, first))
        suffix = join(join(vertical, repeat(horizontal, size-last)), suffix)
        horizontal, vertical = vertical, horizontal
        size = height-1
        intercept = modulus-intercept+slope-1
        slope, modulus = modulus, slope


def line(phase, n, v, c, k, stats):
    size = 2*k
    slope = -n*pow(v, -1, size) % size
    intercept = (k-c)*pow(v, -1, size) % size
    x, z = n+v*slope, -v*size
    bits = line_word(phase.order, size, slope, intercept, x, z)
    value = reduce(xor, (phase.at(i) for i in range(phase.order) if bits >> i & 1), 0)
    if phase.order == 15:
        legacy = floor_word(slope, intercept, size, size, (phase.at(x), 1), (phase.at(z), 0))
        assert value == legacy[1]
        stats["legacy words"] += 1
    stats["singular x"] += phase.at(x) == 1
    numerator = phase.mul(value, phase.at(c+v*intercept))
    a = phase.inverse(1 ^ phase.at(size*n))
    b = phase.inverse(1 ^ phase.at(size*v))
    return phase.mul(numerator, phase.mul(a, b))


def dyadic_case(phase, base, n, v, c, k, stats, valid=True):
    direct = missing = 0
    for i in range(k):
        j = -(c+n*i)*pow(v+base*i, -1, k) % k
        index, rem = divmod(c+n*i+v*j+base*i*j, k)
        assert not rem
        a, b = n+base*j, v+base*i
        direct ^= phase.weight(a, b, index, k)
        missing ^= phase.weight(a, b, index, k, False)
    expected = jet(phase, n, v, c, k)
    assert line(phase, n, v, c, k, stats) == expected
    assert (expected == direct) == valid
    stats["omitted parity errors"] += missing != direct
    stats["negative quotient"] += c < 0
    stats["nonunit first"] += gcd(n, base) > 1
    stats["lifted pairs"] += k
    stats["blocks"] += 1


def dyadic():
    stats = Counter()
    for length, extra, power in ((7, 3, 3), (15, 7, 7)):
        for scale, orientation in product((32, 64), (4, 16)):
            start = 3 if orientation == 4 else 5
            anchors = [next(r for r in range(start, 500, orientation)
                            if r % p == 0 and gcd(r, length) == 1) for p in (1, extra)]
            for multiplier in (1, extra):
                base = length*scale*multiplier
                for r in sorted(set(anchors+[anchors[-1]+base])):
                    pairs = list(cells(base, r, orientation))
                    nonunits = [pair for pair in pairs if gcd(pair[0], base) > 1]
                    sample = sorted(set(pairs[:3]+pairs[-3:]+nonunits[:3]))
                    for exponent in (1, power):
                        phase = Phase(length, exponent)
                        for k in (2, 4, 8, 16):
                            for n, v, c in sample:
                                dyadic_case(phase, base, n, v, c, k, stats)
    phase = Phase(31, 1)
    dyadic_case(phase, 496, 1, 5, 0, 4, stats)
    dyadic_case(phase, 496, 1, 165, 0, 4, stats)
    dyadic_case(phase, 496, 1, 5, 0, 16, stats, False)
    assert stats["negative quotient"] and stats["nonunit first"] and stats["singular x"]
    print("dyadic blocks", dict(stats))


def five_pairs(n, v, d, a):
    return [(i, j) for i in range(5) for j in range(5)
            if (a+v*i+n*j+d*i*j) % 5 == 0]


def laurent(pairs, a, swap=False):
    raw = set()
    shortened = set()
    for i, j in pairs:
        if swap:
            i, j = j, i
        t = j-5*i
        if (a+i+j) % 2:
            raw.symmetric_difference_update((t, t-20))
            shortened.symmetric_difference_update((t+5, t+15))
        else:
            raw.symmetric_difference_update((t+5, t-25))
            shortened.symmetric_difference_update((t, t+10, t+20))
    assert len(raw) == 2*len(pairs) and len({j % 2 for j in raw}) == 1
    assert raw == {j-25 for j in shortened} ^ {j-15 for j in shortened}
    assert (max(raw)-min(raw))//2 <= 27
    return raw, (max(shortened)-min(shortened))//2


def odd_small():
    length = 31
    r = crt({16: 5, 5: 1, length: -5*pow(16, -1, length)})
    stats = Counter()
    for d in (128*length, 5*128*length):
        for n in range(1, d, 16):
            if gcd(n, d) != 1:
                continue
            v = r*pow(n, -1, d) % d
            a = (n*v-r)//d
            pairs = five_pairs(n, v, d, a)
            assert len(pairs) == (5 if d % 5 == 0 else 4)
            for exponent in (1, 3):
                phase = Phase(length, exponent)
                direct = grouped = wrong = 0
                inv = pow(5, -1, length)
                denominator = phase.mul(1 ^ phase.at(n), 1 ^ phase.at(v))
                factor = phase.mul(phase.at(a*inv), phase.inverse(phase.mul(denominator, denominator)))
                for i, j in pairs:
                    left, right = n+d*i, v+d*j
                    c, rem = divmod(left*right-r, 5*d)
                    assert not rem
                    direct ^= phase.weight(left, right, c)
                    wrong ^= phase.weight(left, right, c % length)
                    x, y = phase.at(n), phase.at(v)
                    mask = 1 ^ phase.mul(x, y) if (a+i+j) % 2 else x ^ y
                    grouped ^= phase.mul(phase.at((n*j+v*i)*inv), mask)
                assert direct == phase.mul(factor, grouped)
                stats["early reduction errors"] += direct != wrong
                stats["phase checks"] += 1
                for first, second, swap in ((n, v, False), (v, n, True)):
                    if (second+5*first) % length:
                        continue
                    raw, degree = laurent(pairs, a, swap)
                    assert grouped == reduce(xor, (phase.at(first*inv*e) for e in raw))
                    if (d % 5 and first % 5 == 0) or (not d % 5 and first % 5 in (2, 3)):
                        assert degree <= 20
                    stats["Laurent checks"] += 1
            stats[len(pairs), "pairs"] += 1
    print("small odd blocks", dict(stats))


def physical_patterns():
    stats = Counter()
    patterns = set()
    for n, v, d, a in product(range(5), range(5), range(5), range(10)):
        if (n*v-a*d) % 5 != 1:
            continue
        pairs = five_pairs(n, v, d, a)
        for first, swap in ((n, False), (v, True)):
            strong = (d % 5 and first % 5 == 0) or (not d % 5 and first % 5 in (2, 3))
            raw, degree = laurent(pairs, a, swap)
            assert not strong or degree <= 20
            patterns.add((tuple(sorted(raw)), bool(strong)))
        stats["local inputs"] += 1
    field = Field(21)
    generator = field.generator()
    radical = LENGTH//7
    for j in range(7):
        r = (-5*pow(16, -1, radical)) % radical+j*radical
        classes = {p: [n for n in range(1, p) if (5*n*n+r) % p == 0] for p in (49, 127, 337)}
        roots = [crt(dict(zip(classes, entries))) for entries in product(*classes.values())]
        assert len(set(roots)) == 8 and not set(roots).intersection((-5*n) % LENGTH for n in roots)
        for n in roots:
            assert (-5*n*n-r) % LENGTH == 0
            small = field.power(generator, n*pow(5, -1, LENGTH))
            for exponent in (1, 3):
                point = field.power(small, exponent)
                table = {i: field.power(point, i) for i in range(-45, 10)}
                for raw, strong in patterns:
                    value = reduce(xor, (table[i] for i in raw))
                    if exponent == 1:
                        stats["first zeros"] += not value
                    else:
                        stats["third zeros"] += not value
                    assert value
                    stats["phase-pattern checks"] += 1
            stats["root classes"] += 1
    print("physical odd blocks", len(patterns), dict(stats))


if __name__ == "__main__":
    dyadic()
    odd_small()
    physical_patterns()

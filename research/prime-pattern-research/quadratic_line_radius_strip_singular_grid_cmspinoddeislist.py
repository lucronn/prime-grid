"""List recovery from count parity and four binary quadratic power sums."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor
from random import Random

from primitive import divide
from theta_check import shift_power
from theta_decode import Field, locator, split_roots


BITS = 26
SHIFT = 1 << 25
EDGE = isqrt(242 << 42)
POWERS = (1, 3, 5, 9)


class TagField(Field):
    """The local degree-26 basis, using the existing field arithmetic."""

    def __init__(self):
        self.degree = BITS
        self.modulus = (1 << BITS) + 0x47
        self.order = (1 << BITS)-1
        assert shift_power(BITS, 0x47, 1 << BITS) == 2
        for degree in (2, 13):
            a = self.modulus
            b = shift_power(BITS, 0x47, 1 << degree) ^ 2
            while b:
                a, b = b, divide(a, b)[1]
            assert a == 1

    def quadratic_root(self, value):
        """Solve b²+b=value using a binary column basis. Other root is b+1."""
        columns = {}
        for j in range(1, BITS):
            basis = 1 << j
            image = self.mul(basis, basis) ^ basis
            while image.bit_length() in columns:
                before, seed = columns[image.bit_length()]
                image ^= before
                basis ^= seed
            assert image
            columns[image.bit_length()] = image, basis
        result = 0
        while value:
            pivot = columns.get(value.bit_length())
            if pivot is None:
                return None
            image, seed = pivot
            value ^= image
            result ^= seed
        return result


def sketch(field, indices):
    powers = [0]*4
    for i in indices:
        assert -EDGE <= i <= EDGE
        tag = i+SHIFT
        for j, exponent in enumerate(POWERS):
            powers[j] ^= field.power(tag, exponent)
    return len(indices) % 2, tuple(powers)


def normalize(field, sums):
    s, p3, p5, p9 = sums
    inv = field.inverse(s)
    a, b, c = (field.mul(value, field.power(inv, exponent))
               for value, exponent in zip((p3, p5, p9), (3, 5, 9)))
    square = field.mul(a, a)
    d = a ^ 1
    e = b ^ a
    t = b ^ 1 ^ a ^ square
    numerator = c ^ 1 ^ field.mul(d, square) ^ field.mul(e, b)
    return d, e, t, numerator


def decode(field, answer):
    parity, sums = answer
    s = sums[0]
    if not parity and not s:
        return [()] if not any(sums) else []
    candidates = []
    if not parity:
        d, e, t, numerator = normalize(field, sums)
        if t:
            b = field.quadratic_root(field.mul(numerator, field.inverse(t)))
            if b is None:
                return []
            polynomial = [e ^ field.mul(b, d), b ^ d, b, 1, 1]
            roots = split_roots(field, polynomial)
            if roots is None:
                return []
            tags = [field.mul(s, root) for root in roots]
            candidates = [tags, [tag ^ s for tag in tags]]
    if not candidates:
        roots = split_roots(field, locator(field, sums[:3]))
        if roots is None:
            return []
        candidates = [roots]
    result = []
    for tags in candidates:
        indices = tuple(sorted(w-SHIFT for w in tags))
        if all(-EDGE <= i <= EDGE for i in indices) and sketch(field, indices) == answer:
            result.append(indices)
    return sorted(result)


def newton(field, indices):
    _, sums = sketch(field, indices)
    s = sums[0]
    assert s and len(indices) == 4
    inv = field.inverse(s)
    roots = [field.mul(inv, i+SHIFT) for i in indices]
    b = reduce(xor, (field.mul(x, y) for x, y in combinations(roots, 2)))
    c = reduce(xor, (field.mul(x, field.mul(y, z)) for x, y, z in combinations(roots, 3)))
    d = reduce(field.mul, roots)
    delta, offset, t, numerator = normalize(field, sums)
    assert c == b ^ delta and d == offset ^ field.mul(b, delta)
    assert t == d ^ field.mul(c, delta) and t != 0
    assert t == reduce(field.mul, (x ^ y for x, y in combinations(roots, 2)))
    assert numerator == field.mul(t, field.mul(b, b) ^ b)
    assert field.quadratic_root(field.mul(numerator, field.inverse(t))) in (b, b ^ 1)


def cube_checks(field):
    cube = tuple(3*(a+4*b+16*c) for a, b, c in product(range(2), repeat=3))
    stats = Counter()
    for first in combinations(cube, 4):
        other = tuple(sorted(set(cube)-set(first)))
        answer = sketch(field, first)
        assert answer == sketch(field, other)
        s = answer[1][0]
        if s:
            newton(field, first)
            assert sorted(((i+SHIFT) ^ s)-SHIFT for i in first) == list(other)
            stats["nonzero XOR"] += 1
        else:
            assert decode(field, answer) == []
            stats["zero XOR"] += 1
    first = (0, 3, 12, 48)
    expected = sorted((first, tuple(sorted(set(cube)-set(first)))))
    assert decode(field, sketch(field, first)) == expected
    plane = (0, 3, 12, 15)
    for shift in range(0, 16*48, 48):
        assert sketch(field, [i+shift for i in plane]) == sketch(field, plane)
    print("Selected cube and plane translates", dict(stats), 16)


def parity_check(field):
    # Each nonzero input activates four odd-numbered tag bits.
    forms = (1, 2, 4, 3, 5, 6, 7)
    tags = {x: sum(((x & f).bit_count() % 2) << (25-2*j) for j, f in enumerate(forms))
            for x in range(1, 8)}
    first = tuple(sorted(tags[x]-SHIFT for x in (1, 2, 4)))
    second = tuple(sorted(tags[x]-SHIFT for x in (3, 5, 6, 7)))
    assert all(i % 3 == 0 for i in first+second)
    a, b = sketch(field, first), sketch(field, second)
    assert a[0] != b[0] and a[1] == b[1]
    assert decode(field, a) == [first] and decode(field, b) == [second]
    print("Aliased without parity", first, second)


def planted(field):
    rng = Random(2601359)
    stats = Counter()
    for available in (range(-EDGE, -100), range(100, EDGE+1)):
        for size in range(5):
            for _ in range(2):
                chosen = tuple(sorted(rng.sample(available, size)))
                answer = sketch(field, chosen+(-17, -17, 23, 23))
                candidate = decode(field, answer)
                if size == 4:
                    newton(field, chosen)
                assert chosen in candidate and len(candidate) <= 1+(size == 4)
                stats["planted"] += 1
                stats["two choices"] += len(candidate) == 2
    for chosen in ((-EDGE,), (EDGE,), (-EDGE, EDGE), (-EDGE, 0, EDGE),
                   (-EDGE, -1, 0, EDGE), (-211, 0, 191, EDGE)):
        answer = sketch(field, chosen)
        assert chosen in decode(field, answer)
        stats["endpoints"] += 1
    # A distinct triple can have zero first sum.
    triple = tuple(sorted(t-SHIFT for t in (1 << 22, 1 << 23, 3 << 22)))
    answer = sketch(field, triple)
    assert answer[1][0] == 0 and decode(field, answer) == [triple]
    print("Planted checks and one extra zero-sum triple", dict(stats))


def credit():
    for z in range(64):
        score = F(14*z-3*z*z, 16)
        success = F(1) if 1 <= z <= 3 else F(1, 2) if z == 4 else F(0)
        assert success >= score
        for false in range(3):
            assert (success if false == 0 else 0) >= score-false
    for side in (0, 1):
        assert sum(coin == side for coin in (0, 1)) == 1
    print("Radius, output bits, scalar monomials", EDGE, 1+4*BITS, 1+BITS+BITS*(BITS-1)//2)


if __name__ == "__main__":
    assert EDGE == 32624028 < SHIFT
    binary = TagField()
    for j in range(1, BITS+1):
        assert binary.power(2, 1 << j) == shift_power(BITS, 0x47, 1 << j)
    cube_checks(binary)
    parity_check(binary)
    planted(binary)
    credit()

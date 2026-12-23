"""Recover short supports of weighted binary coefficients without a block scan."""

from collections import Counter
from functools import cache, reduce
from itertools import combinations
from math import isqrt
from operator import xor
from time import perf_counter

from overlap_check import factor
from primitive import divide, multiply
from structure import primes_through


MODULI = {2: 0x3, 3: 0x3, 4: 0x3, 8: 0x1B, 12: 0x9, 21: 0x5, 22: 0x3, 23: 0x21, 24: 0x1B,
          28: 0x9, 50: 0x1D, 56: 0x95, 82: 0xD7, 128: 0x87}


class Field:
    """Polynomial basis over F_2. Integer bit i is the coefficient of X^i."""

    def __init__(self, degree):
        self.degree = degree
        self.modulus = (1 << degree) + MODULI[degree]
        self.order = (1 << degree)-1
        checks = {degree//q for q in primes_through(degree) if degree % q == 0}
        power = 2
        for j in range(1, degree+1):
            power = self.mul(power, power)
            if j in checks:
                a, b = self.modulus, power ^ 2
                while b:
                    a, b = b, divide(a, b)[1]
                assert a == 1
        assert power == 2

    def mul(self, a, b):
        return divide(multiply(a, b), self.modulus)[1]

    def power(self, a, exponent):
        if a == 0 and exponent > 0:
            return 0
        result = 1
        exponent %= self.order
        while exponent:
            if exponent & 1:
                result = self.mul(result, a)
            a = self.mul(a, a)
            exponent >>= 1
        return result

    def inverse(self, x):
        if not x:
            raise ZeroDivisionError
        a, b = x, self.modulus
        u, v = 1, 0
        while a != 1:
            if a < b:
                a, b, u, v = b, a, v, u
            shift = a.bit_length()-b.bit_length()
            a ^= b << shift
            u ^= v << shift
        return divide(u, self.modulus)[1]

    def generator(self, order=None):
        if order is None:
            order = self.order
        if order < 2 or self.order % order:
            raise ValueError("Invalid subgroup order")
        divisors = factor(order, primes_through(isqrt(order)))
        for x in range(2, self.order+1):
            g = x if order == self.order else self.power(x, self.order//order)
            if all(self.power(g, order//p) != 1 for p, _ in divisors):
                return g
        raise ArithmeticError("No generator found")


def powers(field, point, count):
    result = [1]
    for _ in range(1, count):
        result.append(field.mul(result[-1], point))
    return result


def short_decode(index, value):
    """Distinct nonzero tags. Return None for no match or ambiguity."""
    if not value:
        return ()
    match = (index[value],) if value in index else None
    for x, i in index.items():
        j = index.get(x ^ value)
        if j is not None and i < j:
            if match is not None:
                return None
            match = (i, j)
    return match


def locator(field, odd):
    """Solve the largest nonsingular leading Hankel system."""
    moments = [0]*(2*len(odd)+1)
    for i in range(1, len(moments)):
        if i % 2:
            moments[i] = odd[i//2]
        else:
            moments[i] = field.mul(moments[i//2], moments[i//2])
    for h in range(len(odd), 0, -1):
        rows = [moments[i+1:i+h+2] for i in range(h)]
        for k in range(h):
            pivot = next((i for i in range(k, h) if rows[i][k]), None)
            if pivot is None:
                break
            rows[pivot], rows[k] = rows[k], rows[pivot]
            inv = field.inverse(rows[k][k])
            rows[k] = [field.mul(inv, v) for v in rows[k]]
            for i in range(h):
                if i != k and rows[i][k]:
                    rows[i] = [a ^ field.mul(rows[i][k], b) for a, b in zip(rows[i], rows[k])]
        else:
            return [row[-1] for row in rows]+[1]
    return [1]


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def poly_mod(field, f, g):
    work = trim(f.copy())
    inverse = field.inverse(g[-1])
    while len(work) >= len(g):
        scale = field.mul(work[-1], inverse)
        offset = len(work)-len(g)
        for j, c in enumerate(g):
            work[offset+j] ^= field.mul(c, scale)
        trim(work)
    return work


def poly_gcd(field, f, g):
    while g:
        f, g = g, poly_mod(field, f, g)
    scale = field.inverse(f[-1])
    return [field.mul(v, scale) for v in f]


def split_roots(field, polynomial):
    """Trace coordinates separate the distinct roots in the ground field."""
    if len(polynomial) == 1:
        return []
    x = poly_mod(field, [0, 1], polynomial)
    powers_of_x = []
    for _ in range(field.degree):
        powers_of_x.append(x)
        square = [0]*(2*len(x))
        square[::2] = [field.mul(v, v) for v in x]
        x = poly_mod(field, square, polynomial)
    if x != powers_of_x[0]:
        return None
    factors = [polynomial]
    for i in reversed(range(field.degree)):
        if len(factors) == len(polynomial)-1:
            break
        trace = [0]*(len(polynomial)-1)
        b = 1 << i
        for row in powers_of_x:
            for j, c in enumerate(row):
                trace[j] ^= field.mul(b, c)
            b = field.mul(b, b)
        opposite = trace.copy()
        opposite[0] ^= 1
        following = []
        for f in factors:
            for test in (trace, opposite):
                piece = poly_gcd(field, f, trim(test.copy()))
                if len(piece) > 1:
                    following.append(piece)
        factors = following
    assert len(factors) == len(polynomial)-1 and all(len(f) == 2 for f in factors)
    return [f[0] for f in factors]


@cache
def baby_steps(field, generator, order):
    width = isqrt(order)+1
    small = {v: i for i, v in enumerate(powers(field, generator, width))}
    step = field.power(generator, -width)
    return width, small, step


def logarithms(field, generator, roots, order=None):
    if not roots:
        return ()
    width, small, step = baby_steps(field, generator, order or field.order)
    result = []
    for x in roots:
        if not x:
            return None
        for j in range(width):
            if x in small:
                result.append(j*width+small[x])
                break
            x = field.mul(x, step)
        else:
            raise ArithmeticError("Generator order mismatch")
    return tuple(sorted(result))


def moments(field, generator, positions, capacity):
    return [reduce(xor, (field.power(generator, i*j) for j in positions), 0)
            for i in range(1, 2*capacity, 2)]


def decode(field, generator, odd):
    roots = split_roots(field, locator(field, odd))
    if roots is None:
        return None
    positions = logarithms(field, generator, roots)
    if positions is None or moments(field, generator, positions, len(odd)) != odd:
        return None
    return positions


def small_checks():
    for degree in (8, 128):
        field = Field(degree)
        totals = Counter()
        for point in (range(1, 256) if degree == 8 else (2,)):
            tags = powers(field, point, 8)
            index = {x: i for i, x in enumerate(tags)}
            if len(index) < 8:
                totals["repeated points"] += 1
            for size in range(9):
                for subset in combinations(range(8), size):
                    value = reduce(xor, (tags[i] for i in subset), 0)
                    decoded = short_decode(index, value) if len(index) == 8 else None
                    totals["trials"] += 1
                    if size <= 2:
                        assert decoded is None or decoded == subset
                        totals["exact within capacity"] += decoded == subset
                    elif decoded is not None:
                        totals["spurious above capacity"] += 1
        print("short decoder degree", degree, dict(totals))


def syndrome_checks():
    check = Field(82)
    assert check.mul(11, check.inverse(11)) == 1
    for degree, capacity in ((23, 2), (24, 5)):
        field = Field(degree)
        generator = field.generator()
        tags = powers(field, generator, 8)
        assert all(field.mul(x, field.inverse(x)) == 1 for x in tags)
        passed = unmatched = rejected = 0
        for size in range(9):
            for subset in combinations(range(8), size):
                odd = moments(field, generator, subset, capacity)
                decoded = decode(field, generator, odd)
                if size <= capacity:
                    assert decoded == subset
                    passed += 1
                elif decoded is None:
                    unmatched += 1
                else:
                    assert moments(check, 2, subset, 1) != moments(check, 2, decoded, 1)
                    rejected += 1
        positions = (0, 1, field.order//2, field.order-2, field.order-1)
        cases = [positions[:h] for h in range(capacity+1)]
        cases.append((0, field.order-1))
        baby_steps.cache_clear()
        start = perf_counter()
        for chosen in cases:
            odd = moments(field, generator, chosen, capacity)
            decoded = decode(field, generator, odd)
            assert decoded == chosen
            assert moments(check, 3, decoded, 1) == moments(check, 3, chosen, 1)
        print("degree, generator, recovered, unmatched, checksum rejected, full range, seconds",
              degree, generator, passed, unmatched, rejected, len(cases), perf_counter()-start)


if __name__ == "__main__":
    small_checks()
    syndrome_checks()

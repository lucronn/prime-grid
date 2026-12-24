"""Stream both unchanged direct rows with correction bits folded into the products."""

from functools import cache
from math import gcd
from random import Random

from gfn_family_four_sign_rows import U, equal, grid, multiply, power, raised, units
from gfn_joint_rows import maximum_correction


SQUARE, PRODUCT, CONVERT, COMPARE = 6_885_231, 11_020_750, 917_122, 803_926
SPAN = 1 << 20


def bit(x, position):
    return (x >> position) & 1


class Resident:
    """Exact small-quotient model of the resident arithmetic operations."""

    def __init__(self, x, y, m, sign, k):
        self.generator = power.components(x, y, m)[power.SIGNS.index(sign)]
        a, b, self.p = self.generator
        assert gcd(a, b) > 1
        radix = grid.eighth(x, y)
        inverse = raised(radix, m//2-1, self.p)
        self.scale = multiply(units.unit(k, inverse=True), (-U*inverse[0], -U*inverse[1]), self.p)
        self.undo = multiply(units.unit(k), multiply((pow(U, -1, self.p), 0), radix, self.p), self.p)
        assert equal(multiply(self.scale, self.undo, self.p), (1, 0), self.generator)
        self.three = self.encode((3, 0))
        self.squares = self.products = 0

    def encode(self, value):
        return multiply(value, self.scale, self.p)

    def product(self, left, right):
        self.products += 1
        return multiply(multiply(left, right, self.p), self.undo, self.p)

    def square(self, value, triple):
        self.squares += 1
        x, y = multiply(multiply(value, value, self.p), self.undo, self.p)
        return (3*x % self.p, 3*y % self.p) if triple else (x, y)


def cached(ops, acc, length, correction):
    """Return acc^(2^length-1) times 3^correction in the resident representation."""
    assert 0 <= correction < 1 << length
    if length == 1:
        return ops.product(acc, ops.three) if correction else acc
    if length % 2:
        prefix = cached(ops, acc, length-1, correction >> 1)
        return ops.product(ops.square(prefix, correction & 1), acc)

    half = length//2
    prefix, digit = divmod(correction, (1 << half)+1)
    base = cached(ops, acc, half, prefix)
    value = base
    overflow = digit == 1 << half
    digit -= overflow
    for j in reversed(range(half)):
        value = ops.square(value, bit(digit, j))
    value = ops.product(value, base)
    return ops.product(value, ops.three) if overflow else value


def direct(ops, samples, correction, row, width, first, count, run, decorate):
    """Use each interior once in order. The planned chunks determine correction."""
    assert 1 <= first < width and 1 <= count < width-1 and row in (0, 1)
    exponent = (1 << width)-(1 << row)
    quotient, remaining = divmod(correction, exponent)
    shift = first+row*count
    seed_index = width-first if shift >= width else None
    if seed_index:
        shift -= width-row

    data = iter(samples)
    seed, acc = next(data), next(data)
    head = quotient >> (row*(count-1))
    if head:
        initial = ops.three
        for j in reversed(range(head.bit_length()-1)):
            initial = ops.square(initial, bit(head, j))
        acc = ops.product(acc, initial)
    for i in range(1, count+1):
        if i > 1:
            if row:
                acc = ops.square(acc, bit(quotient, count-i))
            acc = ops.product(acc, next(data))
        if i == seed_index:
            acc = ops.product(acc, seed)

    copies, tail = divmod(width-row, run)
    positions = range(width-run, width-(copies+1)*run, -run)
    extra = 0
    if decorate:
        extra, remaining = divmod(remaining, sum(1 << j for j in positions))
    block = cached(ops, acc, run, extra)
    top = max(width-run, shift, remaining.bit_length()-1)
    out = ops.three if bit(remaining, top) else None
    for j in range(top, -1, -1):
        if j < top:
            out = ops.square(out, bit(remaining, j))
        if j == shift:
            out = seed if out is None else ops.product(out, seed)
        if j in positions:
            factor = block
        elif row <= j < row+tail:
            factor = acc
        else:
            continue
        out = factor if out is None else ops.product(out, factor)
    return out


@cache
def plan(width, first, count, row, style):
    """Minimize a worst-case operation bound over every binary cache length."""
    maximum = maximum_correction(width, row, first, count)
    shift = first+row*count
    squares, products = row*(count-1), count-1
    top = maximum.bit_length()-1
    if style != 'reference':
        exponent = (1 << width)-(1 << row)
        head = (maximum//exponent) >> (row*(count-1))
        squares += max(0, head.bit_length()-1)
        products += bool(head)
        if shift >= width:
            shift -= width-row
            products += 1
        top = width-1

    best = None
    for run in range(1, width-row+1):
        copies, tail = divmod(width-row, run)
        build = run.bit_length()+run.bit_count()-2
        lead = max(shift, width-run)
        if style == 'decorated':
            build += run.bit_length()  # base case and at most one overflow per doubling
            top = width-run
        s = squares+run-1+max(lead, top)
        p = products+build+copies+tail+(top >= lead)
        item = (s*SQUARE+p*PRODUCT, run, s, p)
        if best is None or item < best:
            best = item
    return best[1:]


def price(width):
    n = (SPAN-1)//width
    first = SPAN-n*width
    assert 1 <= first < width and n < width-1
    print("Width, first, interiors", width, first, n)
    fixed = 10**10+(n+2)*CONVERT+3*COMPARE+PRODUCT
    for style in ('reference', 'clean', 'decorated', 'floor'):
        if style == 'floor':
            runs, squares, products = (), 2*width+n-1, 2*n
        else:
            rows = [plan(width, first, n, j, style) for j in (0, 1)]
            runs = [r[0] for r in rows]
            squares = sum(r[1] for r in rows)
            products = sum(r[2] for r in rows)
        ns = fixed+squares*SQUARE+products*PRODUCT
        if style == 'reference':
            ref = ns
            assert ref == {1584: 57_710_212_359, 2442: 61_337_427_773}[width]
        else:
            assert ns < previous
        previous = ns
        print(style, runs, squares, products+1, ns/1e9, (ref-ns)/1e9, 100*(1-ns/ref), ref/ns)


def expected(samples, correction, row, width, first, count, p):
    acc = (1, 0)
    for sample in samples[1:]:
        if row:
            acc = multiply(acc, acc, p)
        acc = multiply(acc, sample, p)
    x = raised(acc, (1 << width)-(1 << row), p)
    y = raised(samples[0], 1 << (first+row*count), p)
    return multiply(multiply(x, y, p), (pow(3, correction, p), 0), p)


class Exponents:
    """One exact exponent per variable, with three in the last position."""

    def __init__(self, n):
        self.variables = [tuple(int(i == j) for j in range(n+2)) for i in range(n+2)]
        self.three = self.variables[-1]

    @staticmethod
    def product(left, right):
        return tuple(x+y for x, y in zip(left, right, strict=True))

    @staticmethod
    def square(value, triple):
        return tuple(2*x for x in value[:-1])+(2*value[-1]+triple,)


def exact_controls():
    checks = 0
    width = 7
    for n in range(1, width-1):
        ops = Exponents(n)
        for first in range(1, width):
            for row in (0, 1):
                p = (1 << width)-(1 << row)
                maximum = maximum_correction(width, row, first, n)
                powers = tuple(p << (row*i) for i in reversed(range(n)))
                for c in (0, 1, p-1, p, p+1, maximum-1, maximum):
                    expected = (1 << (first+row*n),)+powers+(c,)
                    for run in range(1, width-row+1):
                        got = direct(ops, ops.variables[:-1], c, row, width, first, n, run, True)
                        assert got == expected
                        checks += 1
    print("Exact positive exponent vectors", checks)


def replay():
    rng = Random(20261223213)
    cases = ((14, 6, 8, 1), (22, 9, 8, -1), (48, 2, 16, 1))
    checks = corners = 0
    for k, case in enumerate(cases):
        ops = Resident(*case, k)
        p = ops.p
        sample = (11, 5)
        for run in range(1, 9):
            body = raised(sample, (1 << run)-1, p)
            for y in range(1 << run):
                target = multiply(body, (pow(3, y, p), 0), p)
                got = cached(ops, ops.encode(sample), run, y)
                assert equal(got, ops.encode(target), ops.generator)
                corners += 1
        for width in (1584, 2442):
            n = (SPAN-1)//width
            first = SPAN-n*width
            chunks = [rng.getrandbits(first)]+[rng.getrandbits(width) for _ in range(n)]
            samples = [(rng.randrange(p), rng.randrange(p)) for _ in range(n+1)]
            for row in (0, 1):
                maximum = maximum_correction(width, row, first, n)
                random_bits = sum(c << (row*(n-i)) for i, c in enumerate(chunks))
                for label, correction in enumerate((0, maximum, random_bits, random_bits)):
                    raw = samples.copy()
                    if label == 3:
                        raw[n//2] = (gcd(*ops.generator[:2]), 0)
                    target = ops.encode(expected(raw, correction, row, width, first, n, p))
                    for style in ('clean', 'decorated'):
                        run, s, t = plan(width, first, n, row, style)
                        ops.squares = ops.products = 0
                        got = direct(ops, map(ops.encode, raw), correction, row,
                                     width, first, n, run, style == 'decorated')
                        assert equal(got, target, ops.generator)
                        assert ops.squares <= s and ops.products <= t
                        checks += 1
    print("Cache checks and interval right sides", corners, checks)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    for width in (1584, 2442):
        price(width)
    exact_controls()
    replay()

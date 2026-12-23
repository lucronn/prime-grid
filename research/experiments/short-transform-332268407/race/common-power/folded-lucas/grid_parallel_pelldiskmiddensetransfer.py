"""Check the finite section-product rank obstruction at small dyadic cuts."""

from math import isqrt

from grid_parallel_pelldiskmiddense import SIZE, Q


def bounds():
    high = Q // 4 + 5
    k = 1 + 30 * (SIZE - 1)
    for length in (1, 216, 1 << 30):
        # Contact via a resultant on each irreducible factor, in the variable z^8.
        constant = 17280 * (1 + 4 * (length + 2)) + 8 * (length + 2)
        slack = Q + k.bit_length() - 1 - constant.bit_length()
        for low in (False, True):
            d = slack - 3 * (high + 2) if low else slack // 4
            level = high + 2 if low else d
            assert d >= 10 and (not low or d < high)
            assert d + 3 * level + constant.bit_length() <= Q + k.bit_length() - 1
            print(
                "Polynomial degree, low, cut, masked lower exponent",
                length,
                low,
                d,
                d - 7,
            )
        deeper = (slack - 128) // 3
        assert high + 2 <= deeper <= Q - 3 and 128 + 3 * deeper <= slack
        print("Projection with a 128-bit cut", deeper)


def scalar_classes():
    """Check the stabilizing scalar classes used in the reduced modular index."""
    for width in (8, 16, 32, 64, 128):
        mod = 60 * width
        scalars = [d for d in range(mod) if d**2 % (2 * mod) == 1]
        assert len(scalars) == 8
        for d in scalars:
            signed = d if d % 5 == 1 else -d
            assert signed % 10 == 1 and signed**2 % (40 * width) == 1
            assert signed % (4 * width) in (1, 4 * width - 1)
        assert (3 * 4 * mod**2 * 12 // 5) * (16 * width // 8) == 207360 * width**3


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def powers(base, width):
    """Orient the odd powers with a=-c modulo five, in increasing absolute power."""
    z = (1, 0)
    for k in range(1, width // 4):
        z = multiply(z, base)
        if k % 2:
            a, c = z
            if k % 4 == 3:
                c = -c
            assert (a + c) % 5 == 0 and a % 2 and c % 8 == 4
            yield k, a, c


def witness_rank(d):
    """Show the Gaussian coefficient supports are triangular for every address."""
    width = 1 << d
    mod = 8 * width
    ninth = {pow(121, i, mod): i for i in range(width)}
    assert len(ninth) == width
    for address in range(width):
        fresh = set()
        for base in ((1, 4), (11, 4)):
            p = base[0] ** 2 + base[1] ** 2
            entries = list(powers(base, width))
            seen = set()
            for k, _, _ in entries:
                f = int(pow(p, k, 5) != 2)
                target = (1 + 8 * address) * pow(p**k * 49**f, -1, mod) % mod
                e = ninth[target]
                scalar = 11**e * 7**f
                n = scalar**2 * p**k
                assert n % 120 == 17 and n % mod == 1 + 8 * address
                support = set()
                for power, a, c in entries:
                    if power > k:
                        break
                    factor = scalar * p ** ((k - power) // 2)
                    a, c = a * factor, c * factor
                    if a % 5 != 4:
                        a, c = -a, -c
                    x, y = a + 2 * c, a - c // 2
                    assert x % 10 == y % 10 == 1 and x * x + 4 * y * y == 5 * n
                    r = ((x * x - 1) // 40) % width
                    s = ((y * y - 1) // 40) % (width // 4)
                    assert (r + 4 * s) % width == address
                    assert r not in support
                    support.add(r)
                assert seen <= support and len(support) == len(seen) + 1
                assert not fresh.intersection(support - seen)
                fresh.update(support - seen)
                seen = support
        assert len(fresh) == width // 4
    return width**2 // 4


def unary(width, length, high):
    """The actual low unary sections as increasing lists of renumbered exponents."""
    sections = [[] for _ in range(width)]
    for root in range(1, isqrt(40 * width * length) + 1, 2):
        if root % 10 not in (1, 9):
            continue
        exponent = (root * root - 1) // 40
        if high and exponent % high == 0:
            continue
        sections[exponent % width].append(exponent // width)
    return sections


def add(rows, value):
    while value:
        key = value.bit_length()
        if key not in rows:
            rows[key] = value
            break
        value ^= rows[key]


def direct_rank(d, low, stride=1):
    """Rank all the shifted products, including arbitrary off-diagonal terms."""
    width = 1 << d
    high = 2 * width if low else 0
    length = 15360 * stride
    first = unary(width, length, high)
    second = unary(width // 4, length, high)
    mask = (1 << length) - 1
    residue = (2 * pow(width * stride, -1, 15) % 15) * stride
    stripe = (mask // ((1 << (15 * stride)) - 1)) << residue
    exact = {}
    other = {}
    tested = []
    count = 0
    for r, left in enumerate(first):
        for s, right in enumerate(second):
            value = 0
            column = sum(1 << j for j in right)
            for index in left:
                value ^= column << index
            for shift in range(3):
                word = (value << shift) & mask
                add(exact, word)
                count += 1
                if (r + 4 * s - width * shift) % 15:
                    add(other, word & stripe)
                else:
                    tested.append(word & stripe)
    before = len(other)
    for value in tested:
        add(other, value)
    assert len(exact) == count and len(other) - before == len(tested)
    print(
        "d, low, stride, full, masked independent, other rank",
        d,
        low,
        stride,
        count,
        len(tested),
        before,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    bounds()
    scalar_classes()
    print("Gaussian witnesses", sum(witness_rank(d) for d in range(3, 8)))
    for d in (3, 4, 5):
        for low in (False, True):
            direct_rank(d, low)
        direct_rank(d, True, 8)
    direct_rank(4, True, 16)

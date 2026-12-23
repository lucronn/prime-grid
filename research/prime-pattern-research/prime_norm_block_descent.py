"""Exact parity descent on translated squares, masked tape width and padded clips."""

from collections import Counter
from itertools import product
from random import Random

from flint import fmpz

from prime_norm_cyclic_order import order, support
from prime_norm_half_jump import positive
from prime_norm_matched_roots import f, g


def rotate(word, shift, size):
    shift %= size
    return ((word << shift) & ((1 << size)-1)) | (word >> (size-shift))


def reverse(word, width):
    return sum((word >> i & 1) << (width-1-i) for i in range(width))


def branch(e, v):
    return f(2*v+e)


def repeat(word, length, size):
    return word*(((1 << size)-1)//((1 << length)-1))


def binary_isometries():
    stats = Counter()
    for q in (4, 8, 16):
        for word in range(1 << q):
            exponents = [j for j in range(q) if word >> j & 1]
            expected = order(word, q)
            for mapper in (g, lambda j: branch(0, j), lambda j: branch(1, j), lambda j: j ^ (3*j << 1)):
                actual = support(map(mapper, exponents), q)
                assert order(actual, q) == expected
                stats["orders"] += 1
            control = support((1-j if j < 2 else j for j in exponents), q)
            stats["nondyadic errors"] += order(control, q) != expected
    assert stats["nondyadic errors"]
    print("permutations", dict(stats))


def cell_tables():
    stats = Counter()
    for m, e, (x, y) in product((2, 4, 8, 16, 32), (0, 1), ((0, 0), (-3, 5), (7, -8))):
        for power in range(m.bit_length()-1):
            c = 2**power
            for i, j in product(range(c), repeat=2):
                values = [branch(e, x+a)+g(y+b)
                          for a in range(i, m, c) for b in range(j, m, c)]
                direct = support(values, 2*m)
                initial = branch(e, x+i)+g(y+j)
                predicted = (initial+c*(e ^ (c == 1))) % (2*c)
                assert direct == repeat(1 << predicted, 2*c, 2*m)
                stats["residue cells"] += 1
                stats["all target bits"] += 2*m
                stats["missing correction"] += predicted != initial % (2*c)
    for x, y in ((-3, -2), (-2, -3)):
        carries = [(branch(0, v)+g(t)-2)//4 for v in range(x, x+4) for t in range(y, y+4)
                   if (branch(0, v)+g(t)-2) % 4 == 0]
        assert sum(carries) == 31 and sum(c % 2 == 0 for c in carries) == 3
        assert sum(c % 4 == 0 for c in carries) % 2 == (x == -3)
        print("collision", x, y, carries)
    print("cells", dict(stats))


def masked_table(q, m, c, x0, x1, y, a0, a1, b):
    t_values = [g(y+i) for i in range(m) if b >> (i % c) & 1]
    return support((branch(e, x+i)+t for e, x, a in ((0, x0, a0), (1, x1, a1))
                    for i in range(m) if a >> (i % c) & 1 for t in t_values), q)


def check_masks(q, m, c, origins, masks, stats):
    x0, x1, y = origins
    a0, a1, b = masks
    assert b
    shift = (1-m-x0-x1-pow(3, -1, q)) % q
    difference = a0 ^ rotate(reverse(a1, c), shift, q)
    predicted = min(q, 2*m-2*c+order(difference, q)+order(b, q))
    actual = masked_table(q, m, c, x0, x1, y, a0, a1, b)
    assert order(actual, q) == predicted
    stats["masks"] += 1
    wrong = a0 ^ rotate(a1, shift, q)
    stats["reversal errors"] += min(q, 2*m-2*c+order(wrong, q)+order(b, q)) != predicted
    width = q-predicted
    if q >= 8*m:
        assert not width or width >= q//2-2*m+2
        stats["deep"] += 1
        return
    small = order(difference, q) >= 2*m
    assert (width <= m) == small
    if not small:
        assert width >= m+2
        stats["wide"] += 1
        stats["lower equality"] += width == m+2
        return
    if difference == 0:
        assert not actual
        stats["vanish"] += 1
        return
    assert width == 2*c-order(a0, q)-order(b, q) <= 2*c
    short = masked_table(2*c, c, c, x0, x1, y, a0, 0, b)
    if c == 1:
        short = rotate(short, 1, 2)
    assert actual == repeat(short, 2*c, q)
    stats["descents"] += 1
    stats["upper equality"] += width == 2*c


def masks():
    stats = Counter()
    rng = Random(221)
    for m, c in ((2, 1), (4, 2), (8, 4)):
        for q in (4*m, 8*m):
            for delta in (0, m, 2*m, 1, -1):
                origins = (-3, 4-m-pow(3, -1, q)-delta, 2)
                for bits in product(range(1 << c), range(1 << c), range(1, 1 << c)):
                    check_masks(q, m, c, origins, bits, stats)
    for m, c in ((16, 4), (16, 8), (32, 16)):
        for q in (4*m, 8*m, 16*m):
            for j in range(72):
                origins = tuple(rng.randrange(-m, m) for _ in range(3))
                a0, a1, b = [rng.randrange(1, 2**c) for _ in range(3)]
                if j % 3 == 1:
                    x0, x1, y = origins
                    origins = x0, 1-m-x0-pow(3, -1, q)-q//2, y
                    a1 = reverse(a0, c)
                check_masks(q, m, c, origins, (a0, a1, b), stats)
    assert all(stats[k] for k in ("reversal errors", "descents", "vanish", "lower equality", "upper equality"))
    print("masked", dict(stats))


def padding():
    stats = Counter()
    for k in (6, 8, 10):
        q = 2**k
        m = q//4
        x, y = (-5*m+2)//6, -m//2
        assert 3*(2*x+m-1)+1 == -2*m and x % 2 and y % 2 == 0
        lower = 2*x
        assert min(f(lower-1), f(lower+2*m), g(y-1), g(y+m)) > (q*q-31)//96
        tape = masked_table(q, m, 1, x, x, y, 1, 1, 1)
        assert tape == sum(1 << j for j in range(0, q, 2))
        centered = masked_table(q, m, 1, -m//2, -m//2, y, 1, 1, 1)
        assert q-order(centered, q) >= m+2
        norms = positive(q*q)
        full = Counter(f(u)+g(t) for u in range(lower, lower+2*m) for t in range(y, y+m))
        residues = Counter()
        for degree, count in full.items():
            residues[degree % q] += count
        for rho in range(1, (q*q-31)//96+1, 2):
            label = 96*rho+31
            assert full[rho] == norms[label]
            if fmpz(label).is_prime():
                assert full[rho] == 1 and not (tape >> (rho % q) & 1)
                aliases = residues[rho % q]-full[rho]
                assert aliases % 2 == 1
                stats["lost primes"] += 1
                stats["unwanted"] += aliases
        stats["physical shape targets"] += q
    assert stats["lost primes"]
    print("padding", dict(stats))


if __name__ == "__main__":
    binary_isometries()
    cell_tables()
    masks()
    padding()

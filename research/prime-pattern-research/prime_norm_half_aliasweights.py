"""Check dyadic orders on exact signed boxes, sliced aliases and mixed row weights."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product

from prime_norm_half_jump import first, second
from theta_decode import Field


FIELD = Field(22)
ADDRESS = ((1 << 22)-1) << 1
LAST = ((1 << 22)-1) << 23


def leading(values):
    """First nonzero coefficient at X=1 using X^n=(1+X)^n+1 for dyadic n."""
    level = 0
    while len(values) > 1:
        half = len(values)//2
        reduced = [a ^ b for a, b in zip(values[:half], values[half:])]
        if any(reduced):
            values = reduced
        else:
            level += half
            values = values[half:]
    return level+int(not values[0]), values[0]


def rank(words):
    pivots = {}
    for word in words:
        while word:
            bit = word.bit_length()
            if bit not in pivots:
                pivots[bit] = word
                break
            word ^= pivots[bit]
    return len(pivots)


def single(k, q, shift=0):
    u, v = 2**(k-2), 2**(k-3)
    hist = [0]*q
    ys = [second(s) for s in range(-v//2, v//2)]
    for r in range(-u//2+shift, u//2+shift):
        x = first(r)
        for y in ys:
            hist[(x+y) % q] ^= 1
    return hist


def panels():
    stats = Counter()
    for k in range(6, 13):
        u, v = 2**(k-2), 2**(k-3)
        q = 2**(k+1)
        hist = single(k, q)
        translated = single(k, q, 1)
        for size, polynomial, expected in ((u, first, 1), (v, second, 0)):
            carry = sum(polynomial(i)//size for i in range(-size//2, size//2))
            assert carry % 2 == expected
            stats["permutation carries"] += 1
        while q:
            assert leading(hist)[0] == min(q, u+v-2)
            if q == 2*u:
                for e in range(1, k-2):
                    step = 2**e
                    span = v//step
                    for c in range(step):
                        section = hist[c::step]
                        expected = 3*span-1
                        assert (leading(section)[0] == expected) == (c % 2 == 1)
                        assert (leading(translated[c::step])[0] == expected) == (c % 2 == 0)
                        stats["slices"] += 1
                        if c % 2:
                            assert sum(section) == 2*span
                            for i, value in enumerate(section):
                                assert value ^ section[(i+span) % len(section)] == 1
                                stats["anti-period"] += 1
            stats["precisions"] += 1
            q //= 2
            hist = [a ^ b for a, b in zip(hist[:q], hist[q:])]
            translated = [a ^ b for a, b in zip(translated[:q], translated[q:])]
    print("box", dict(stats))


@cache
def tag(row, i, n):
    if not row:
        return 1 ^ (i << 1) ^ (FIELD.power(i, 3) << 23)
    return (i+(row-1)*(n//2)) << 23


def mixed():
    stats = Counter()
    for k, step in ((8, 2), (9, 4), (10, 4), (11, 8)):
        v = 2**(k-3)//step
        size = 4*v
        c = max(1, step//2-1)
        section = single(k, size*step)[c::step]
        for n, gap, starts in product((4, 8, 16), (1, 2, 3, 8, v, size),
                                      ((0, 0, 0), (1, 2, 3), (0, 8, 16), (0, -3, 5))):
            rows = [[0]*size for _ in range(3)]
            labels = []
            step_order = gap & -gap
            for row, start in enumerate(starts):
                for i in range(n if row == 0 else n//2):
                    position = (-start-gap*i) % size
                    word = tag(row, i, n)
                    rows[row][position] ^= word
                    labels.append((position, word))
            base = (n//4-1)*step_order
            only_b = [x ^ y for x, y in zip(rows[1], rows[2])]
            vanish = starts[1]-starts[2]
            extra = vanish & -vanish if vanish else size
            b_order = min(size, base+extra, (n//2-1)*step_order)
            assert leading(only_b)[0] == b_order
            assert all(leading(row)[0] == min(base, size) for row in rows)
            stats["B fusion"] += b_order > base
            weights = [x ^ y for x, y in zip(rows[0], only_b)]
            polar = FIELD.power(n//4, 3) ^ FIELD.power(n//2, 3) ^ FIELD.power(3*n//4, 3)
            assert leading(weights) == (min(size, base), (polar << 23) if base < size else 0)
            no_cross = [x & ~LAST for x in rows[0]]
            for i in range(n):
                for j in range(n.bit_length()-1):
                    if (i >> j) & 1:
                        no_cross[(-starts[0]-gap*i) % size] ^= FIELD.power(1 << j, 3) << 23
            stats["cross errors"] += leading(no_cross)[0] != min(base, size)
            output = [0]*size
            for position, word in labels:
                for i, bit in enumerate(section):
                    if bit:
                        output[(i+position) % size] ^= word
            for mask, factor in ((1, n-1), (ADDRESS, n//2-1), (LAST, n//4-1)):
                order = min(size, 3*v-1+factor*step_order)
                assert leading([w & mask for w in output])[0] == order
                stats["word orders"] += 1
            assert (not any(output)) == (base >= v+1)
            stats["zero panels"] += not any(output)
            if n > 4:
                assert output == output[v:]+output[:v]
                stats["mixed periodic"] += 1
            if len({i % v for i, _ in labels}) == len(labels):
                assert rank(output) == rank(word for _, word in labels)
                stats["full rank"] += 1
            if k == 8:
                direct = [0]*size
                for r, s in product(range(-32, 32), range(-16, 16)):
                    value = first(r)+second(s)-c
                    if value % step:
                        continue
                    for row, start in enumerate(starts):
                        for i in range(n if row == 0 else n//2):
                            direct[(value//step-start-i*gap) % size] ^= tag(row, i, n)
                assert output == direct
                stats["direct words"] += size
            stats["panels"] += 1
    assert stats["B fusion"] and stats["cross errors"] and stats["full rank"]
    print("mixed", dict(stats))


def levels():
    stats = Counter()
    for k, step in ((9, 4), (10, 4), (11, 8)):
        v = 2**(k-3)//step
        size = 16*v
        section = single(k, size*step)[step//2-1::step]
        for n, gap in product((4, 8, 16), (1, 3, 5)):
            if 2*n > v:
                continue
            top = [0]*size
            labels = []
            for row, start in enumerate((0, n, 3*n//2)):
                for i in range(n if row == 0 else n//2):
                    word = tag(row, i, n)
                    labels.append(word)
                    for t, bit in enumerate(section):
                        if bit:
                            top[(t-gap*(start+i)) % size] ^= word
            middle = [a ^ b for a, b in zip(top[:8*v], top[8*v:])]
            low = [a ^ b for a, b in zip(middle[:4*v], middle[4*v:])]
            joint = [a ^ (b << 45) ^ (c << 90) for a, b, c in zip(top, middle*2, low*4)]
            width = rank(labels)
            assert rank(top) == width and rank(joint) == 3*width
            assert rank(x | (1 << 135) for x in joint) == 3*width+1
            for x, y in ((top, middle*2), (top, low*4), (middle, low*2)):
                assert rank(a ^ b for a, b in zip(x, y)) == width
                stats["difference ranks"] += 1
            stats["joint ranks"] += 1
    print("levels", dict(stats))


def physical():
    k, d = 166_096_420, 117_521_799
    n = 2**22
    basis = [tag(0, 0, n)]
    for i in range(22):
        basis.extend((tag(0, 2**i, n), tag(1+(i == 21), (2**i) % (n//2), n)))
    assert len(basis) == rank(basis) == 45
    rho = Fraction("0.03240017066179")
    lower = Fraction("0.69314718")
    for hidden, threshold in ((179, "0.497513"), (d+397, "0.00000076")):
        bound = 2/(rho*lower*hidden)
        assert bound < Fraction(threshold)
        print("hidden, ceiling", hidden, float(bound))
    assert (2**46+2**21)*2**65 < 2**112
    print("basis", rank(basis), "slope threshold upper bound", k-d-18)


if __name__ == "__main__":
    panels()
    mixed()
    levels()
    physical()

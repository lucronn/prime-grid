"""Sparse binary masks and the Hermitian cube lift for signed norm parity."""

from bisect import bisect_left
from collections import Counter
from itertools import combinations
from math import comb, isqrt
from random import Random

from prime_norm_window_wheel_parityblocks import lengths


# Field elements a + b*w are encoded by a + 2*b, with w^2 = w + 1.
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
BAR = (0, 1, 3, 2)


def spread(index):
    """Put the binary digits at base-four places."""
    out = 0
    for j in range(index.bit_length()):
        out += ((index >> j) & 1) << (2*j)
    return out


def split(index, d):
    a = b = 0
    for j in range(d):
        a |= ((index >> (2*j)) & 1) << j
        b |= ((index >> (2*j+1)) & 1) << j
    return a, b


def mask(indices, d):
    rows = [0]*(1 << d)
    cols = rows.copy()
    for index in indices:
        a, b = split(index, d)
        rows[a] ^= 1 << b
        cols[b] ^= 1 << a
    return rows, cols


def prefix(k, d):
    # Without forming any individual ranks, each line is an initial segment.
    digits = [spread(i) for i in range(1 << d)]
    rows = [(1 << bisect_left(digits, (k-a+1)//2))-1 for a in digits]
    cols = [(1 << bisect_left(digits, k-2*b))-1 for b in digits]
    return rows, cols


def packed_rank(rows, cols=None):
    """Eliminate on two packed binary planes over F4, or on F2 if cols absent."""
    base = {}
    for i, row in enumerate(rows):
        lo, hi = (row, 0) if cols is None else (cols[i], row ^ cols[i])
        while lo | hi:
            j = (lo | hi).bit_length()-1
            bit = 1 << j
            if not lo & bit:  # pivot w, multiply by w^2
                lo, hi = lo ^ hi, lo
            elif hi & bit:  # pivot w^2, multiply by w
                lo, hi = hi, lo ^ hi
            if j not in base:
                base[j] = lo, hi
                break
            a, b = base[j]
            lo ^= a
            hi ^= b
    return len(base)


def factor(rows, cols):
    """Independent scalar elimination, used only on small matrices."""
    n = len(rows)
    h = [[2*((rows[i] >> j) & 1) ^ 3*((cols[i] >> j) & 1)
          for j in range(n)] for i in range(n)]
    vectors = []
    while any(any(row) for row in h):
        pivot = next((i for i in range(n) if h[i][i]), None)
        if pivot is not None:
            v = [row[pivot] for row in h]
        else:
            i, j = next((i, j) for i in range(n) for j in range(i+1, n) if h[i][j])
            c = MUL[2][BAR[h[i][j]]]
            v = [row[i] ^ MUL[c][row[j]] for row in h]
        for i, a in enumerate(v):
            if a:
                for j, b in enumerate(v):
                    h[i][j] ^= MUL[a][BAR[b]]
        vectors.append(v)
        assert len(vectors) <= n
    assert len(vectors) == packed_rank(rows, cols)
    return vectors


def trace(value):
    return value >> 1


def recover(vectors, d, weight):
    out = [0]*4**d
    for v in vectors:
        terms = [(spread(i), a) for i, a in enumerate(v) if a]
        for i, a in terms:
            for j, b in terms:
                out[i+2*j] ^= trace(MUL[weight][MUL[a][BAR[b]]])
    return out


def prefix_products(k):
    """Each descending set bit contributes one binary rectangle."""
    for j in reversed(range(k.bit_length())):
        if k & (1 << j):
            start = (k >> (j+1)) << (j+1)
            a, b = split(start, (k.bit_length()+1)//2)
            yield range(a, a+(1 << ((j+1)//2))), range(b, b+(1 << (j//2)))


def check_mask(indices, d, stats):
    rows, cols = mask(indices, d)
    vectors = factor(rows, cols)
    target = [int(i in indices) for i in range(4**d)]
    assert recover(vectors, d, 2) == target
    stats["wrong trace"] += recover(vectors, d, 1) != target
    stats["transposed"] += recover(vectors, d, 3) != target
    assert len(vectors) <= 2*packed_rank(rows)
    sparse = []
    for i, row in enumerate(rows):
        if row:
            for c in (1, 2):
                sparse.append([int(i == j) ^ (c if row & (1 << j) else 0)
                               for j in range(len(rows))])
    assert recover(sparse, d, 2) == target
    assert sum(bool(x) for v in sparse for x in v) <= 2*(len(indices)+sum(map(bool, rows)))
    stats["matrices"] += 1
    return vectors


def square_cube(vectors, top, stride):
    # Coefficient of the actual cube, independent of the mask reconstruction.
    out = 0
    for v in vectors:
        operand = {}
        for j, c in enumerate(v):
            offset = stride*spread(j)
            if not c or offset >= top:
                continue
            for x in range(1, isqrt(top-offset)+1):
                at = x*x+offset
                operand[at] = operand.get(at, 0) ^ c
        for n, value in operand.items():
            out ^= MUL[operand.get(top-2*n, 0)][BAR[value]]
    return trace(MUL[2][out])


def miniature():
    stats = Counter()
    for word in range(16):
        check_mask({i for i in range(4) if word & (1 << i)}, 1, stats)
    for k in range(257):
        selected = set(range(k))
        assert mask(selected, 4) == prefix(k, 4)
        vectors = check_mask(selected, 4, stats)
        products = list(prefix_products(k))
        assert {spread(a)+2*spread(b) for left, right in products
                for a in left for b in right} == selected
        assert len(vectors) <= 2*k.bit_count()
        if k and not k & (k-1):
            assert len(vectors) == 1+(k.bit_length()-1) % 2

    rng = Random(20261220)
    for v in (0, 144):
        for w in (1, 3):
            top = 17+72*(v+15*w)
            stride = 72*w
            flags = []
            for i in range(16):
                n = 17+72*(v+i*w)
                count = sum(isqrt(n-2*y*y)**2 == n-2*y*y
                            for y in range(1, isqrt(n//2)+1))
                flags.append(count % 2)
            # The two additional slots are dummies. Include blank and full lists.
            for size in range(19):
                slots = [i for i in rng.sample(range(18), size) if i < 16]
                indices = {15-i for i in slots}
                vectors = check_mask(indices, 2, stats)
                want = sum(flags[i] for i in slots) % 2
                assert square_cube(vectors, top, stride) == want
                stats["wrong orientation"] += sum(flags[i] for i in indices) % 2 != want
                stats["gap removed"] += sum(flags[:len(slots)]) % 2 != want
                stats["answers"] += 1
    assert all(stats[key] for key in ("wrong trace", "transposed", "wrong orientation", "gap removed"))
    print("finite", dict(stats))


def report(name, rows, cols):
    # On 2^19 raw positions, the last half of the columns are identically zero.
    k = sum(r.bit_count() for r in rows)
    assert not any(cols[512:])
    rank = packed_rank(rows, cols)
    ordinary = packed_rank(rows)
    cross = packed_rank(rows[512:])
    assert 2*cross <= rank <= 2*ordinary
    print(name, "positions", k, "binary", ordinary, "Hermitian", rank,
          "cross", cross, "active rows", sum(bool(x) for x in rows))


def target():
    rng = Random(20261220)
    plan = lengths(226514, 174)
    assert sum(plan) == 226514 and plan[:16] == [1378]*16
    for k in (1024, 1377, 1378, 2048, 226514, 524288):
        rows, cols = prefix(k, 10)
        report("prefix", rows, cols)
        sizes = [(len(a), len(b)) for a, b in prefix_products(k)]
        print("  rectangles", len(sizes), "total factor support",
              sum(a+b for a, b in sizes))
        side = max(a for a in range(1, isqrt(k)+1) if k % a == 0)
        other = k//side
        # In half-stride units: left shifts 2i, right shifts side*j,
        # with the latter doubled by Frobenius.
        if k <= 2048:
            assert {2*i+2*side*j for i in range(side)
                    for j in range(other)} == set(range(0, 2*k, 2))
        print("  integer rectangle", side, other, "support", side+other)
    for k in (1024, 1377, 1378):
        chosen = rng.sample(range(2**19), k)
        report("irregular", *mask({2**19-1-i for i in chosen}, 10))
    # Physical support estimate, expressed entirely in bit lengths.
    assert 10+16+166096404//2 < 166096399
    assert 8*320*10**9*31557600 < 2**67


def sparse_probability():
    # Count possible encodings, including one arbitrary global orientation
    # and shift. The event also requires at least 1,300 real positions.
    mass = comb(364989, 78)
    denominator = comb(364989, 1377)
    for name, count in (("Cantor", 6144**925), ("binary", 2**(21*560))):
        numerator = mass * count * 2**20 * 16 * 163
        bits = (denominator//numerator).bit_length()-1
        # Relative likelihood of the finite shuffle is at most 1+2^-85.
        assert bits > 100 and (numerator*(2**85+1) << bits) < denominator*2**85
        print("whole-schedule joint bound", name, "below 2^-", bits)
        # Even if any union of earlier blank bulk queries may be added,
        # conditional on at least 300,000 live positions in this panel.
        folded = count * 2**20 * 16 * 163 * 2**162
        choices = comb(300000, 1300)
        reuse_bits = (choices//folded).bit_length()-1
        assert (folded*(2**85+1) << reuse_bits) < choices*2**85
        print("with earlier blank bulk blocks, below 2^-", reuse_bits)
    # Exhaust small padded laws and count each specified real set.
    for live in range(9):
        t = max(live, 6)
        counts = Counter(tuple(i for i in choice if i < live)
                         for choice in combinations(range(t), 4))
        for chosen, count in counts.items():
            assert count == comb(t-live, 4-len(chosen))
            if len(chosen) >= 3:
                assert count*comb(6, 4) <= comb(6, 1)*comb(t, 4)


if __name__ == "__main__":
    miniature()
    target()
    sparse_probability()

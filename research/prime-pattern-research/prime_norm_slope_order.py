"""Finite checks for exact slope elimination and its promise-domain limit."""

from collections import Counter
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, product
from math import comb, isqrt
from operator import xor
from random import Random

from prime_norm_half_tags import recurrence
from primitive import multiply


K = 166_096_420
BITS = K+400


def inert_supply(lo, hi):
    log2 = F(".69315")
    root_lo = isqrt(1 << lo)+1
    root_hi = isqrt(1 << hi)+1
    return int((2**hi-2**lo)/(2*hi*log2)-log2*(hi*root_hi+lo*root_lo))


def physical():
    exponent = K+366
    assert inert_supply(25, 33)-1 > exponent
    assert (2*(2**33-1)+1) < 2**(BITS-exponent)
    print("inert lower", inert_supply(25, 33), "scalar exponent", exponent)
    for d in (21, 22):
        width = 2**d
        window = exponent-2*d
        order = exponent-1-d
        assert width*2**(order-window)+comb(width, 2) < 2**(exponent-window)
        assert K+368 > window
        print("width bits", d, "order log2", order, "window log2", window,
              "common and sparse fraction logs below", d-window, 2*d-1-window)


def twist_test():
    stats = Counter()
    for r in range(1, 6):
        for taps, seed in product(range(2**r), repeat=2):
            state = seed
            bits = []
            for _ in range(r+11*128):
                bits.append(state & 1)
                state = (state >> 1) | (((state & taps).bit_count() & 1) << (r-1))
            for p in (5, 11):
                for offset in range(p):
                    seq = bits[r+offset::p][:128]
                    first = [j for j, bit in enumerate(seq[:2*r]) if bit]
                    support = {j % p for j, bit in enumerate(seq) if bit}
                    for t in range(p):
                        stats["checked"] += 1
                        if all(j % p == t for j in first):
                            assert support <= {t}
                            stats["extended"] += 1
                        elif all(j % p == t for j in first if j < r):
                            stats["short failure"] += 1
    assert 0 < stats["short failure"] and stats["extended"] > 0
    print("twist", dict(stats))


@cache
def determinant(rows, columns):
    if not columns:
        return 1
    return reduce(xor, (multiply(rows[0][col], determinant(rows[1:], columns[:j]+columns[j+1:]))
                        for j, col in enumerate(columns) if rows[0][col]), 0)


def pivot(rows, columns):
    for size in range(min(len(rows), len(columns)), 0, -1):
        for row_ids in combinations(range(len(rows)), size):
            chosen = tuple(rows[j] for j in row_ids)
            for cols in combinations(columns, size):
                det = determinant(chosen, cols)
                if det:
                    return row_ids, cols, det
    return (), (), 1


def apply(poly, bits):
    """X shifts forward, so a polynomial reads higher bits of the same tape."""
    value = 0
    while poly:
        term = poly & -poly
        value ^= bits >> (term.bit_length()-1)
        poly -= term
    return value


def panel(slopes, masks, tapes, stats):
    n = len(tapes)
    columns = tuple(range(n))
    rows = tuple(tuple(1 << (i*h) if mask >> i & 1 else 0 for i in columns)
                 for h, mask in zip(slopes, masks))
    row_ids, pivots, det = pivot(rows, columns)
    selected = tuple(rows[j] for j in row_ids)
    outputs = [reduce(xor, (apply(v, tape) for v, tape in zip(row, tapes))) for row in selected]
    degree = max(slopes)*comb(n, 2)
    prefix = (1 << (512-degree))-1
    assert det.bit_length()-1 <= degree
    isolated = 0
    for i in columns:
        rank_without = len(pivot(rows, tuple(c for c in columns if c != i))[0])
        if i not in pivots:
            assert rank_without == len(pivots)
            continue
        others = tuple(c for c in pivots if c != i)
        coeff = [determinant(selected[:j]+selected[j+1:], others) for j in range(len(selected))]
        combined = [reduce(xor, (multiply(v, row[c]) for v, row in zip(coeff, selected)))
                    for c in columns]
        assert combined[i] == det and max(combined).bit_length()-1 <= degree
        exact = all(not combined[c] for c in columns if c != i)
        assert exact == (rank_without < len(pivots))
        if exact:
            recovered = reduce(xor, (apply(v, out) for v, out in zip(coeff, outputs)))
            assert (recovered ^ apply(det, tapes[i])) & prefix == 0
            isolated += 1
            missing = next(j for j, v in enumerate(coeff) if v)
            stats["lost cofactor"] += bool(apply(coeff[missing], outputs[missing]) & prefix)
    stats["panels"] += 1
    stats["extractions"] += isolated
    if not isolated:
        stats["no coordinate"] += 1
        assert len(slopes) <= comb(n, 2)
        if len(set(masks)) == 1:
            assert len(slopes) < masks[0].bit_count()


def elimination():
    stats = Counter()
    rng = Random(210)
    for n in range(2, 7):
        tapes = [rng.getrandbits(512) for _ in range(n)]
        if n <= 3:
            for size in range(1, 5):
                for slopes in combinations(range(4), size):
                    for masks in product(range(1, 2**n), repeat=size):
                        panel(slopes, masks, tapes, stats)
        else:
            for _ in range(5):
                panel(range(n), [rng.randrange(1, 2**n) for _ in range(n)], tapes, stats)
            panel(range(n), [2**n-1]*n, tapes, stats)
        determinant.cache_clear()
    assert stats["no coordinate"] > 0
    print("polynomial", dict(stats))


def crossings():
    count = 0
    for n in range(2, 11):
        c = 3*n*n
        top = c*(n-1)**2+(n-1)**3
        degrees = [top-c*i*i-i**3 for i in range(n)]
        slopes = set()
        for i, j in combinations(range(n), 2):
            h = c*(i+j)+i*i+i*j+j*j
            assert degrees[i]+i*h == degrees[j]+j*h
            assert h not in slopes and h < 7*n**3
            slopes.add(h)
            count += 1
        assert len(slopes) == comb(n, 2)
    # Equal rows remain dependent for repeated slopes, a zero row gives no constraint.
    assert not determinant(((1, 2), (1, 2)), (0, 1))
    assert not determinant(((1, 1), (0, 0)), (0, 1))
    # At distinct h, allowing a coefficient X^h makes both entries equal.
    assert not determinant(((1, 1), (2, 2)), (0, 1))
    print("sharp crossings", count)


def small_mark(label):
    count = 0
    for x in range(1, isqrt((label-3)//4)+1):
        triple = label-4*x*x
        count += triple == 3*isqrt(triple//3)**2
    prime = all(label % p for p in range(2, isqrt(label)+1))
    assert (count % 2 == 1) == prime
    return count


def promise_controls():
    first = [small_mark(313759+3360*a) for a in range(8)]
    second = [small_mark(313759+3360*(1267+a)) for a in range(10)]
    assert first == [0, 0, 0, 2, 0, 2, 0, 1]
    assert second == [0, 1, 2, 1, 2, 1, 2, 1, 2, 1]
    bits = [v % 2 for v in first]
    assert all(not recurrence(bits, r) for r in range(8))
    for b in (0, 2):
        words = [2*(a % 2) for a in range(8)]
        assert recurrence(words, 2)
        true = [bits[a] ^ (2*(second[a+b] % 2)) for a in range(8)]
        assert Counter(v.bit_count() for v in true) == {0: 4, 1: 3, 2: 1}
        assert [a for a in range(8) if words[a] != true[a]] == [7]
    print("small promise", first, second)
    length = 65536
    for slope in range(4):
        # Encode every slot as a bit plane. All real tape indices are below length+9.
        repeats = ((1 << (length+64))-1)//(2**64-1)
        planes = [sum(1 << ((base+j-i*slope) % 64) for j in range(4))*repeats
                  for i, base in enumerate((16, 0, 32, 48))]
        assert all(not x & y for x, y in combinations(planes, 2))
        impulse = 1 << (length//2)
        assert planes[1] & impulse
        assert all(((plane >> 64) ^ plane) & ((1 << (length-64))-1) == 0 for plane in planes)
        true_zero = planes[0] ^ impulse
        assert ((true_zero >> 64) ^ true_zero) & ((1 << (length-64))-1)
    print("periodic control", length, "one changed double per slope")


if __name__ == "__main__":
    physical()
    twist_test()
    elimination()
    crossings()
    promise_controls()

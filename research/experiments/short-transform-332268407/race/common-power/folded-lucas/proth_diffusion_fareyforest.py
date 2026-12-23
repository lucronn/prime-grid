"""Exchange the square and nonsquare determinants in the four-height calculation."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_farey import children
from proth_diffusion_fareycross import HEIGHTS, label
from proth_diffusion_fareyend import correction, endpoints, select
from proth_diffusion_fareywall import alternatives, rows, strict_counts


def inserted(p, level):
    """All roots with equal even entries, plus the sole distinct seed at level one."""
    if level == 1:
        if p == 5:
            yield 1, 2, 6
        return
    if level == 2 and p in (5, 7):
        yield p-4, 8, 8
    for d in sorted({1, p}):
        x = (p//d << (2*level-2))-d
        if x > 0:
            yield x, 2*d, 2*d


def nodes(p, level):
    yield from inserted(p, level)
    if level > 1:
        for node in nodes(p, level-1):
            yield from children(*node)


def direct(p, level):
    """Independent positive triples by y and x, with z solved linearly."""
    total = p << (2*level)
    for y in range(2, isqrt(total)+1, 2):
        for x in range(1, (total-y*y)//(2*y)+1, 2):
            z, rem = divmod(total-x*y, x+y)
            if not rem and z % 2 == 0:
                yield x, y, z


def terminal(t, age):
    x, y, _ = t
    if age == 0:
        return int(y % 4 == 0 and x % 32 in (1, 31))
    if age == 2:
        return int((y % 8 == 4 and x % 16 in (1, 15))
                   or (y % 16 == 8 and x % 8 in (3, 5)))
    return int(age == 3 and y % 8 == 4 and x % 8 in (3, 5))


def explicit(node, age):
    value = terminal(node, age)
    if age:
        for child in children(*node):
            value ^= explicit(child, age-1)
    return value


@cache
def square_rows(k):
    """Mixed rows of square discriminant only."""
    return [(a, b, c) for a, b, c in rows(k)
            if (a-b-c)**2-4*b*c == 4**(k+1)]


def reversal(t, k):
    x, y, z = t
    return sum((a*x+b*y+c*z) % 32 in (1, 31) for a, b, c in square_rows(k)
               if b < 0 and b % 2) % 2


def key(t):
    return tuple(i % 32 for i in t)


STATES = [(x, y, -x*y*pow(x+y, -1, 32) % 32)
          for x in range(1, 32, 2) for y in range(0, 32, 2)]


def certificate():
    previous = {t: terminal(t, 0) for t in STATES}
    sizes = []
    for age in range(1, 6):
        k = age-1
        current = {}
        for x, y, z in STATES:
            value = terminal((x, y, z), age)
            for a, b in ((y, z), (z, y)):
                left, right = alternatives(x, a, b)
                assert previous[key(left)] ^ previous[key(right)] == reversal((x, a, b), k)
                value ^= previous[key(left)]
            current[x, y, z] = value
            if k >= 2:
                total = 0
                for i, j, m in alternatives(x, y, z):
                    total ^= reversal((i, j, m), k-1) ^ reversal((i, m, j), k-1)
                assert total == reversal((x, y, z), k)
        sizes.append((len(square_rows(k)), sum(reversal(t, k) for t in STATES),
                      sum(current.values())))
        previous = current
    print("Row, reversal and offset weights", sizes)
    assert sizes == [(2, 32, 48), (8, 96, 96), (26, 128, 64),
                     (78, 128, 0), (214, 0, 0)]
    for d in HEIGHTS:
        root = (2**28-d, 2*d, 2*d)
        values = [explicit(root, j) for j in range(11)]
        assert values == [0, 0, 0, int(d != 3), int(d in (1, 7))]+[0]*6


@cache
def indexed(k, all_heights=False):
    """At a fixed cut each residue state needs only the already marked rows."""
    tests = rows(k) if all_heights else square_rows(k)
    return {(x, y): [(a, b, c) for a, b, c in tests
                     if (a*x+b*y+c*z) % 32 in (1, 31)]
            for x, y, z in STATES}


def evaluate(p, level, k, all_heights=False):
    table = indexed(k, all_heights)
    hits = 0
    for x, y, z in nodes(p, level):
        if y == z:
            continue
        parity = 0
        for a, b, c in table[x % 32, y % 32]:
            parity ^= a*x+b*y+c*z < 0
        hits += parity
    return hits


def controls():
    checked = masks = subtrees = 0
    for p, size in zip(HEIGHTS, (1, 2, 4, 2)):
        for level in range(1, 12):
            tree = list(nodes(p, level))
            if level >= 2:
                assert len(tree) == size << (level-2)
            if level <= 8:
                assert sorted(tree) == sorted(direct(p, level))
                checked += len(tree)
            if level >= 7:
                by_layer = [0]*(level-1)
                for x, y, z in tree:
                    v = (y & -y).bit_length()-1
                    if v >= 2:
                        assert v <= level-2
                        by_layer[v] ^= label(x)
                for r in range(2, level-1):
                    assert by_layer[r] == correction(p, 1 << r, 1 << (level-r))
                    masks += 1
            if level == 8:
                for k in (3, 4):
                    for x, y, z in tree:
                        if y < z:
                            expected = explicit((x, y, z), k+1)
                            actual = sum(a*x+b*y+c*z < 0 for a, b, c in indexed(k)[x % 32, y % 32])
                            assert actual % 2 == expected
                            subtrees += 1
    print("Direct triples, all-label layer masks, subtree checks", checked, masks, subtrees)


def whole_triangles():
    for L, direct_bits in ((13, [0, 0, 0, 0]), (14, [0, 1, 1, 1])):
        bits = []
        for p in HEIGHTS:
            # The original fixed term is one, and the mixed term is one only at p=1.
            a, b = endpoints(p, 1 << L)
            original = 1 ^ int(p == 1) ^ a ^ b
            for r in range(2, L-1):
                original ^= select(correction(p, 1 << r, 1 << (L-r)), 1)
            bits.append(original)
            for k in (3, 4):
                total = evaluate(p, L-1-k, k)
                assert original == (total % 2) ^ int(p == 5)
        print("Triangle bits at two cuts", L, bits)
        assert bits == direct_bits


def benchmark():
    for h in (13, 15, 17):
        start = process_time()
        strict = strict_counts(h)
        old_time = process_time()-start
        rows.cache_clear()
        start = process_time()
        previous = evaluate(1, h-2, 3, all_heights=True)
        indexed_time = process_time()-start
        assert previous % 2 == sum(strict) % 2
        levels = []
        for k in (3, 4):
            indexed.cache_clear()
            square_rows.cache_clear()
            rows.cache_clear()
            start = process_time()
            counts = [evaluate(p, h+1-k, k) for p in HEIGHTS]
            elapsed = process_time()-start
            assert sum(counts) % 2 == 1 ^ (sum(strict) % 2)
            levels.append((k, counts, round(elapsed, 5)))
        print("h, strict and indexed CPU seconds, new cuts with odd counts and CPU seconds",
              h, round(old_time, 5), round(indexed_time, 5), levels)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificate()
    controls()
    whole_triangles()
    benchmark()
    print("CPU seconds", round(process_time()-start, 4))

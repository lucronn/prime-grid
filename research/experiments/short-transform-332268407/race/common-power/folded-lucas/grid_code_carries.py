"""Exact binary carry and run parities at the alternating prime-grid coefficient."""
from collections import defaultdict
from functools import lru_cache
from time import process_time

from flint import arb, ctx

from grid_translate_family import E


# A monomial is Z^m U^a V^b with square-zero marks for a left run, right
# run and terminal matrix. Sets add by symmetric difference over F_2.
ONE = frozenset({(0, 0, 0, 0)})


def product(left, right):
    out = set()
    for m, a, b, mark in left:
        for n, u, v, flag in right:
            if not mark & flag:
                out.symmetric_difference_update(((m+n, a+u, b+v, mark | flag),))
    return frozenset(out)


def transition(bit):
    """Boundary state remembers the previous two input bits and cyclic carry.

    The previous output bit is implicit in each transition only when the
    output alternates. Keep the carry explicit at the extra terminal zero.
    """
    matrix = [[frozenset() for _ in range(8)] for _ in range(8)]
    for state in range(8):
        carry = state >> 2
        for pair in range(4):
            a, b = pair & 1, pair >> 1
            total = a + b + carry
            if total % 2 == bit:
                dest = pair + 4*(total//2)
                starts = pair & ~state
                tags = [i for i in range(4) if i & starts == i]
                matrix[state][dest] = frozenset((0, a, b, i) for i in tags)
    return matrix


def multiply(left, right):
    n = len(left)
    out = [[frozenset() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if left[i][k]:
                for j in range(n):
                    out[i][j] ^= product(left[i][k], right[k][j])
    return out


def determinant(matrix):
    """Expansion along rows with common sets of columns combined."""
    rows = {0: ONE}
    for row in matrix:
        following = defaultdict(frozenset)
        for used, current in rows.items():
            for i, poly in enumerate(row):
                if poly and not (used >> i) & 1:
                    following[used | (1 << i)] ^= product(current, poly)
        rows = following
    return rows[(1 << len(matrix))-1]


def rational():
    zero = transition(0)
    both = multiply(zero, transition(1))
    z = frozenset({(1, 0, 0, 0)})
    terminal = frozenset({(0, 0, 0, 4)})
    matrix = [[product(z, both[i][j]) ^ product(terminal, zero[i][j])
               for j in range(8)] for i in range(8)]
    for i in range(8):
        matrix[i][i] ^= ONE
    det = determinant(matrix)
    den = frozenset(t for t in det if t[3] < 4)
    num = frozenset((m, a, b, f-4) for m, a, b, f in det if f >= 4)
    ordinary = frozenset(t for t in den if t[3] == 0)
    assert (0, 0, 0, 0) in ordinary
    return num, den, ordinary


NUM, DEN, BASE = rational()


@lru_cache(maxsize=4096)
def sections(poly, first=False):
    result = [set() for _ in range(8)]
    for m, a, b, mark in product(poly, DEN if first else BASE):
        index = (m % 2)*4 + (a % 2)*2 + b % 2
        result[index].add((m//2, a//2, b//2, mark))
    return tuple(frozenset(x) for x in result)


def bits(poly):
    return sum(1 << i for m, a, b, i in poly if m == a == b == 0)


def lookup(m, a, b):
    poly = NUM
    for i in range(max(m, a, b).bit_length()):
        index = ((m >> i) & 1)*4 + ((a >> i) & 1)*2 + ((b >> i) & 1)
        poly = sections(poly, i == 0)[index]
    return bits(poly)


def rectangle(m, k, edge):
    """All a < 2^k, with b < 2^k or b = 2^k. Keep the largest a+b."""
    states = {NUM: (1, 0, 0)}
    peak = 1
    for i in range(max(k+1, m.bit_length())):
        following = {}
        for poly, (count, best_a, best_b) in states.items():
            choices = sections(poly, i == 0)
            for x in range(2 if i < k else 1):
                for y in ([int(i == k)] if edge else range(2 if i < k else 1)):
                    result = choices[((m >> i) & 1)*4 + x*2 + y]
                    if not result:
                        continue
                    a, b = best_a + (x << i), best_b + (y << i)
                    prev, u, v = following.get(result, (0, 0, 0))
                    if u+v > a+b:
                        a, b = u, v
                    following[result] = (prev+count, a, b)
        states = following
        peak = max(peak, len(states))
    report = []
    for i in range(4):
        items = [v for poly, v in states.items() if bits(poly) >> i & 1]
        total = sum(n for n, _, _ in items)
        _, a, b = max(items, key=lambda t: t[1]+t[2], default=(0, 0, 0))
        assert not total or lookup(m, a, b) >> i & 1
        report.append((total, a, b))
    return peak, report


def runs(x, d):
    previous = ((x << 1) & ((1 << d)-1)) | (x >> (d-1))
    return (x & ~previous).bit_count() % 2


def brute(m):
    d = 2*m+1
    period = (1 << d)-1
    target = (period-1)//3
    totals = defaultdict(int)
    for x in range(period):
        y = (target-x) % period
        s, t = runs(x, d), runs(y, d)
        totals[x.bit_count(), y.bit_count()] ^= 1 | (s << 1) | (t << 2) | (s*t << 3)
    for a in range(d):
        for b in range(d):
            assert lookup(m, a, b) == totals[a, b], (m, a, b)
    k = m.bit_length()-1
    for edge in (False, True):
        _, result = rectangle(m, k, edge)
        for i, (count, a, b) in enumerate(result):
            sums = [x+y for (x, y), v in totals.items() if x < 1 << k
                    and (y == 1 << k if edge else y < 1 << k) and v >> i & 1]
            assert count == len(sums) and a+b == max(sums, default=0)
    return d*d


def blocks(m, k):
    """Four products from the top two populated weight ranges on each side."""
    b = 1 << k
    a = b-1
    top, left, right, both = (lookup(m, u, v) for u, v in
                              ((a,b), (a-1,b), (a,b-1), (a-1,b-1)))
    return (top & 1, (left & 3).bit_count() % 2,
            (right & 5).bit_count() % 2, both.bit_count() % 2)


def prize():
    m = (E-3)//2
    k = m.bit_length()-1
    b, a = 1 << k, (1 << k)-1
    j = a+b-m
    ctx.prec = 128
    lower = (arb(m+1).lgamma() - arb(j+1).lgamma() -
             arb(a-j+1).lgamma() - arb(b-j+1).lgamma()) / arb(2).log()
    assert arb("223329684.12") < lower < arb("223329684.13")
    print("m, a, b, j, log2 of explicit pair count", m, a, b, j, lower)
    start = process_time()
    print("Four contributions", blocks(m, k), "CPU seconds", round(process_time()-start, 6))
    combined = []
    for edge in (False, True):
        peak, report = rectangle(m, k, edge)
        print("Edge only, peak states, count and witness by moment", edge, peak, report)
        combined.append(report)
    for i, row in enumerate(zip(*combined)):
        count = sum(n for n, _, _ in row)
        deficit = a+b-max(x+y for _, x, y in row)
        assert deficit == 1_675_740
        if i == 0:
            assert count == 32_326_677_622
        print("Moment, odd weight pairs, first nonzero deficit", i, count, deficit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    print("Numerator, denominator, ordinary terms", len(NUM), len(DEN), len(BASE))
    print("Checked weight pairs", sum(brute(m) for m in range(1, 10)))
    prize()
    print("CPU seconds", round(process_time()-start, 3))

"""Cyclic and two-input ranks after a geometric mask on the signed strip."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations, product
from math import comb, gcd, prod
from operator import xor

from flint import ctx

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_cubic_states import sparse_rank
from quadratic_line_radius_strip_reflect import ALPHA, PRODUCT
from theta_decode import Field


def scale():
    m = 2_837_000
    theta = (2**28-2**24)//4 - F("2.072")*(2**14+2**12)
    count = theta / (28*F(".693148"))
    exclusions = F(".00003714")*2**28
    assert count-exclusions > m
    assert 29*m+1 < 82_292_758-27
    assert m+1 < 2**22 and F(m, 4096) < 1000*F(".693147")
    assert 2*(2**1000+1)+1 < 2**1002
    assert 8*320*10**9*365*86400 < 2**67
    print("Prime count lower, excluded upper, shift bits, ranks before/after masking",
          int(count), int(exclusions)+1, 29*m+1, m-1024, m-1046)


def lifted_vertices(a, stats):
    x = 1 << a
    primes = (7, 23, 31, 47)
    period = prod(primes)
    lifts = 1 << len(primes)

    def label(y):
        return (x-1)**2-x*y*y

    center = next(-y for y in range(1, 1024, 2)
                  if pow(2, (label(y)-1)//4, label(y)) == label(y)-1)
    assert label(center) > max(primes)
    shifts = []
    for p in primes:
        roots = [j for j in range(p) if label(j) % p == 0]
        assert len(roots) == 2 and center % p not in roots
        residue = (roots[0]-center)*pow(2, -1, p) % p
        other = period//p
        shifts.append(other*(residue*pow(other, -1, p) % p))

    words = list(combinations(range(len(primes)), 2))
    offsets = [sum(shifts[i] for i in word) % period for word in words]
    assert len(set(offsets)) == len(words)
    expected = F()
    graph = [set() for _ in words]
    for v, w in permutations(range(len(words)), 2):
        switched = [primes[i] for i in set(words[v])-set(words[w])]
        d = prod(switched)
        expected += F(1, d)+F(1, lifts)
        for t_w in range(lifts):
            bad = []
            for t_v in range(lifts):
                delta = offsets[v]-offsets[w]+period*(t_v-t_w)
                value = label(center+2*delta)
                assert value > max(primes) and value % d == 0
                stats["crossings"] += 1
                if value % (d*d) == 0:
                    bad.append(t_v)
                    stats["exceptional"] += 1
                    if t_v == v and t_w == w:
                        graph[v].add(w)
                        graph[w].add(v)
                else:
                    assert any(value % (p*p) for p in switched)
            assert len(bad) <= 1+lifts//d
            assert len({t % d for t in bad}) <= 1
            stats["conditional classes"] += 1
    assert stats["exceptional"] > 0
    remaining = set(range(len(words)))
    chosen = []
    while remaining:
        v = min(remaining, key=lambda i: (len(graph[i] & remaining), i))
        chosen.append(v)
        remaining -= graph[v] | {v}
    assert all(w not in graph[v] for v, w in combinations(chosen, 2))
    assert len(chosen) >= 2
    print("Height, central argument, vertices retained, mean degree bound", a, center,
          len(chosen), float(2*expected/len(words)))


class SmallField(Field):
    def mul(self, x, y):
        return PRODUCT[x][y]


FIELD = SmallField(4)


def rank(matrix):
    rows = [{i: value for i, value in enumerate(row) if value} for row in matrix]
    return sparse_rank(FIELD, rows)


def cyclic_rank(tape):
    return rank([tape[i:]+tape[:i] for i in range(len(tape))])


def response(tape, tags):
    q = len(tape)
    return [[reduce(xor, (tag for k, tag in enumerate(tags) if tape[(a+b*k) % q]), 0)
             for b in range(q)] for a in range(q)]


def check_matrix(tape, stats):
    q = len(tape)
    r = cyclic_rank(tape)
    assert tape == tape[::-1] and tape[q//2] == 0
    for length in (2, 4):
        assert gcd(q, 5) == 1 and all(gcd(q, i) == 1 for i in range(1, length))
        tags = ALPHA[:length]
        matrix = response(tape, tags)
        assert rank(matrix)*(length-1) >= r
        stats["matrices"] += 1
        for column in zip(*matrix):
            assert cyclic_rank(column) == r
            stats["cyclic ranks"] += 1
        for projection in range(1, 16):
            bits = [(projection & tag).bit_count() % 2 for tag in tags]
            weight = sum(bits[1:])
            if weight:
                projected = [[(v & projection).bit_count() % 2 for v in row] for row in matrix]
                assert projected == response(tape, bits)
                assert rank(projected)*weight >= r
                stats["projected matrices"] += 1
        if r:
            unweighted = response(tape, [1]*length)
            assert not any(row[0] for row in unweighted)
            stats["unweighted losses at zero"] += 1


def controls():
    stats = Counter()
    for q in (7, 11):
        for half in product((0, 1), repeat=q//2):
            check_matrix(half+(0,)+half[::-1], stats)
    for a, wheel, q in ((7, 1, 13), (9, 1, 23), (11, 7, 7)):
        x = 1 << a
        tape = []
        for i in range(q):
            y = 2*i+1
            if y >= q:
                y -= 2*q
            value = (x-1)**2-x*(wheel*y)**2
            tape.append(positive_parity(value) if value > 0 else 0)
        check_matrix(tape, stats)
    bad = [1, 0, 0, 0, 1]
    words = response(bad, ALPHA[:2])
    assert cyclic_rank([row[1] for row in words]) < cyclic_rank(bad)
    print("Rank controls", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    scale()
    totals = Counter()
    for exponent in (53, 59, 61):
        lifted_vertices(exponent, totals)
    print("CRT controls", dict(totals))
    controls()

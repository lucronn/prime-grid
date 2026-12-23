"""Spin matrix Fourier bounds and exact interactions at every adjacent block."""

from collections import Counter, defaultdict
from cmath import exp
from functools import cache
from itertools import product
from math import pi

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspinprefix import signed_output


def words(length):
    return product((0, 1), repeat=length)


@cache
def log_table(m):
    return {pow(5, j, 4 << m): j for j in range(1 << m)}


def address(bits, m):
    return log_table(m)[signed_output(bits) % (4 << m)]


def row_checks(d, stats):
    k = d-1
    for right in range(1, k+1):
        rows = [[address((1,)+a+b+(0, 1), d+1) for a in words(k)] for b in words(right)]
        for i, row in enumerate(rows):
            for earlier in rows[:i]:
                diffs = Counter((x-y) % (2 << d) for x, y in zip(row, earlier))
                low = Counter((x-y) % (1 << d) for x, y in zip(row, earlier))
                assert all(low[z] == low[z ^ (1 << k)] for z in low)
                stats["orthogonal pairs"] += 1
                stats["extra-bit failures"] += any(diffs[z] != diffs[z ^ (1 << d)] for z in diffs)
        for gap in (k-1, k):
            for middle in words(gap):
                v = [address((1, i)+middle+(j, 0, 1), d+1)
                     for i, j in product((0, 1), repeat=2)]
                order = v[0]-v[1]-v[2]+v[3]
                assert order % (4 << gap) == 2 << gap
                stats["gap checks"] += 1
                stats["short gaps"] += order % (1 << d) != 0


def panel_read(r, suffix, d):
    k = d-1
    panels = [tuple(words(min(k, r-i))) for i in range(0, r, k)]

    @cache
    def part(index, left, right):
        start = index*k
        end = start+len(left)+len(right)
        return address((0,)*start+left+right+(0,)*(r-end)+suffix, d)

    base = address((0,)*r+suffix, d)
    units = [{a: part(i, a, ())-base for a in domain}
             for i, domain in enumerate(panels)]
    pairs = [{(a, b): part(i, a, b)-units[i][a]-units[i+1][b]-base
              for a in panels[i] for b in panels[i+1]} for i in range(len(panels)-1)]

    def read(bits):
        states = [bits[i:i+k] for i in range(0, r, k)]
        single = sum(table[a] for table, a in zip(units, states))
        edges = sum(table[a, b] for table, a, b in zip(pairs, states, states[1:]))
        return (base+single+edges) % (1 << d)
    return read


def images(bits):
    # One seed vector in the 7-shell and two signed permutation actions.
    node = START
    x = z = 0
    sx = sz = 1
    for bit in bits:
        node = step(node, 1-2*bit)
        if bit:
            x = (x+1) % 3
            z = (-z) % 5
            sz *= -1
        else:
            sx *= -1 if x == 1 else 1
            z = (z+1) % 5
    scale = pow(2, -len(bits), 7)
    state = tuple(v*scale % 7 for v in node)
    yield "shell", state, 1
    yield "signed", x, sx
    yield "dihedral", z, sz
    yield "parity", 0, (-1)**sum(bits)


def check_sums(r, suffix, m, stats):
    q = 1 << m
    readers = [panel_read(r, suffix, d) for d in range(2, m+1)]
    vectors = defaultdict(lambda: defaultdict(Counter))
    for w in words(r):
        y = address(w+suffix, m)
        for d, read in enumerate(readers, 2):
            assert read(w) == y % (1 << d)
            stats["panel sums"] += 1
        for name, state, sign in images(w):
            vectors[name][state][y] += sign
    phase = [exp(2j*pi*i/q) for i in range(q)]
    for name, states in vectors.items():
        for h in range(q):
            d = (q//(h & -h)).bit_length()-1 if h else 0
            squared = sum(abs(sum(value*phase[y*h % q] for y, value in terms.items()))**2
                          for terms in states.values())
            limit = 1 << (r+d-1) if d >= 2 else 1 << (2*r)
            assert squared <= limit*(1+1e-11)
            if name == "parity" and d == 1:
                assert abs(squared-limit) < 1e-9*limit
            stats["frequency checks"] += 1
        for y in range(q):
            plain_error = full_error = 0
            for terms in states.values():
                difference = q*terms[y]-sum(terms.values())
                parity = sum(v*(-1)**((i-y) % 2) for i, v in terms.items())
                plain_error += difference*difference
                full_error += (difference-parity)**2
            assert full_error <= 1 << (r+3*m)
            stats["target checks"] += 1
            stats["missing parity changes"] += plain_error != full_error
            stats["missing parity violates"] += plain_error > 1 << (r+3*m)


def rotate(poly, shift):
    # Signed cyclic shift in Z[X]/(X^n+1).
    n = len(poly)
    turns, offset = divmod(shift, n)
    sign = (-1 if turns % 2 else 1)
    return [-sign*v for v in poly[n-offset:]]+[sign*v for v in poly[:n-offset]]


def apply_edge(k, j, phase, inputs, stats, wrong=False):
    n = 1 << k
    states = {(a, 0): rotate(poly, phase(a, 0)) for a, poly in enumerate(inputs)}
    for h in range(j):
        half = 1 << (k-h-1)
        after = {}
        for tail, head in product(range(half), range(1 << h)):
            left = states[tail, head]
            right = states[tail+half, head]
            low = head << (j-h)
            high = low+(1 << (j-h-1))
            shift = phase(tail, high)-phase(tail, low)
            opposite = phase(tail+half, high)-phase(tail+half, low)
            assert (opposite-shift) % (2*n) == n
            after[tail, 2*head] = [x+y for x, y in zip(left, right)]
            diff = [x+y if wrong else x-y for x, y in zip(left, right)]
            after[tail, 2*head+1] = rotate(diff, shift)
            if not wrong:
                stats["butterflies"] += 1
        states = after
    result = []
    for b in range(1 << j):
        terms = [states[a, b] for a in range(1 << (k-j))]
        result.append(list(map(sum, zip(*terms))))
    return result


def transforms(sizes):
    stats = Counter()
    for k in sizes:
        n = 1 << k
        left = tuple(words(k))
        inputs = [[(a*i+3*i+7*a*a) % 17-8 for i in range(n)] for a in range(n)]
        for j in range(1, k+1):
            right = tuple(words(j))

            @cache
            def phase(a, b):
                return address((1, 0)+left[a]+right[b]+(0, 1), k+1)

            result = apply_edge(k, j, phase, inputs, stats)
            control = apply_edge(k, j, phase, inputs, stats, True)
            for b, actual in enumerate(result):
                direct = [0]*n
                for a in range(n):
                    power = phase(a, b)
                    for i, value in enumerate(inputs[a]):
                        turns, offset = divmod(i+power, n)
                        direct[offset] += -value if turns % 2 else value
                assert actual == direct
                stats["outputs"] += 1
                stats["coefficients"] += n
                stats["wrong sums"] += direct != control[b]
    print("Transforms", sizes, dict(stats))


if __name__ == "__main__":
    transforms((1, 2, 3, 4))
    transforms((5, 6))
    for bounds, runs in (((2, 3, 4), ((8, (1,), 2), (7, (0,), 3), (10, (1, 0), 4))),
                         ((5, 6), ((11, (1,), 5), (12, (0, 1, 0), 6)))):
        counts = Counter()
        for order in bounds:
            row_checks(order, counts)
        for args in runs:
            check_sums(*args, counts)
        print(bounds, dict(counts))

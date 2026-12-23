"""Exact GF(2) cut ranks for the low-endpoint carry tensor."""

from collections import defaultdict
from functools import cache
from itertools import product

from quadratic_line_radius_strip_singular_cartier import sections as cartier
from quadratic_line_radius_strip_singular_section import normalized_phi, unit_power


HEIGHT = 209_590_315


def basis(words):
    pivots = {}
    for row in words:
        while row:
            index = row.bit_length()
            if index not in pivots:
                pivots[index] = row
                break
            row ^= pivots[index]
    return tuple(pivots.values())


def matrix(prefix):
    """Rows use the signed upper endpoint of the previous edge."""
    Q = 1 << prefix
    width = Q//2
    forward = [[[0]*width for _ in range(7)] for _ in range(2)]
    backward = [[[0]*width for _ in range(7)] for _ in range(2)]
    for u in range(Q):
        free = Q-1-u
        v = free
        while True:
            b = v-3*u
            if b % 8 in (1, 3):
                parity = (b % 8)//2
                a = 3*v-u
                col = (a+Q)//8
                for q in range(-1, 3):
                    row = ((q+1)*Q + b % Q)//8
                    carry = q - b//Q
                    forward[parity][carry+1][row] ^= 1 << col
                    backward[parity][carry+1][col] ^= 1 << row
            if not v:
                break
            v = (v-1) & free
    return forward, backward


def apply(row, matrix):
    value = 0
    while row:
        bit = row & -row
        value ^= matrix[bit.bit_length()-1]
        row ^= bit
    return value


def spaces(start, matrices, limit=32):
    result = [tuple(start)]
    for i in range(limit):
        current = basis(apply(row, M) for row in result[-1] for M in matrices[i % 2])
        result.append(current)
        if i and len(current) == len(result[-3]):
            if len(basis(current + result[-3])) == len(current):
                return result, i-1
    return result, None


def select(sequence, k):
    rows, period = sequence
    if k >= len(rows):
        assert period is not None
        k = period + (k-period) % 2
    return rows[k]


def rank(left, right):
    return len(basis(sum(((a & b).bit_count() % 2) << j for j, b in enumerate(right))
                     for a in left))


def sections(prefix):
    Q = 1 << prefix
    forward, backward = matrix(prefix)
    start = [1 << (Q//8)]
    finish = [1 << ((Q-5+i*Q)//8) for i in range(4)]
    left = spaces(start, forward)
    right = spaces(finish, backward)
    return left, right


def profile(sections, h):
    left, right = sections
    return [rank(select(left, i), select(right, h-i)) for i in range(1, h+1)]


@cache
def digit_classes(h):
    digits = defaultdict(list)
    for edges in product(((0, 0), (3, 1), (-1, -3)), repeat=h):
        internal = tuple(edges[i+1][1] - edges[i][0] for i in range(h-1))
        d = (edges[0][1], *internal, edges[-1][0])
        digits[tuple(v % 2 for v in d)].append(d)
    return digits


@cache
def next_words(carry, low, high):
    target = (carry[0]+low, *carry[1:-1], carry[-1]+high)
    digits = digit_classes(len(carry)-1)[tuple(t % 2 for t in target)]
    return tuple(tuple((t-v)//2 for t, v in zip(target, d)) for d in digits)


def explicit(h, pairs, initial=None):
    """One binary column at a time, independently of the signed-word matrices."""
    current = {(0,)*(h+1)} if initial is None else initial
    for low, high in pairs:
        after = set()
        for carry in current:
            after.symmetric_difference_update(next_words(carry, low, high))
        current = after
    return current


def flatten(words, h):
    result = []
    for i in range(1, h+1):
        cols = {}
        rows = defaultdict(int)
        for word in words:
            j = cols.setdefault(word[i:], len(cols))
            rows[word[:i]] ^= 1 << j
        result.append(len(basis(rows.values())))
    return result


def low(prefix, h):
    return explicit(h, [((1 >> i) & 1, (-5 >> i) & 1) for i in range(prefix)])


def fixed(prefix):
    data = sections(prefix)
    print("prefix", prefix, "spaces", [([len(r) for r in rows], start) for rows, start in data])
    assert all(start is not None for _, start in data)
    i = HEIGHT//2
    print("middle", [rank(select(data[0], j), select(data[1], HEIGHT-j)) for j in (i, i+1)])
    N = 1 << (prefix-3)
    for d in range(N, max(N, data[0][1])+2):
        assert len(select(data[0], d)) >= 2*N
    for e in range(N-1, max(N-1, data[1][1])+2):
        assert len(select(data[1], e)) == 4*N
    for h in (1, 3, 5):
        expected = profile(data, h)
        if prefix <= 5:
            assert flatten(low(prefix, h), h) == expected
    print("height 9", profile(data, 9))


def scalar():
    for h in (1, 3, 5):
        checked = ones = 0
        for prefix in (3, 4, 7):
            Q = 1 << prefix
            for b in (1, 1+Q):
                minimum = 3**h*b
                series = unit_power(normalized_phi(h, 96), b, 96)
                for offset in range(1, 7):
                    a = (minimum//Q + offset)*Q - 5
                    j, rem = divmod(a-minimum, 8)
                    assert not rem and 0 <= j <= 96
                    pairs = [((b >> i) & 1, (a >> i) & 1) for i in range(a.bit_length())]
                    predicted = (0,)*(h+1) in explicit(h, pairs)
                    assert predicted == ((series >> j) & 1)
                    checked += 1
                    ones += predicted
        current = low(48, h)
        print("height", h, "scalar checks and ones", checked, ones,
              "48-bit support", len(current), "profile", flatten(current, h))
        coefficient, _, _, _ = cartier(h)
        ones = 0
        for multiplier in (0, 1):
            b = (multiplier << 48) + 1
            for offset in range(1, 5):
                a = ((multiplier*3**h + offset) << 48) - 5
                suffix = [((b >> i) & 1, (a >> i) & 1) for i in range(48, a.bit_length())]
                predicted = (0,)*(h+1) in explicit(h, suffix, current)
                assert predicted == coefficient(a, b)
                ones += predicted
        print("actual prefix checks, ones", 8, ones)


if __name__ == "__main__":
    for k in range(3, 10):
        fixed(k)
    scalar()
    N = 1 << 26
    print("29-bit rank floor, cuts, dense bytes", 2*N, HEIGHT-2*N+2, (2*N)**2//8)

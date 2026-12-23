"""The first normalized theta section, its polynomial and its exact support."""

from functools import cache
from itertools import product
from math import comb
from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, factor, units
from proth_eta import EXPONENT


# Entry j encodes the polynomial multiplying Y^j by its binary support in t.
POLYNOMIAL = (2096, 202, 155, 325, 1765, 334, 634, 0, 197,
              11, 831, 0, 820, 0, 0, 0, 1024)

# Each tuple is the exponent vector of a Laurent monomial in t,A,B,C,S_0.
RATIO = frozenset({
    (-1, 0, 0, 0, 0), (0, 0, 0, 0, 0), (1, 0, 0, 0, 0),
    (-2, 1, 0, 0, 0), (0, 0, 1, 0, 0), (-2, 1, 1, 0, 0),
    (-2, 0, 0, 1, 0), (-1, 0, 0, 1, 0), (-2, 0, 1, 1, 0),
    (0, 0, 0, 0, 1),
})

# For each of A,B,C,S_0 use the relation as t^j times a square.
# The last four entries give the exponents inside the square.
SPLITS = (
    [(0, 1, 0, 0, 0), (1, 0, 0, 0, 0)],
    [(0, 0, 1, 0, 0), (1, 1, 0, 0, 0)],
    [(0, 0, 0, 1, 0), (1, 2, 0, 0, 0), (1, 1, 1, 0, 0)],
    [(0, 0, 0, 0, 1), (0, 1, 0, 0, 0), (1, 0, 0, 0, 0)],
)


@cache
def reduced(j, a, b, c, s):
    """Reduce quadratic powers in the four successive Artin-Schreier equations."""
    if s >= 2:
        return reduced(j, a, b, c, s-1) ^ reduced(j, a+1, b, c, s-2)
    if c >= 2:
        return (reduced(j, a, b, c-1, s) ^ reduced(j+1, a+4, b, c-2, s)
                ^ reduced(j+1, a+2, b+2, c-2, s))
    if b >= 2:
        return reduced(j, a, b-1, c, s) ^ reduced(j+1, a+2, b-2, c, s)
    if a >= 2:
        return reduced(j, a-1, b, c, s) ^ reduced(j+1, a-2, b, c, s)
    return frozenset({(j, a, b, c, s)})


def check_polynomial():
    value = set()
    for coefficient in reversed(POLYNOMIAL):
        current = {(j, 0, 0, 0, 0) for j in monomials(coefficient)}
        for left, right in product(value, RATIO):
            current ^= reduced(*(i + j for i, j in zip(left, right)))
        value = current
    assert not value


@cache
def split_term(term):
    factors = [parts for parts, power in zip(SPLITS, term[1:]) if power]
    result = [set(), set()]
    for choice in product(*factors):
        j, a, b, c, s = map(sum, zip((term[0], 0, 0, 0, 0), *choice))
        result[j % 2] ^= reduced(j // 2, a, b, c, s)
    return result


def sections(state):
    even, odd = set(), set()
    for term in state:
        left, right = split_term(term)
        even ^= left
        odd ^= right
    return frozenset(even), frozenset(odd)


def constant(state):
    # Through degree 2, A=t+t², S_0=t, and B,C vanish.
    assert all(j >= -2 and (s == 0 or j == 0) for j, _, _, _, s in state)
    terms = {(0, 0, 0, 0, 0), (-1, 1, 0, 0, 0), (-2, 1, 0, 0, 0)}
    return len(state & terms) % 2


@cache
def ratio_graph():
    states = [RATIO]
    indices = {RATIO: 0}
    edges = []
    for state in states:
        row = []
        for target in sections(state):
            if target not in indices:
                indices[target] = len(states)
                states.append(target)
            row.append(indices[target])
        edges.append(tuple(row))
    return edges, [constant(state) for state in states]


def coefficient(n, state=0):
    assert n >= 0
    edges, outputs = ratio_graph()
    while n:
        state = edges[state][n % 2]
        n //= 2
    return outputs[state]


def sparse_bit(positions):
    """Input is the increasing list of set positions of n+2, including bit zero if set."""
    assert positions and positions[-1] >= 1 and positions[0] >= 0
    assert all(i < j for i, j in zip(positions, positions[1:]))
    if len(positions) >= 6:
        return int(len(positions) == 6)
    edges, outputs = ratio_graph()

    def run(state, digit, length):
        seen = {}
        while length and state not in seen:
            seen[state] = length
            state = edges[state][digit]
            length -= 1
        if length:
            for _ in range(length % (seen[state] - length)):
                state = edges[state][digit]
        return state

    odd = int(positions[0] == 0)
    first = positions[odd]
    state = run(edges[0][odd], 1, first - 1)
    previous = first - 1
    for place in positions[odd+1:]:
        state = run(state, 0, place - previous - 1)
        state = edges[state][1]
        previous = place
    return outputs[state]


def graph_checks():
    edges, outputs = ratio_graph()
    assert len(edges) == 145
    # Compute the span of output vectors reached by all continuation words.
    queue = [sum(bit << i for i, bit in enumerate(outputs))]
    pivots = {}
    for vector in queue:
        while vector:
            key = vector.bit_length() - 1
            if key not in pivots:
                pivots[key] = vector
                break
            vector ^= pivots[key]
        if vector:
            for j in (0, 1):
                queue.append(sum(((vector >> row[j]) & 1) << i for i, row in enumerate(edges)))
    signatures = {tuple((v >> i) & 1 for v in pivots.values()) for i in range(len(edges))}
    assert len(pivots) == 15 and len(signatures) == 145
    print("Distinct sections, binary rank", len(signatures), len(pivots))

    orbit = [RATIO]
    for _ in range(8):
        orbit.append(sections(orbit[-1])[0])
    tail = {(0, 0, 0, 0, 1), (0, 1, 0, 1, 0), (0, 1, 1, 0, 0),
            (1, 0, 1, 0, 0), (1, 1, 1, 0, 0)}
    assert orbit[6] == orbit[8] == tail ^ {(0, 1, 0, 0, 0)}
    assert orbit[7] == tail
    for u in (5, 21, 29):
        assert all(coefficient(u << j) == 0 for j in (5, 6, 7))


def check_identity():
    size = 1024
    terms = [0] * 5
    for n in range(size):
        if n.bit_count() < 5:
            terms[n.bit_count()] |= 1 << n
    _, a, b, e3, e4 = terms
    c = multiply(multiply(a, a, size), b, size) ^ multiply(a, e3, size) ^ e4
    j = 14 ^ a ^ (b << 2) ^ multiply(a, b, size) ^ multiply(3 ^ b, c, size)
    s = sum(1 << (4**i) for i in range(5))
    assert not j & 3
    expected = (j >> 2) ^ s

    precision = 8 * size
    _, limit = units(precision.bit_length())
    psi = factor(1, precision, limit, list(monomials(binary_ah(precision))))
    f = sum(1 << (i // 8) for i in monomials(psi) if i % 8 == 0)
    g = sum(1 << (i // 8) for i in monomials(psi) if i % 8 == 6)
    assert multiply(j, f, size) == (g << 3) & ((1 << size) - 1)
    assert 8 * size > 8 * (24 + 14)
    for n in range(size - 2):
        bit = (expected >> n) & 1
        assert coefficient(n) == sparse_bit(list(monomials(n + 2))) == bit
    print("Direct quotient coefficients checked", size - 2)


# W_u(D) = (sum a_j binom(D-9,j) + a_7 (-1)^(D-9)) / 4.
COUNTS = {
    1: (1085, 998, 756, 436, 168, 36, 4, -1),
    5: (4843, 3718, 2236, 972, 280, 48, 4, 1),
    21: (15299, 9586, 4616, 1616, 384, 56, 4, 1),
    29: (18507, 10922, 4988, 1676, 388, 56, 4, 1),
}


def support_count(label, depth):
    assert depth >= 9
    n = depth - 9
    values = COUNTS[label]
    total = sum(c * comb(n, j) for j, c in enumerate(values[:7]))
    quotient, remainder = divmod(total + values[7] * (-1)**n, 4)
    assert not remainder
    return quotient


def count_checks():
    edges, _ = ratio_graph()
    depth = EXPONENT - 6
    for label in COUNTS:
        counts = [sum(coefficient(i, state) for i in range(label))
                  for state in range(len(edges))]
        for d in range(9 + len(edges) + 8):
            if d >= 9:
                assert counts[0] == support_count(label, d)
            counts = [counts[i] + counts[j] for i, j in edges]
        positions = [1] + [depth + i for i in monomials(label)]
        if label > 1:
            assert not sparse_bit(positions)
        print("Label and support below label times 2^", depth, label, support_count(label, depth))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_polynomial()
    graph_checks()
    check_identity()
    count_checks()
    print("CPU seconds", round(process_time() - start, 4))

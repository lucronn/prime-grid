"""Small binary Clifford-space checks and exact numerical rank bounds."""

from itertools import combinations
from math import comb
from random import Random

from flint import arb


def operators(state, size):
    """Represent a tensor by one bit per basis word."""
    for i in range(size):
        step = 1 << i
        high = sum(1 << word for word in range(1 << size) if word & step)
        yield (state & high) >> step
        yield (state & ~high) << step


def enlarge(pivots, state):
    while state:
        lead = state.bit_length()-1
        if lead not in pivots:
            pivots[lead] = state
            return
        state ^= pivots[lead]


def filtration(state, size, degree):
    span = {}
    enlarge(span, state)
    dimensions = [len(span)]
    for _ in range(degree):
        for v in list(span.values()):
            for w in operators(v, size):
                enlarge(span, w)
        dimensions.append(len(span))
    return dimensions


def pfaffian_tensor(size, edges):
    # Expand a Pfaffian by pairing the first vertex, with signs trivial mod 2.
    match = [1]
    for mask in range(1, 1 << size):
        first = mask & -mask
        rest = mask ^ first
        value = 0
        for i in range(size):
            bit = 1 << i
            if rest & bit and (first | bit) in edges:
                value ^= match[rest ^ bit]
        match.append(value)
    return sum(v << i for i, v in enumerate(match))


def few_wires():
    rng = Random(7331)
    count = 0
    for size in range(2, 7):
        edges = [(1 << i) | (1 << j) for i, j in combinations(range(size), 2)]
        for _ in range(10):
            state = pfaffian_tensor(size, {e for e in edges if rng.randrange(2)})
            dimensions = filtration(state, size, size)
            assert dimensions == [sum(comb(size, j) for j in range(i+1))
                                  for i in range(size+1)]
            count += 1
    for k in (1, 2, 3):
        state = 1
        expected = [1]
        for j in range(k):
            state |= state << (7 << (3*j))
            new = [0]*(len(expected)+2)
            for i, value in enumerate(expected):
                for shift, mult in enumerate((1, 6, 1)):
                    new[i+shift] += value*mult
            expected = new
        differences = filtration(state, 3*k, 2*k)
        assert differences == [sum(expected[:i+1]) for i in range(2*k+1)]
    print("Pfaffian tensors", count, "triple products", 3)


def projections():
    tested = 0
    for t in range(3, 11):
        d = 1 << t
        for r in range(4):
            w = 1 << (4*t+r)
            for u in range(d//4):
                a = 1-d+d*d*(2+2*u)
                b = pow(a, -1, w) % d**4
                assert b % (d*d) == d+1
                y = b//(d*d)
                assert y % d == d-1-2*u
                assert y//d == 4*(d//4-1-u)
                tested += 1
    print("Triple projections", tested)


def distance_controls():
    checked = 0
    for s in range(3, 8):
        m = 8*s+1
        w = 1 << m
        support = [pow(a, -1, w) for a in range(3, 1 << s, 2)]
        windows = (1 << (2*s))-1
        for i in range(1, m-2*s+1):
            assert len({b >> i & windows for b in support}) == len(support)
            checked += 1
        assert all((x ^ y).bit_count() >= (m-1)//(2*s)
                   for x, y in combinations(support, 2))
    print("Injective reciprocal windows", checked)


def exact_limits():
    m = 332_192_807
    for s in (5170, 5171):
        distance = (m-1)//(2*s)
        sufficient = (1 << (2*s+1+2*distance)) < 5**distance
        assert sufficient == (s == 5170)
        print("Slice bits, distance, uniform guarantee", s, distance, sufficient)
    x = 2*arb(7).sqrt()-5
    gain = (1+6*x+x*x)/(1+x)**3
    for t, lower in ((m//4, 32_860_734), (166_096_418//3, 21_907_157)):
        log_rank = (t-2)*gain.log()/arb(2).log()-1
        assert lower < log_rank < lower+1
        print("Independent triples, log2 lower bound", t-2, float(log_rank))

    # A close pair in the central sector prevents blanket use of the distance bound.
    def chunks(s):
        return (2*s, 2*s-1, 2*s*s, 2*s*s-1)

    distance = sum((a ^ b).bit_count() for a, b in zip(chunks(65), chunks(68)))
    assert distance == 14
    print("Distance of two balanced examples", distance)


if __name__ == "__main__":
    few_wires()
    projections()
    distance_controls()
    exact_limits()

"""Exact parity and uncancelled path counts for short reverse ternary blocks."""

from collections import defaultdict
from functools import cache
from itertools import product

from quadratic_line_radius_strip_singular_section import normalized_phi


# Bit zero denotes the all-zero carry and bit one the starting carry (1, 0, ...).
INITIAL_STATE = 1 << 1


def machine(h):
    # Each edge contributes (upper, lower). Internal differences must vanish.
    by_parity = defaultdict(list)
    for edges in product(((0, 0), (3, 1), (-1, -3)), repeat=h):
        middle = tuple(edges[i+1][1] - edges[i][0] for i in range(h-1))
        digits = (edges[0][1], *middle, edges[-1][0])
        by_parity[tuple(d % 2 for d in digits)].append(digits)

    origin = (0,)*(h+1)
    initial = (1,) + (0,)*h
    indices = {origin: 0, initial: 1}
    carries = [origin, initial]

    @cache
    def successors(index, bit):
        carry = carries[index]
        target = (*carry[:-1], carry[-1] + bit)
        result = []
        for digits in by_parity[tuple(t % 2 for t in target)]:
            nxt = tuple((t-d)//2 for t, d in zip(target, digits))
            if nxt not in indices:
                indices[nxt] = len(carries)
                carries.append(nxt)
            result.append(indices[nxt])
        return result

    @cache
    def transfer(state, bit):
        result = 0
        while state:
            term = state & -state
            for index in successors(term.bit_length()-1, bit):
                result ^= 1 << index
            state ^= term
        return result

    @cache
    def support(state, bound):
        if not state or bound < 0:
            return 0
        if not bound:
            return state & 1
        return sum(support(transfer(state, bit), (bound-bit)//2) for bit in (0, 1))

    @cache
    def paths(index, bound):
        if bound <= 0:
            return int(index == 0 and bound == 0)
        return sum(paths(child, (bound-bit)//2) for bit in (0, 1)
                   for child in successors(index, bit))

    def coefficient(a):
        state = INITIAL_STATE
        while a:
            state = transfer(state, a % 2)
            a //= 2
        return state & 1

    def count(bound):
        surviving = support(INITIAL_STATE, bound)
        total = paths(indices[initial], bound)
        assert total >= surviving and (total-surviving) % 2 == 0
        return surviving, total

    return coefficient, count, support, transfer


def integer_paths(h, degree):
    multiplicity = {0: 1}
    for level in range(h):
        out = defaultdict(int)
        for k, copies in multiplicity.items():
            b = 3**level + 8*k
            for j in range(degree-3*k+1):
                if not j & (b+3*j):
                    out[3*k+j] += copies
        multiplicity = out
    return sum(multiplicity.values())


def check(h):
    m = 3**h
    coefficient, count, support, transfer = machine(h)
    degree = 1023
    direct = normalized_phi(h, degree)
    total = 0
    for a in range(m + 8*degree + 1):
        j, rem = divmod(a-m, 8)
        truth = int(j >= 0 and not rem and (direct >> j) & 1)
        assert coefficient(a) == truth
        total += truth
        if not rem and j >= 0:
            assert support(INITIAL_STATE, a) == total
    expected_paths = integer_paths(h, degree)
    assert count(a) == (total, expected_paths)
    print("depth", h, "toy support", total, "toy paths", expected_paths, "tested endpoints", a+1)
    support.cache_clear()
    n = 1 << 18
    for denominator in (16, 8):
        J = m*(n*(n-1)//2) + m*3**13//denominator
        assert J < 1 << 48
        print("J", J, "surviving, paths", count(m+8*J),
              "cached bit transitions", transfer.cache_info().currsize)


if __name__ == "__main__":
    for depth in (1, 2, 3, 4):
        check(depth)

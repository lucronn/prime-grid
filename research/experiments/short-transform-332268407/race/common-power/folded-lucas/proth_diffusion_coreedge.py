"""First odd remaining lower costs in the 102- and 96-band two-digit sums."""

from contextlib import redirect_stdout
from io import StringIO
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundarycheck import dimension, insert, repeated
from proth_diffusion_compose import apply, coordinates
from proth_diffusion_jointmask import ZERO, build, formal
from proth_diffusion_recode import prefixes, selectors, solve
from proth_eta import EXPONENT


N = EXPONENT-4
K = (N-7)//2
H_BIT = 2*K-7


def basis(columns):
    rows, pivots = [], {}
    for column in columns:
        coordinates(column, rows, pivots)
    return rows


def high_columns(reverse, goal, bound):
    """Sum upper copies at equal (u,v) and read the seven bits of v."""
    row = radix_rows(bound)
    pairs = [(u, v) for u in range(bound+1) for v in monomials(row(u))]
    columns = {}
    for _, v in pairs:
        if v in columns:
            continue
        col = goal
        for i in reversed(range(7)):
            col = apply(col, reverse[(v >> i) & 1])
        columns[v] = col
    if bound == 112:
        assert len(pairs) == 357 and len(columns) == 84 and not columns[112]

    for padding in (9, 8, 7):
        grid = basis(repeated(col, reverse[0], padding) for col in columns.values())
        assert len(grid) == 8 and all(not apply(col, reverse[1]) for col in grid)
        live = basis(apply(col, reverse[3]) for col in grid)
        ranks = [len(live)]
        for _ in range(3):
            live = basis(apply(col, reverse[s]) for col in live for s in (1, 3))
            ranks.append(len(live))
        assert ranks == [4, 2, 1, 0]
        print("Padding, ranks for x at or above leading bit", padding, ranks)

    heads = {v: apply(repeated(col, reverse[0], 6), reverse[1])
             for v, col in columns.items()}
    active = [(u, v) for u, v in pairs if heads[v]]
    assert {heads[v] for _, v in active} == {heads[67]}
    if bound == 106:
        assert len(active) == 60
        assert [(u, v) for u, v in active if u < 12] == [(11, 29), (11, 67), (11, 69)]
    else:
        assert len(active) == 50
        assert {v for _, v in active} == {27, 31, 35, 37, 41, 53, 55, 59, 63, 67, 69, 73, 75}
        assert [(u, v) for u, v in active if u < 14] == [(11, 67), (11, 69), (13, 31)]
    print("Admissible upper pairs, active at H", len(pairs), len(active))
    return heads[67]


def compare(reverse, start):
    """Close the three column spaces for nonnegative prefix excess x-2*delta."""
    states = {0: {}, 1: {}, 2: {}}
    insert(states, 0, start)
    while True:
        before = dimension(states)
        for excess, rows in states.items():
            for col in list(rows.values()):
                for symbol, matrix in enumerate(reverse):
                    x, cost = divmod(symbol, 2)
                    dest = 2*excess+x-2*cost
                    if dest >= 0:
                        insert(states, min(dest, 2), apply(col, matrix))
        if before == dimension(states):
            break
    dims = [len(rows) for rows in states.values()]
    assert dims == [9, 4, 0]
    assert all(not col & 1 for rows in states.values() for col in rows.values())
    print("Closed comparison dimensions", dims)


def minimum_block(value, power):
    """Forced radix-four replacement and its normalized binary weight."""
    value <<= power % 2
    base = power//2
    digits = {}
    while value:
        value, r = divmod(value, 4)
        digits[base] = r
        if r == 2:
            digits[base] -= 1
            digits[base-1] = digits.get(base-1, 0)+4
        base += 1
    first = min(digits)
    weight = sum(d << (j-first) for j, d in digits.items())
    while weight % 2 == 0:
        weight //= 2
        first += 1
    return digits, weight, first


def bits(value, power=0):
    return {j+power for j in monomials(value)}


def forced_prefix(u):
    """Construct the sparse sum S of the 24 forced half-weights."""
    digits, weight, power = minimum_block(1, H_BIT)
    assert (weight, power) == (3, K-4)
    weight += u << (K-power)
    power -= 1
    terms = []
    exponents = set()
    while power >= 17:
        assert weight.bit_length()+power <= 2*min(digits)
        terms.append((weight, power))
        exponents.update(bits(weight, power))
        block, weight, power = minimum_block(weight, power)
        assert max(block) < min(digits)
        digits.update(block)
        power -= 1
    assert len(terms) == 24 and terms[-1] == (7, 17)
    assert (weight, power) == (9, 7) and min(digits) == 7
    assert sum(1 << (j-K) for j in exponents if j >= K) == u//2
    assert terms[:3] == ([(179, K-5), (41, 83048195), (15, 41524096)] if u == 11
                        else [(211, K-5), (57, 83048195), (23, 41524096)])
    assert terms[3] == (9, 20762047)
    print("Terms, last term, next half-weight", len(terms), terms[-1], weight << power)
    return digits, exponents


def reverse_prefix(reverse, head, exponents):
    """Read (2S,S) from the high end down to bit 17."""
    x_bits = {j+1 for j in exponents}
    end = H_BIT
    for j in sorted(exponents | x_bits, reverse=True):
        head = repeated(head, reverse[0], end-j-1)
        head = apply(head, reverse[2*(j in x_bits)+(j in exponents)])
        end = j
    assert end == 17
    return head


def last_cost(reverse, col):
    """Enumerate all residual costs through 1189 compatible with x < 2 delta."""
    row = radix_rows(1189)
    hits = []
    checks = 0
    for c in range(1153, 1190):
        for y in range(2*c-2304):
            if not (row(y) >> c) & 1:
                continue
            checks += 1
            x = 2304+y
            state = col
            for j in reversed(range(17)):
                state = apply(state, reverse[2*((x >> j) & 1)+((c >> j) & 1)])
            if state & 1:
                hits.append((c, y))
    assert hits == [(1189, 71)]
    print("Supported low checks, surviving cost and weight", checks, hits)


def packed_bits(digits, stride):
    """Add shifted small digits with explicit binary carries."""
    active = set()
    for j, d in digits.items():
        for bit in monomials(d):
            place = stride*j+bit
            while place in active:
                active.remove(place)
                place += 1
            active.add(place)
    return active


def verify_forward(forward, goal, middle, exponents, values):
    """Read explicit digit strings bottom up, independent of the reverse scan."""
    low = (1, 5, 5, 1, 0, 1)
    tops = {29: (1, 3, 1), 31: (3, 3, 1), 67: (3, 0, 0, 1), 69: (1, 1, 0, 1)}
    for v in values:
        digits = dict(middle)
        digits.update(enumerate(low))
        digits.update(enumerate(tops[v], K))
        x_bits = packed_bits(digits, 1)
        cost_bits = packed_bits(digits, 2)
        assert x_bits == {j+1 for j in exponents} | bits(2375)
        assert cost_bits == bits(v, 2*K) | {H_BIT} | exponents | bits(1189)
        previous, weight = K+4, 0
        for j in sorted(digits, reverse=True):
            d = digits[j]
            weight = ((weight << min(3, previous-j))+d) % 8
            assert d < 8 and not d & ~(2*weight+1)
            previous = j

        start = 0
        state = 1
        for j in sorted(x_bits | cost_bits):
            state = repeated(state, forward[0], j-start)
            state = apply(state, forward[2*(j in x_bits)+(j in cost_bits)])
            start = j+1
        state = repeated(state, forward[0], N-start)
        assert (state & goal).bit_count() % 2 == 1
        print("Forward witness v, response", v, 1)


def low_controls(forward, reverse, goal):
    """Check the all-zero words, the allowed high bytes, and x=R with A=R²."""
    assert not (repeated(1, forward[0], N) & goal).bit_count() % 2
    allowed = prefixes()
    assert len(allowed) == 31
    for p in allowed:
        col = goal
        for j in reversed(range(8)):
            col = apply(col, reverse[(p >> j) & 1])
        assert not col
    length = K+3
    state = apply(repeated(1, forward[0], length), forward[2])
    state = apply(repeated(state, forward[0], length-1), forward[1])
    at_r = (state & goal).bit_count() % 2
    assert 2*length+1 == N
    print("Origin, allowed byte count, response at R", 0, len(allowed), at_r)
    return at_r


def boundary(mask, tests):
    forward, reverse, goal = build(mask)
    bound = max(d for d, e in mask)*128//48
    print("Bands, dimension, upper cost limit", len(mask), len(forward[0]), bound)
    assert (len(mask), len(forward[0]), bound) in ((102, 412, 106), (96, 414, 112))
    assert low_controls(forward, reverse, goal) == int(mask == ZERO)
    head = high_columns(reverse, goal, bound)
    compare(reverse, head)
    for u, values in tests:
        middle, exponents = forced_prefix(u)
        last_cost(reverse, reverse_prefix(reverse, head, exponents))
        verify_forward(forward, goal, middle, exponents, values)
        print("Upper weight, parity at first supported cost", u, len(values) % 2)


def replay():
    assert N == 2*K+7 == 332192803
    boundary(ZERO, [(11, (29, 67, 69))])
    with redirect_stdout(StringIO()):
        mask, heights, codes = solve(42, selectors())
    assert len(codes) == 85 and not codes[0]
    assert formal(mask, heights) == [(3, 0, 1), (4, 1, 1), (57, 1, 16)]
    assert sum(h in (2, 8, 18, 32) for group in heights.values() for h in group) == 7
    boundary(mask, [(11, (67, 69)), (13, (31,))])


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))

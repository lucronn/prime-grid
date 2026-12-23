"""Compose unrestricted upper digit sums with a binary linear representation."""

from functools import cache
from itertools import product
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows
from proth_diffusion_bandinverse import MASKS, resolved
from proth_diffusion_slope import direct
from proth_diffusion_tree import apply, coordinates
from proth_eta import EXPONENT


def masks():
    """Expand the two square series directly, without the signed bit test."""
    root = {1, 2, 4, 8, 9, 16, 18, 25}
    theta = {1, 9, 25}

    def multiply(left, right):
        out = set()
        for x in left:
            for y in right:
                if x+y <= 29:
                    out.symmetric_difference_update((x+y,))
        return out

    rows = {0: (29,), **MASKS}
    masks = {key: set() for key in rows}
    power = {0}
    for e in range(1, 30):
        power = multiply(power, theta)
        ordinary = dual = power
        for d in range(e, 3*e+1):
            for key, mask in rows.items():
                if sum(h in ordinary if h > 0 else -h in dual for h in mask) % 2:
                    masks[key].add((d, e))
            ordinary = multiply(ordinary, root)
            dual = multiply(dual, root | {0})
    return masks


def initial(pairs, bound):
    """Low bits of x,A produce signed carries, followed by a high-word test."""
    states = [(0, 0, False, 0)]
    edges, finals = [], []
    heads = list(product(range(bound+1), repeat=2))
    for y, z, seen, parity in states:
        row = []
        for x, a in product(range(2), repeat=2):
            sigma = x and not seen
            left = y+x-4*a-sigma
            right = z+3*x-4*a-sigma
            if (sigma and parity) or left & right & 1:
                row.append(0)
                continue
            dest = left//2, right//2, seen or x, 1-parity
            if dest not in states:
                states.append(dest)
            row.append(1 << states.index(dest))
        edges.append(row)
        goal = 0
        if seen and parity:
            for i, (x, a) in enumerate(heads):
                if (4*a-x-y, 4*a-3*x-z) in pairs:
                    goal |= 1 << i
        finals.append(goal)
    return edges, finals


def minimize(edges, finals):
    """Rows are reachable and start in row 0. Close the span of all suffixes."""
    n = len(edges)
    columns = {}
    for i, value in enumerate(finals):
        for bit in monomials(value):
            columns[bit] = columns.get(bit, 0) | (1 << i)
    backward = [[0]*n for _ in range(4)]
    for i, row in enumerate(edges):
        for rev, value in zip(backward, row):
            for j in monomials(value):
                rev[j] |= 1 << i
    suffix, pivots = [], {}
    for column in columns.values():
        coordinates(column, suffix, pivots)
    for column in suffix:
        for rev in backward:
            coordinates(apply(column, rev), suffix, pivots)
    vectors = [0]*n
    for j, column in enumerate(suffix):
        for i in monomials(column):
            vectors[i] |= 1 << j
    basis, pivots, codes, keep = [], {}, [], []
    for i, value in enumerate(vectors):
        codes.append(coordinates(value, basis, pivots))
        if len(basis) > len(keep):
            keep.append(i)
    assert keep[0] == 0 and len(basis) == len(suffix)
    return [[apply(x, codes) for x in edges[i]] for i in keep], [finals[i] for i in keep]


def digit(machine, bound):
    """Sum one entire digit by its subset condition and both carry rules."""
    edges, finals = machine
    # Bits of x=2*c+d, A=4*b+d. Previous x gives the allowed digit bit.
    states = [(0, 0, 1)]
    changes = []
    for carry_x, carry_a, prev in states:
        table = []
        for c, b in product(range(2), repeat=2):
            terms = []
            for d in range(prev+1):
                x, a = carry_x+2*c+d, carry_a+4*b+d
                dest = x//2, a//2, x % 2
                if dest not in states:
                    states.append(dest)
                terms.append((2*(x % 2)+a % 2, len(edges)*states.index(dest)))
            table.append(terms)
        changes.append(table)

    kernels = []
    for table in changes:
        for row in edges:
            values = []
            for entry in table:
                out = 0
                for col, pos in entry:
                    out ^= row[col] << pos
                values.append(out)
            kernels.append(values)

    basis, pivots = [], {}
    coordinates(1, basis, pivots)
    next_edges = []
    for vector in basis:
        sums = [0]*4
        for idx in monomials(vector):
            for j, term in enumerate(kernels[idx]):
                sums[j] ^= term
        next_edges.append([coordinates(v, basis, pivots) for v in sums])

    next_bound = bound//4
    heads = list(product(range(next_bound+1), repeat=2))
    outputs = []
    for carry_x, carry_a, prev in states:
        selectors = []
        for c, b in heads:
            selector = 0
            for d in range(bound+1):
                x, a = carry_x+2*c+d, carry_a+4*b+d
                if max(x, a) <= bound and not d & ~(2*x+prev):
                    selector ^= 1 << (x*(bound+1)+a)
            selectors.append(selector)
        for final in finals:
            outputs.append(sum(((mask & final).bit_count() % 2) << i
                               for i, mask in enumerate(selectors)))
    next_finals = [apply(v, outputs) for v in basis]
    return minimize(next_edges, next_finals), len(basis)


def advance_span(seeds, letters, length):
    """Compute spans for a fixed word length. Skip only a verified two-step cycle."""
    rows, pivots = [], {}
    for seed in seeds:
        coordinates(seed, rows, pivots)
    history = []
    for step in range(length+1):
        if len(history) >= 2:
            old = history[-2]
            if len(old) == len(rows):
                test = list(rows)
                check = dict(pivots)
                for vector in old:
                    coordinates(vector, test, check)
                if len(test) == len(rows):
                    return history[-2+(length-step)%2], step
        history.append(rows)
        if step == length:
            break
        assert step < 80
        children, pivots = [], {}
        for vector in rows:
            for matrix in letters:
                coordinates(apply(vector, matrix), children, pivots)
        rows = children
    return rows, length


def fixed_rank(machine, length):
    """Rank across a middle cut of words of a given length. High words are suffixes."""
    edges, finals = machine
    n = len(edges)
    forward = list(zip(*edges))
    reverse = []
    for rows in forward:
        cols = [0]*n
        for i, v in enumerate(rows):
            for j in monomials(v):
                cols[j] |= 1 << i
        reverse.append(cols)
    goals = {}
    for i, out in enumerate(finals):
        for j in monomials(out):
            goals[j] = goals.get(j, 0) | (1 << i)
    left, lp = advance_span([1], forward, length//2)
    right, rp = advance_span(goals.values(), reverse, length-length//2)
    basis, pivots = [], {}
    for x in left:
        value = sum(((x & y).bit_count() % 2) << j for j, y in enumerate(right))
        coordinates(value, basis, pivots)
    return len(basis), lp, rp


def evaluate(machine, selected, depth, m):
    """Complete the sum on a control via the tail polynomial D_x."""
    edges, finals = machine
    base = 1 << (m-4)
    height = max(d for d, e in selected)
    limit = height*base//(3*4**depth)

    @cache
    def literal(j, x, a):
        if j == 0:
            return int(x != 0 and blocks(x, a, base) in selected)
        upper = height*base//(3*4**(j-1))-4*a
        result = 0
        for digit in range(upper+1):
            parent = 2*x+digit
            if not digit & ~(2*parent+1):
                result ^= literal(j-1, parent, 4*a+digit)
        return result

    bound = limit//base
    row = radix_rows(limit)
    tested = active = 0
    for x in range(limit+1):
        for a in monomials(row(x)):
            code = 1
            for i in range(m-4):
                symbol = 2*((x >> i) & 1)+((a >> i) & 1)
                new = 0
                for k in monomials(code):
                    new ^= edges[k][symbol]
                code = new
                if not code:
                    break
            goal = (x//base)*(bound+1)+(a//base)
            bit = (apply(code, finals) >> goal) & 1
            if m == 9:
                assert bit == literal(depth, x, a)
            active += bit
            tested += 1
    literal.cache_clear()
    return tested, active


def raw(m, h):
    return len(direct((1 if h > 0 else 9)+(abs(h) << m))) % 2


def replay():
    for cap, mask in masks().items():
        selected = {p for p in mask if resolved(*p) is None}
        height = max(d for d, e in selected)
        bound = height//3
        assert len(selected) == {0: 62, 29: 33, 31: 32, 49: 30}[cap]
        original = initial(selected, bound)
        machine = minimize(*original)
        print("mask, unknowns", cap, len(selected))
        for depth in range(3):
            if depth:
                machine, reachable = digit(machine, bound)
                bound //= 4
            else:
                reachable = len(original[0])
            rank, left, right = fixed_rank(machine, EXPONENT-4)
            print("depth, reachable, minimized, fixed rank, cycle steps",
                  depth, reachable, len(machine[0]), rank, left, right)
            for m in range(9, 10+2*depth, 2):
                expected = sum(raw(m, h) for h in MASKS.get(cap, (29,)))
                known = sum(resolved(*p) for p in mask-selected)
                if (2, 1) in mask:
                    known ^= raw(m, 1) ^ raw(m, -1)
                tested, active = evaluate(machine, selected, depth, m)
                assert (known+active) % 2 == expected % 2, (cap, depth, m)
                print("m, tail inputs, odd response", m, tested, active)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))


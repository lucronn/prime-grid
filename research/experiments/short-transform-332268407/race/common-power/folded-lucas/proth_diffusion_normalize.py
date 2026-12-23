"""Align both coordinates during recursive Lucas digit summation."""

from functools import cache
from itertools import product
from time import process_time

from flint import ctx

from proth_diffusion_compose import (MASKS, advance_span, apply, blocks, coordinates,
                                     fixed_rank, masks, minimize, monomials,
                                     radix_rows, raw, resolved)
from proth_eta import EXPONENT


HEIGHT = 29
PAIRS = masks()[HEIGHT]
SELECTED = {pair for pair in PAIRS if resolved(*pair) is None}
SYMBOLS = tuple(product(range(2), repeat=2))


def bounds(depth, residual):
    x = HEIGHT//(3*4**depth)
    return x, x if residual else 4*HEIGHT//(3 << depth)


def initial(residual):
    """Use either (A-x)/2 or 2(2A-x) as the second coordinate."""
    states = [(0, 0, False, 0)]
    edges = []
    finals = []
    upper_x, upper_v = bounds(0, residual)
    heads = list(product(range(upper_x+1), range(upper_v+1)))
    for y, z, seen, parity in states:
        row = []
        for x, v in SYMBOLS:
            sigma = x and not seen
            center = 2*x+8*v if residual else v
            left = y-x-center-sigma
            right = z+x-center-sigma
            if (sigma and parity) or left & right & 1:
                row.append(0)
                continue
            after = left//2, right//2, seen or x, 1-parity
            if after not in states:
                states.append(after)
            row.append(1 << states.index(after))
        edges.append(row)
        goal = 0
        if seen and parity:
            for i, (x, v) in enumerate(heads):
                center = 2*x+8*v if residual else v
                if (center+x-y, center-x-z) in SELECTED:
                    goal |= 1 << i
        finals.append(goal)
    return minimize(edges, finals)


def digit(machine, depth, residual):
    """Compose one digit in the chosen coordinates and close the reachable rows."""
    edges, finals = machine
    scale = 2 << depth

    def step(carry_x, carry_v, c, w, r):
        x = 2*c+r
        v = c+4*w if residual else 2*w+scale*x
        return carry_x+x, carry_v+v

    carries = [(0, 0, 1)]
    kernels = []
    outputs = []
    upper_x, upper_v = bounds(depth, residual)
    next_x, next_v = bounds(depth+1, residual)
    heads = list(product(range(next_x+1), range(next_v+1)))
    for carry_x, carry_v, previous in carries:
        table = []
        for c, w in SYMBOLS:
            choices = []
            for r in range(previous+1):
                x, v = step(carry_x, carry_v, c, w, r)
                after = x//2, v//2, x % 2
                if after not in carries:
                    carries.append(after)
                choices.append((2*(x % 2)+v % 2, len(edges)*carries.index(after)))
            table.append(choices)
        for row in edges:
            transitions = []
            for choices in table:
                out = 0
                for symbol, offset in choices:
                    out ^= row[symbol] << offset
                transitions.append(out)
            kernels.append(transitions)

        selectors = []
        for c, w in heads:
            selector = 0
            for r in range(upper_x+1):
                x, v = step(carry_x, carry_v, c, w, r)
                if x <= upper_x and v <= upper_v and not r & ~(2*x+previous):
                    selector ^= 1 << (x*(upper_v+1)+v)
            selectors.append(selector)
        for final in finals:
            outputs.append(sum(((selector & final).bit_count() % 2) << i
                               for i, selector in enumerate(selectors)))

    basis, pivots = [], {}
    coordinates(1, basis, pivots)
    transitions = []
    for vector in basis:
        sums = [0]*4
        for idx in monomials(vector):
            for symbol, term in enumerate(kernels[idx]):
                sums[symbol] ^= term
        transitions.append([coordinates(value, basis, pivots) for value in sums])
    return minimize(transitions, [apply(row, outputs) for row in basis])


@cache
def prefixes(bits):
    """Exact low residues of (x,2A-x) admitting at least one path."""
    if bits == 0:
        return {(0, 0)}
    base = 1 << bits
    choices = {}
    for c in range(base//2):
        choices[c] = [(2*c+r) % base for r in range(base)
                      if not r & ~(2*(2*c+r)+1)]
    return {(x, (x+4*w) % base) for c, w in prefixes(bits-1) for x in choices[c]}


def restricted(machine, depth, bits):
    """Constrain both ends and allow arbitrary interior columns."""
    length = EXPONENT-4
    edges, finals = machine
    forward = list(zip(*edges))
    reverse = []
    for rows in forward:
        cols = [0]*len(edges)
        for i, value in enumerate(rows):
            for j in monomials(value):
                cols[j] |= 1 << i
        reverse.append(cols)
    goals = {}
    for i, out in enumerate(finals):
        for j in monomials(out):
            goals[j] = goals.get(j, 0) | (1 << i)

    scale = 2 << depth
    skip = depth+1+bits
    seeds = set()
    for x, t in prefixes(bits):
        code = 1
        for i in range(bits):
            symbol = 2*((x >> i) & 1)+(((t*scale) >> i) & 1)
            code = apply(code, forward[symbol])
        seeds.add((t, code))
    for i in range(bits, skip):
        seeds = {(t, apply(code, forward[2*low+(((t*scale) >> i) & 1)]))
                 for t, code in seeds for low in (0, 1)}
    left, _ = advance_span({code for t, code in seeds}, forward, length//2-skip)

    _, upper_v = bounds(depth, False)
    k = max(1, 2*depth-2)
    heads = set()
    for x in range(1+(HEIGHT << k)//(3*4**depth)):
        largest = (4*HEIGHT << k)//(3 << depth)-scale*x
        for v in range(scale*x, largest+1):
            code = goals.get((x >> k)*(upper_v+1)+(v >> k), 0)
            for i in reversed(range(k)):
                symbol = 2*((x >> i) & 1)+((v >> i) & 1)
                code = apply(code, reverse[symbol])
            heads.add(code)
    right, _ = advance_span(heads, reverse, length-length//2-k)

    basis, pivots = [], {}
    for vector in left:
        value = sum(((vector & column).bit_count() % 2) << j
                    for j, column in enumerate(right))
        coordinates(value, basis, pivots)
    return len(basis)

def support_rank(points, low_bits):
    """Rank after multiplying by the exact tail parity, zero outside its support."""
    rows, columns = {}, {}
    mask = (1 << low_bits)-1
    for x, v in points:
        low = x & mask, v & mask
        high = x >> low_bits, v >> low_bits
        index = columns.setdefault(high, len(columns))
        rows[low] = rows.get(low, 0) ^ (1 << index)
    basis, pivots = [], {}
    for row in rows.values():
        coordinates(row, basis, pivots)
    return len(basis)


def evaluate(machine, depth, residual, m):
    """Compare every small tail with literal summation and the full bit with squares."""
    base = 1 << (m-4)
    edges, finals = machine
    limit = HEIGHT*base//(3*4**depth)
    row = radix_rows(limit)
    _, upper_v = bounds(depth, residual)

    @cache
    def literal(j, x, a):
        if j == 0:
            return int(x != 0 and blocks(x, a, base) in SELECTED)
        cap = HEIGHT*base//(3*4**(j-1))-4*a
        value = 0
        for r in range(cap+1):
            if not r & ~(2*(2*x+r)+1):
                value ^= literal(j-1, 2*x+r, 4*a+r)
        return value

    support = []
    tested = active = 0
    for x in range(limit+1):
        for a in monomials(row(x)):
            v = (a-x)//2 if residual else (2 << depth)*(2*a-x)
            code = 1
            for i in range(m-4):
                symbol = 2*((x >> i) & 1)+((v >> i) & 1)
                total = 0
                for index in monomials(code):
                    total ^= edges[index][symbol]
                code = total
            goal = (x//base)*(upper_v+1)+v//base
            bit = (apply(code, finals) >> goal) & 1
            if m == 9:
                assert bit == literal(depth, x, a)
            tested += 1
            active += bit
            if bit and not residual:
                support.append((x, a, v))
    literal.cache_clear()
    expected = sum(raw(m, h) for h in MASKS[HEIGHT])
    known = sum(resolved(*p) for p in PAIRS-SELECTED)
    if (2, 1) in PAIRS:
        known ^= raw(m, 1) ^ raw(m, -1)
    assert (known+active) % 2 == expected % 2
    if support and m == 9+depth*2:
        k = (m-4)//2
        original = support_rank(((x, a) for x, a, v in support), k)
        normalized = support_rank(((x, v) for x, a, v in support), k)
        assert original <= (3 << (depth+1))*normalized
        print('exact-tail ranks, original and normalized', original, normalized)
    return tested, active


def replay():
    assert len(SELECTED) == 33
    for residual in (True, False):
        machine = initial(residual)
        for depth in range(3 if residual else 4):
            if depth:
                machine = digit(machine, depth-1, residual)
            rank, left, right = fixed_rank(machine, EXPONENT-4)
            print("residual, depth, width, rank, cycles", residual, depth,
                  len(machine[0]), rank, left, right)
            if not residual:
                low = restricted(machine, depth, 2)
                full = restricted(machine, depth, 6)
                print("two and six low bits", low, full)
                assert low == full
            for m in range(9, 10+2*depth, 2):
                print("m, tested, active", m, *evaluate(machine, depth, residual, m))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))

"""Full x-degrees for the first three multiplicities by rational sections."""

from collections import defaultdict
from functools import cache
from itertools import product
from time import process_time

from proth_eta import EXPONENT

LABELS = (5, 21, 29)
# A monomial is packed as four signed base-1024 exponents (X,Y1,Y2,Y3).
# The high digit identifies the output label and is never halved.
BASE = 1024
Y = (BASE, BASE**2, BASE**3)
X = 1
TAG = BASE**4
PARITY = X + sum(Y)
INITIAL = (0, 0, 0, 0, 0)
PARTITIONS = ((1,), (1, 1), (2,), (1, 1, 1), (1, 2), (3,))


@cache
def moves(parts, state, target):
    """One binary column. Same-part slots are ordered from their low ends."""
    active, separated, adjacent, carry, phase = state
    result = []
    for bits in product((0, 1), repeat=len(parts)):
        new_sep = separated
        new_active = active
        new_adj = adjacent
        weight = 0
        total = carry
        for i, (j, bit) in enumerate(zip(parts, bits)):
            if i and parts[i-1] == j and not (separated >> i) & 1:
                if bits[i-1] < bit:
                    break
                if bits[i-1] > bit:
                    new_sep |= 1 << i
            total += j*bit
            if (active >> i) & 1:
                weight -= 3*Y[i]*bit
                if j == 2:
                    parity = (adjacent >> 1) ^ (bit & adjacent)
                    new_adj = 2*parity + bit
            elif bit:
                new_active |= 1 << i
            else:
                weight += Y[i]
        else:
            insert = (target-total) % 2
            if insert and phase != 1:
                continue
            next_phase = 2 if insert or phase == 2 else 1-phase
            child = new_active, new_sep, new_adj, (total+insert)//2, next_phase
            result.append((weight, child))
    return result


def accepted(parts, state):
    active, separated, adjacent, carry, phase = state
    for i, part in enumerate(parts):
        if not (active >> i) & 1:
            return False
        if i and parts[i-1] == part and not (separated >> i) & 1:
            return False
    return not carry and phase == 2 and (2 not in parts or adjacent >= 2)


@cache
def top(parts, state, u):
    if not u:
        return {0} if accepted(parts, state) else set()
    result = set()
    for weight, child in moves(parts, state, u % 2):
        result ^= {weight+e for e in top(parts, child, u//2)}
    return result


def graph(parts):
    edges = {}
    todo = [INITIAL]
    while todo:
        state = todo.pop()
        if state in edges:
            continue
        row = defaultdict(set)
        for weight, child in moves(parts, state, 0):
            row[child] ^= {X+weight}
            todo.append(child)
        edges[state] = dict(row)
    return edges


def components(edges):
    """Strongly connected blocks, in reverse topological order."""
    reverse = defaultdict(list)
    for i, row in edges.items():
        for j in row:
            reverse[j].append(i)

    def visit(v, matrix, group):
        if v in seen:
            return
        seen.add(v)
        for w in matrix[v]:
            visit(w, matrix, group)
        group.append(v)

    seen = set()
    order = []
    for v in edges:
        visit(v, edges, order)
    seen = set()
    blocks = []
    for v in reversed(order):
        if v not in seen:
            block = []
            visit(v, reverse, block)
            blocks.append(block)
    return blocks[::-1]


def times(left, right):
    if len(left) > len(right):
        left, right = right, left
    result = set()
    for v in left:
        result ^= {v+w for w in right}
    return result


def inverse_block(edges, states):
    """Compute determinant and adjugate of I + X M using small minors."""
    @cache
    def minor(rows, columns):
        if not rows:
            return {0}
        s = rows[0]
        result = set()
        for j, t in enumerate(columns):
            coeff = edges[s].get(t, set())
            if t == s:
                coeff = coeff ^ {0}
            if coeff:
                remaining = columns[:j]+columns[j+1:]
                result ^= times(coeff, minor(rows[1:], remaining))
        return result

    all_states = tuple(states)
    det = minor(all_states, all_states)
    adj = {}
    for s in states:
        for t in states:
            rows = tuple(v for v in states if v != t)
            cols = tuple(v for v in states if v != s)
            adj[s, t] = minor(rows, cols)
    return tuple(sorted(det)), adj


def fractions(parts):
    """Solve the block equations, collecting equal denominator factorizations."""
    edges = graph(parts)
    solutions = {}
    for block in components(edges):
        determinant, adj = inverse_block(edges, block)
        extra = () if determinant == (0,) else split_even(determinant)
        rhs = {}
        for s in block:
            row = defaultdict(set)
            for j, u in enumerate(LABELS):
                row[()] ^= {e+j*TAG for e in top(parts, s, u)}
            for child, coeff in edges[s].items():
                if child in block:
                    continue
                for den, terms in solutions[child].items():
                    row[den] ^= times(coeff, terms)
            rhs[s] = {den:p for den, p in row.items() if p}

        for s in block:
            value = defaultdict(set)
            for t in block:
                for den, terms in rhs[t].items():
                    factors = tuple(sorted(den+extra))
                    value[factors] ^= times(adj[s, t], terms)
            solutions[s] = {den:p for den, p in value.items() if p}
    return solutions[INITIAL]


def halve(e):
    # Add even offsets so signed base-1024 digits never borrow from their neighbors.
    value = e + 512*PARITY
    return ((value & (TAG-1)) >> 1) - 256*PARITY + (value & -TAG)


def parity(e):
    return (e + 512*PARITY) & PARITY


def split_even(q):
    """Factor out every common Frobenius power before taking sections."""
    if any(parity(e) for e in q):
        return (q,)
    root = tuple(sorted(halve(e) for e in q))
    return split_even(root)*2


@cache
def denominator_step(den):
    # D^(2h+1) needs just one extra D to pass through a binary section.
    keep = []
    factor = {0}
    for q in sorted(set(den), key=len):
        count = den.count(q)
        if count % 2:
            factor = times(factor, q)
        keep.extend([q]*((count+1)//2))
    grouped = defaultdict(set)
    for e in factor:
        grouped[parity(e)].add(e)
    return tuple(sorted(keep)), grouped


def section(series, bit):
    result = defaultdict(set)
    for den, p in series.items():
        following, multiplier = denominator_step(den)
        grouped = defaultdict(set)
        for e in p:
            grouped[parity(e) ^ bit].add(e)
        for key, values in grouped.items():
            terms = times(values, multiplier.get(key, ()))
            result[following] ^= {halve(e) for e in terms}
    return {den:p for den, p in result.items() if p}


def extract(series, b):
    while b:
        series = section(series, b % 2)
        b //= 2
    return [sum(j*TAG in p for p in series.values()) % 2 for j in range(len(LABELS))]


def totals(rows):
    return [[sum(rows[parts][i] for parts in rows if sum(parts) == k) % 2
             for i in range(len(LABELS))] for k in (1, 2, 3)]


def direct(m):
    """Multiply the original tagged factors through T^3, with no Euler split."""
    from proth_diffusion_cartier import monomials
    from proth_diffusion_digits import enumerate_active
    from proth_diffusion_ghost import binary_ah, factor, units

    bound = 29 << (m-3)
    mask = (1 << (bound+1))-1
    terms = [sum(1 << (1 << s) for s in range(1, bound.bit_length(), 2)), 0, 0, 0]
    ah = list(monomials(binary_ah(4)))
    _, limit = units(3)
    for d in enumerate_active(m+1):
        degree = d << (3*(d.bit_count()-1))
        exponent = limit(d)*pow(d, -1, 8) % 8
        atom = factor(1, 4, lambda _: exponent, ah)
        for k in (3, 2, 1):
            for j in range(1, k+1):
                if (atom >> j) & 1 and j*degree <= bound:
                    terms[k] ^= terms[k-j] << (j*degree)
            terms[k] &= mask
    return [[(v >> (u << (m-3))) & 1 for u in LABELS] for v in terms[1:]]


def run():
    start = process_time()
    formulas = {}
    for parts in PARTITIONS:
        states = graph(parts)
        assert len(states) <= 29
        formulas[parts] = fractions(parts)
        lengths = [len(p) for p in formulas[parts].values()]
        print("Euler parts, states, rational terms, monomials",
              parts, len(states), len(lengths), sum(lengths))
    print("Setup CPU", round(process_time()-start, 5))
    checks = 0
    for m in range(5, 19):
        rows = {p: extract(f, m-3) for p, f in formulas.items()}
        reference = direct(m)
        assert totals(rows) == reference, (m, rows, reference)
        checks += 9
    print("Direct checks", checks)
    for m in (27, 93, 1175, 1191, EXPONENT):
        tick = process_time()
        rows = {p: extract(f, m-3) for p, f in formulas.items()}
        line = totals(rows)
        print("m, all three-copy classes, totals, XOR, CPU", m,
              [rows[p] for p in PARTITIONS if sum(p) == 3],
              line, sum(map(sum, line)) % 2, round(process_time()-tick, 6))
        if m in (1175, 1191, EXPONENT):
            assert line[:2] == [[1, 0, 0], [0, 1, 0]]
        if m in (1175, 1191):
            n = 1+(29 << m)
            assert (pow(3, n >> 1, n) == n-1) == (m == 1175)
            assert sum(map(sum, line)) % 2 == int(m == 1191)
    print("CPU seconds", round(process_time()-start, 5))


if __name__ == "__main__":
    run()

"""Reduce the 8T borrow block to four signed scalar coefficients."""

from collections import defaultdict
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials
from proth_diffusion_borrowedge import polynomials
from proth_diffusion_borrowtheta import raw, requests
from proth_diffusion_boundary import transpose
from proth_diffusion_compose import apply
from proth_diffusion_lowzero import BASE, BITS, machine, section
from proth_diffusion_recode import combine


MATRICES, INITIAL, GOAL = machine(True)
REVERSE = [transpose(matrix) for matrix in MATRICES]


@cache
def pair(column, digit):
    middle = apply(column, REVERSE[2+(digit >> 1)])
    return apply(middle, REVERSE[2+(digit & 1)])


def leading():
    column = GOAL
    for bit in (1, 1, 0):
        column = apply(column, REVERSE[2*bit])
    candidates = [(0, column)]
    for k in reversed(range(10)):
        children = []
        for used, v in candidates:
            for digit in range(4):
                weight = used+((digit+int(digit == 2)) << k)
                if weight < 128 and (child := pair(v, digit)):
                    children.append((weight, child))
        candidates = children
    by_size = {v.bit_count(): v for _, v in candidates}
    assert len(candidates) == 79 and set(by_size) == {5, 20, 25, 32, 45}
    assert len(set(v for _, v in candidates)) == 5
    fixed = by_size[5]
    assert not apply(fixed, REVERSE[2]) and apply(fixed, REVERSE[3]) == fixed
    assert by_size[25] == fixed ^ by_size[20]
    basis = [fixed, by_size[20], fixed ^ by_size[32], by_size[45]]
    splits = {}
    for bits in range(16):
        v = combine(basis[i] for i in monomials(bits))
        splits[v] = (bits & 1, v ^ (fixed if bits & 1 else 0))
    assert len(splits) == 16
    print("20-bit prefixes, columns, rank", len(candidates), len(by_size), len(basis))
    return column, fixed, splits


def trace_column(fixed):
    """Check the terminal trace on every state including the first-one delay."""
    seeds = set(BASE)
    seeds.update((d, 0, 0, 0, -1, 0) for d in range(8))
    rows = sorted(seeds)
    seen = set(rows)
    for d, s, a, b, c, _ in rows:
        for i, j in BITS:
            for child in section({(d-i+16*j, s, a, b, c-2*i, 0)}):
                if child not in seen:
                    rows.append(child)
                    seen.add(child)
    assert len(rows) == 266
    trace = 1 << (len(rows)+14)
    for i, (d, s, a, b, c, _) in enumerate(rows):
        assert not s and a in (-1, 0) and b in (-1, 0) and c in (-2, -1, 0)
        if d == 15 and a+b+c >= -1:
            trace |= 1 << i
    assert trace == fixed


def start(column):
    """Group actual D_u costs at the initial split F=T."""
    rows = polynomials(8)
    result = {}
    for l in range(1, 9):
        for h in range((l+1)//2):
            total = 0
            for v in monomials(rows[8-l]):
                c = column
                for j in reversed(range(6)):
                    c = pair(c, ((v+h) >> (2*j)) & 3)
                total ^= c
            if total:
                result[l, h] = total
    assert len(result) == 18
    return result


def step(table):
    result = defaultdict(int)
    for (l, h), v in table.items():
        for r in range(4):
            c = pair(v, r)
            if not c:
                continue
            w = 4*h+r
            for digit in range(max(0, 2*w-2*l+1), w+1):
                lower = 2*l-digit
                if not digit & ~(1-2*lower):
                    result[lower, w-digit] ^= c
    return {key: v for key, v in result.items() if v}


def separate(table, splits):
    fixed_rows = set()
    rest = {}
    for (l, h), v in table.items():
        use_fixed, other = splits[v]
        if use_fixed and l >= 2*h+3:
            fixed_rows.add((l, h+1))
        if other:
            rest[l, h] = other
    assert all(l-2*h <= 4 for l, h in rest)
    return fixed_rows, rest


def recurrence(column, fixed, splits):
    fixed0 = {(3, 1), (4, 1), (5, 1), (6, 1), (6, 2), (7, 1), (7, 2), (8, 2), (8, 3)}
    stable = {(3, 1), (6, 1), (7, 3), (9, 3), (9, 4), (11, 5)}
    fixed1 = stable | {(5, 1), (5, 2), (6, 2)}
    cores = []
    table = start(column)
    for expected in (fixed0, fixed1, stable, stable):
        rows, core = separate(table, splits)
        assert rows == expected
        cores.append(core)
        table = step(core)
    assert [len(core) for core in cores] == [10, 6, 6, 6]
    assert cores[2] == cores[3]
    print("Core sizes and fixed rows", [len(core) for core in cores],
          len(fixed0), len(fixed1), len(stable))

    relations = {
        (3, 1): {(3, 1)}, (4, 1): {(5, 1), (7, 3)}, (5, 2): set(),
        (6, 2): {(5, 1)}, (7, 2): {(9, 3), (10, 4), (11, 5)},
        (7, 3): {(3, 1)}, (8, 3): set(), (9, 3): {(9, 3), (10, 4)},
        (9, 4): set(), (10, 4): set(), (11, 5): {(3, 1)},
    }
    for (l, s), expected in relations.items():
        actual, other = separate(step({(l, s-1): fixed}), splits)
        assert actual == expected and not other
    return cores, fixed0, fixed1, stable, relations


@cache
def lower_rows(f, l):
    """Literal signed paths, keeping each cost polynomial packed by ending gap."""
    if f == 1:
        return {l: 1}
    result = defaultdict(int)
    for digit in range(2*l):
        child = 2*l-digit
        if not digit & ~(1-2*child):
            for e, row in lower_rows(f//2, child).items():
                result[e] ^= row << (digit*f*f//4)
    return result


@cache
def low(e, cost):
    row = INITIAL
    for j in range(5):
        row = apply(row, MATRICES[2*((-e >> j) & 1)+((cost >> j) & 1)])
    return row


@cache
def high(x, cost, v, n):
    if not n:
        return v
    parent = high(x >> 1, cost >> 1, v, n-1)
    return apply(parent, REVERSE[2*(x & 1)+(cost & 1)])


def direct(f, l, h, v):
    width = f*f
    n = (width-1).bit_length()
    assert l-2*h <= f
    count = 0
    mask = (1 << width)-1
    for e, row in lower_rows(f, l).items():
        for cost in monomials((row >> (h*width)) & mask):
            x = (-e) % width
            left = low(e % 32, cost % 32)
            right = high(x >> 5, cost >> 5, v, n-5)
            count += (left & right).bit_count() % 2
    return count % 2


@cache
def tower(f, l, s):
    """Compute E_{l,s} by quadratic traces with an extra A_3 at the base."""
    depth = f.bit_length()+2
    goal = 128*s*f*f-8*f*l
    keep = (1 << (goal+1))-1
    base = [0, 1]
    for _ in range(2, 16*f*l+1):
        base.append(base[-1] ^ (base[-2] << 1))

    @cache
    def poly(j, e):
        if j == 1:
            return base[2*e]
        delta = (1 << (j-1))*((1 << j)-1)
        result = 0
        for a in range(min(e, goal//delta+1)):
            if not a & (2*(e-a-1)):
                result ^= poly(j-1, 2*(e-a)) << (a*delta)
        return result & keep

    p = poly(depth, 2*l)
    out = sum((p >> (goal-(1 << i))) & 1 for i in range(1, goal.bit_length(), 2)) % 2
    poly.cache_clear()
    return out


def controls(fixed, cores, fixed0, fixed1, stable, relations):
    keys = fixed0 | fixed1 | stable | set(relations)
    for f in (8, 16, 32):
        actual = {k: direct(f, k[0], k[1]-1, fixed) for k in keys}
        assert all(actual[k] == tower(f, *k) for k in keys)
        if f >= 16:
            assert all(actual[k] == int(k in {(3, 1), (7, 3), (9, 3), (11, 5)})
                       for k in relations if k not in {(4, 1), (6, 2)})
            assert actual[4, 1] == 1 ^ tower(f//2, 5, 1)
            assert actual[6, 2] == tower(f//2, 5, 1)
            for core in cores[1:3]:
                assert not sum(direct(f, l, h, v) for (l, h), v in core.items()) % 2
        lower_rows.cache_clear()
    print("Signed paths versus tower, terminal cores", 3*len(keys), 4)


def reduced(t):
    value = tower(t, 5, 1) ^ tower(t, 7, 1) ^ tower(t, 8, 2)
    value ^= tower(t//2, 5, 1) ^ tower(t//4, 5, 1)
    for j in range(5, t.bit_length()):
        value ^= tower(1 << j, 6, 1)
    return value


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    column, fixed, splits = leading()
    trace_column(fixed)
    result = recurrence(column, fixed, splits)
    controls(fixed, *result)
    for t in (32, 64, 128):
        answer = reduced(t)
        check = sum(raw(r) for r in requests(1024*t*t, 8*t, 16*t)) % 2
        assert answer == check
        print("T, reduced block, triangle", t, answer, check)
    print("CPU seconds", round(process_time()-begin, 4))

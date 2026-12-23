"""Check both window splits of the 147-band formula with the ordinary digit machine."""

from contextlib import redirect_stdout
from io import StringIO
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import rank
from proth_diffusion_boundary import transpose
from proth_diffusion_boundarycheck import N, repeated
from proth_diffusion_compose import apply, digit, initial, minimize
from proth_diffusion_core import ODDS
from proth_diffusion_highdigits import branches
from proth_diffusion_recode import prefixes, selectors
from proth_diffusion_scalar import multiply, power
from proth_diffusion_wide import recover
from proth_diffusion_windows import codes, final_rows, index, transition


def machine(bands):
    """Keep the four terminal heads in (x//M,A//M) order."""
    assert len(bands) == 147 and max(d for d, e in bands) == 64
    current = minimize(*initial(bands, 21))
    for bound in (21, 5):
        current, _ = digit(current, bound)
    edges, finals = current
    assert len(edges) == 430 and max(finals) < 16
    forward = tuple(zip(*edges))
    goals = [sum(((word >> h) & 1) << j for j, word in enumerate(finals))
             for h in range(4)]
    weights = [v.bit_count() for v in goals]
    assert weights == [59, 0, 59, 11]
    print("Dimension and four terminal column weights", len(edges), weights)
    return forward, goals


def parity(row, column):
    return (row & column).bit_count() % 2


def extremes(forward, goals):
    """Check low weights, then restrict the upper end by raw machine prefixes."""
    reverse = tuple(map(transpose, forward))
    goal = goals[0]
    assert not goals[1]
    assert not parity(repeated(1, forward[0], N), goal)
    length = (N-1)//2
    row = apply(repeated(1, forward[0], length), forward[2])
    row = apply(repeated(row, forward[0], length-1), forward[1])
    assert 2*length+1 == N and not parity(row, goal)
    allowed = prefixes()
    assert len(allowed) == 31
    for p in allowed:
        col = goal
        for i in reversed(range(8)):
            col = apply(col, reverse[(p >> i) & 1])
        assert not col

    def step(columns, bit):
        return {apply(col, reverse[2*x+bit]) for x in (0, 1) for col in columns} - {0}

    columns = {goal}
    for count in (2, 1, 0):
        columns = step(columns, 1)
        assert len(columns) == count

    # The digit inequality now implies x<M/2. Fix its top bit at zero.
    active = []
    for a in range(40, 64):
        columns = {apply(goal, reverse[a >> 5])}
        for j in reversed(range(5)):
            columns = step(columns, (a >> j) & 1)
        if columns:
            active.append(a)
    assert active == [40]
    print("Origin, x=R, allowed zero bytes, largest six-bit cost prefix", 0, 0, 31, 40)


def bottom(x, b, forward):
    assert max(x, b) < 256
    row = 1
    for j in range(8):
        row = apply(row, forward[2*((x >> j) & 1)+((b >> j) & 1)])
    return row


def scaled_rows(forward):
    """Enumerate the two actual lower digits at scale four and count squares directly."""
    rows = []
    for u in range(1, 4):
        assert 16*(64-15-15*u) > 13
        total = 0
        for d1 in range(15*u+1):
            child = 2*u+d1
            if d1 & ~(2*child+1):
                continue
            for d0 in range(60*u+4-4*d1):
                x = 2*child+d0
                if not d0 & ~(2*x+1):
                    total ^= bottom(x, 4*d1+d0, forward)
        probe = 0
        for i, a in enumerate(ODDS):
            for subset in range(u+1):
                c = u-2*subset
                if c <= 0 or subset & ~u:
                    continue
                number = a*a+256*a*c
                for x in range(1, isqrt(number)+1, 2):
                    y = isqrt(number-x*x)
                    if y > 0 and y % 2 == 0 and x*x+y*y == number:
                        probe ^= 1 << i
        rows.append((total, probe))
    assert [probe for row, probe in rows] == [1, 16, 2]
    return rows


def laurent_rows(forward):
    """Eight independent individual inputs recover every bit of each projected code."""
    inputs = [(1, 0), (1, 1), (2, 0), (3, 0), (3, 1), (4, 1), (4, 2), (5, 0)]
    precision = 315
    series = sum(1 << e for e in (1, 4, 16, 64, 256))
    roots = [tuple(branches(a, 2, precision)) for a in ODDS]
    rows = []
    for x, b in inputs:
        probe = 0
        for i, ((p, first), (q, second), (r, third)) in enumerate(roots):
            order = 4*x+(8*x+2)*r-p-q-64*b
            assert order < precision
            if order < 0:
                continue
            unit = multiply(first, second, precision)
            unit = multiply(unit, power(third, -8*x-2, precision), precision)
            value = multiply(unit, series, precision)
            probe |= ((value >> order) & 1) << i
        rows.append((bottom(x, b, forward), probe))
    masks = [probe for row, probe in rows]
    assert rank(masks) == 8
    print("Independent Laurent probes", masks)
    return rows


def check(forward, goals, rows, words, width):
    """Apply the actual low rows to all upper words, using head (0,1) at the endpoint."""
    assert len(words) == (1 << width)+1
    ones = 0
    for row, probe in rows:
        current = [repeated(row, forward[0], N-8-width)]
        for _ in range(width):
            current = [apply(state, forward[bit]) for bit in (0, 1) for state in current]
        actual = [parity(state, goals[0]) for state in current]
        actual.append(parity(current[0], goals[1]))
        assert actual == [parity(word, probe) for word in words]
        ones += sum(actual)
    print("Comparison count, ones", len(rows)*len(words), ones)
    return ones


def replay():
    with redirect_stdout(StringIO()):
        bands, _ = recover()
        groups = selectors()
    forward, goals = machine(bands)
    extremes(forward, goals)
    scaled = scaled_rows(forward)
    probes = laurent_rows(forward)
    selected = [sum(1 << index(*state) for state in group) for group in groups]
    matrices = [transition(bit) for bit in (0, 1)]
    end = final_rows(bands)
    tables = {}
    for k, nonempty, scaled_ones, probe_ones in ((1, 57, 85, 225), (3, 213, 327, 842)):
        words = codes(matrices, selected, end, k, 64)
        assert not words[0] and not words[-1]
        assert sum(bool(word) for word in words) == nonempty
        print("Split j, k, upper endpoint and nonempty codes", (k+5)//2, k, len(words)-1, nonempty)
        assert check(forward, goals, scaled, words, k+6) == scaled_ones
        assert check(forward, goals, probes, words, k+6) == probe_ones
        tables[k] = words
    assert tables[1] == tables[3][::4]


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))

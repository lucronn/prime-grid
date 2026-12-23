"""Independent machine replay of three window codes for the 164-band formula."""

from contextlib import redirect_stdout
from io import StringIO
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundary import transpose
from proth_diffusion_boundarycheck import N, repeated
from proth_diffusion_compose import apply, digit, initial, minimize
from proth_diffusion_fifth import recover
from proth_diffusion_recode import selectors
from proth_diffusion_widecheck import laurent_rows, parity, scaled_rows
from proth_diffusion_windows import codes, final_rows, index, transition


def build(bands):
    """Keep separate columns for all four terminal head pairs."""
    bound = max(d for d, e in bands)//3
    machine = minimize(*initial(bands, bound))
    for _ in range(2):
        machine, _ = digit(machine, bound)
        bound //= 4
    edges, finals = machine
    assert bound == 1
    forward = tuple(zip(*edges))
    reverse = tuple(map(transpose, forward))
    goals = [sum(((word >> h) & 1) << i for i, word in enumerate(finals)) for h in range(4)]
    weights = [v.bit_count() for v in goals]
    assert len(edges) == 430 and weights == [55, 0, 74, 8]
    print("Dimension and terminal column weights", len(edges), weights)
    return forward, reverse, goals


def high(reverse, goals, width):
    """Enumerate the high part of A, with all corresponding x bits zero."""
    columns = goals
    for _ in range(width):
        columns = [apply(column, reverse[bit]) for column in columns for bit in (0, 1)]
    return columns


def compare(forward, columns, rows, words, width):
    """Join each short row after eight low bits and the exact intervening zero run."""
    ones = 0
    for row, mask in rows:
        state = repeated(row, forward[0], N-8-width)
        actual = [parity(state, column) for column in columns[:len(words)]]
        expected = [parity(mask, word) for word in words]
        assert actual == expected
        ones += sum(actual)
    print("Comparisons and ones", len(rows)*len(words), ones)
    return ones


def extremes(forward, reverse, goals):
    """Inspect the input ranges and actual responses at three power-of-two weights."""
    goal = goals[0]
    assert not goals[1]
    assert not parity(repeated(1, forward[0], N), goal)
    length = (N-1)//2
    for power, expected in ((length-1, 1), (length, 0)):
        row = apply(repeated(1, forward[0], power), forward[2])
        row = apply(repeated(row, forward[0], power-1), forward[1])
        row = repeated(row, forward[0], N-2*power-1)
        assert parity(row, goal) == expected

    heads = high(reverse, [goal], 8)
    row = radix_rows(21)
    for width in (4, 5):
        allowed = {p for u in range(width) for v in monomials(row(u))
                   for p in range(2*v, 2*v+width-u)}
        live = sorted(p for p in allowed if heads[p])
        print("Width, admissible bytes, active", width, sorted(allowed), live)
        if width == 4:
            assert len(allowed) == 9 and not live
        else:
            assert live == [32]

    def step(columns, cost):
        return {apply(col, reverse[2*x+cost]) for x in (0, 1) for col in columns} - {0}

    cols = {goal}
    for count in (2, 1, 0):
        cols = step(cols, 1)
        assert len(cols) == count
    active = []
    for a in range(40, 64):
        cols = {apply(goal, reverse[a >> 5])}
        for j in reversed(range(5)):
            cols = step(cols, (a >> j) & 1)
        if cols:
            active.append(a)
    assert active == [40]
    print("Largest six-bit cost prefix", active[0])


def after_window(forward, reverse, goal):
    """Restrict x below 5R/8 after removing b_5 below (R/1024)^2."""
    head = high(reverse, [goal], 8)[32]
    cols = high(reverse, [head], 14)
    row = radix_rows(5461)
    hits = []
    for s in range(128):
        no_inner = 0
        if s % 32 == 0:
            no_inner = sum(1 << (1024*v) for v in monomials(row(s//32)))
        # A nonzero digit at T through 16T already puts b_5 above the cutoff.
        for minimum, support in ((2, no_inner), (0, row(s) ^ no_inner)):
            for v in monomials(support):
                for q in range(minimum, 128-s):
                    if cols[2*v+q]:
                        hits.append((s, v, q, minimum))
    assert hits == [(96, 2048, 0, 0), (112, 2048, 0, 0), (120, 2048, 0, 0),
                    (124, 2048, 0, 0), (125, 2047, 2, 0), (126, 2048, 0, 0)]
    print("Surviving (s,v,q) groups", [key[:3] for key in hits])

    # Check x=19R/32 and its immediate neighbours using the remaining D_z.
    length = (N-1)//2
    col = repeated(cols[4096], reverse[0], N-22-length)
    for i in reversed(range(5)):
        col = apply(col, reverse[2*((19 >> i) & 1)])
    col = repeated(col, reverse[0], length-5-12)
    assert not parity(repeated(1, forward[0], 12), col)
    for z in range(16):
        surviving = []
        for d in monomials(row(z)):
            state = 1
            for i in range(12):
                state = apply(state, forward[2*((z >> i) & 1)+((d >> i) & 1)])
            if parity(state, col):
                surviving.append(d)
        assert not surviving


def replay():
    with redirect_stdout(StringIO()):
        bands, _ = recover()
        groups = selectors()
    assert len(bands) == 164 and max(d for d, e in bands) == 64
    forward, reverse, goals = build(bands)
    extremes(forward, reverse, goals)
    after_window(forward, reverse, goals[0])
    scaled = scaled_rows(forward)
    probes = laurent_rows(forward)
    selected = [sum(1 << index(*state) for state in group) for group in groups]
    matrices = [transition(bit) for bit in (0, 1)]
    end = final_rows(bands)
    previous = []
    for j, nonempty, square_ones, probe_ones in ((3, 57, 87, 221), (4, 223, 369, 881),
                                                (5, 862, 1365, 3244)):
        k = 2*j-5
        words = codes(matrices, selected, end, k, 64)
        assert len(words) == (1 << (k+6))+1 and not words[0] and not words[-1]
        assert sum(bool(word) for word in words) == nonempty
        if previous:
            assert words[::4] == previous
        if j == 5:
            assert words[258] == 255
        previous = words
        columns = high(reverse, goals[:2], k+6)
        assert not any(columns[len(words)-1:])
        last = max(v for v, word in enumerate(words) if word)
        print("Split, nonempty codes, largest active cost", j, nonempty, last)
        assert compare(forward, columns, scaled, words, k+6) == square_ones
        assert compare(forward, columns, probes, words, k+6) == probe_ones


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))

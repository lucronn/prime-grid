"""Exact ranks of the joint row/column observations from local sphere parents."""
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from sys import platform
from time import perf_counter, process_time

from grid_sphere_tree import child
from grid_translate_family import B, E, R


def reduce_column(basis, value):
    while value and value.bit_length() in basis:
        value ^= basis[value.bit_length()]
    return value


def insert(basis, value):
    value = reduce_column(basis, value)
    if value:
        basis[value.bit_length()] = value


def shift_pair(value, size):
    """Multiply both group-ring components by the generator, not by its difference."""
    mask = 1 | (1 << size)
    return ((value << 1) & ~mask & ((1 << (2*size))-1)) | ((value >> (size-1)) & mask)


def predicted(sample, size, steps):
    """All rotations of the y=1, x=1 column, and of (0, W^(3k+4))."""
    degree = 3*steps+4
    second = 0
    if degree < size:
        second = sum(1 << (size+i) for i in range(degree+1) if i & ~degree == 0)
    basis = {}
    for _ in range(size):
        insert(basis, sample)
        insert(basis, second)
        sample = shift_pair(sample, size)
        second = shift_pair(second, size)
    return basis


def check(size, depth, logs, roots):
    """Directly enumerate all u,y modulo 4M and both literal child transitions."""
    modulus = 4*size
    values = range(1, modulus, 4)
    table = {}
    checked = 0
    toggles = 0
    for t in range(depth, -1, -1):
        steps = depth-t
        norm = 1 << (2*t+3)
        previous = table
        table = {}
        for u in values:
            for y in values:
                z = roots[(norm-4*u*u-3*y*y) % (2*modulus)]
                if steps == 0:
                    column = (1 << logs[y]) | (1 << (size+logs[z]))
                else:
                    column = 0
                    for sign in (-1, 1):
                        a, b, c = child((u, y, z), sign)
                        assert (4*a*a+3*b*b+c*c-4*norm) % (2*modulus) == 0
                        column ^= previous[a % modulus, b % modulus]
                table[u, y] = column
        basis = {}
        for y in values:
            for x in (1, 5):
                insert(basis, table[x*y % modulus, y])
        codimension = min(steps, size)+min(3*steps+4, size)
        assert len(basis) == 2*size-codimension
        model = predicted(table[1, 1], size, steps)
        assert len(model) == len(basis)
        for column in table.values():
            assert not reduce_column(model, column)
        checked += len(table)
        period = 1 << (3*steps+3).bit_length()
        if period < size:
            for offset in range(2*size):
                toggle = (1 << offset) | (1 << (offset ^ period))
                assert not reduce_column(basis, toggle)
                toggles += 1
    return checked, toggles


def controls():
    for size in (8, 16, 32, 64):
        logs = {pow(5, i, 4*size): i for i in range(size)}
        roots = {v*v % (8*size): v for v in logs}
        assert len(logs) == len(roots) == size
        cases = parents = toggles = 0
        for depth in sorted({0, 1, 2, 3, 4, 5, size//2, size+1}):
            total, swaps = check(size, depth, logs, roots)
            cases += depth+1
            parents += total
            toggles += swaps
        print("M, depth/suffix cases, parent columns, pure-axis toggles", size, cases, parents, toggles)


def prize():
    depth = (E-3)//2
    assert depth == R+B-1 == 166_096_419
    degree = 3*depth+4
    period_bits = (degree-1).bit_length()
    assert degree == 498_289_261 and period_bits == 29
    assert degree < 1 << R
    print("Depth, maximum second exponent, period bits, h minus period bits",
          depth, degree, period_bits, R-period_bits)

    # CRT existence bound. No integer of hundreds of millions of bits is formed.
    folder = Path(__file__).parent
    mirrors = {int(s.split()[0]) for s in (folder/"grid_sphere_mirror.tsv").read_text().splitlines()}
    extras = {int(s.split()[1]) for s in (folder/"grid_cube_cross.tsv").read_text().splitlines()}
    assert len(mirrors) == 191 and len(extras) == 677
    assert all(3 < q < 1 << 41 and q % 2 for q in mirrors | extras)
    slots = sum(i % 8 in (1, 7) and i % 3 != 0 and i % 5 != 0 for i in range(120))
    assert slots == 16
    bound = 2+24*slots*(((1 << 24)+119)//120)+41*(len(mirrors)+2451)
    gap = 54_000_000
    r, b = R-gap, B+gap
    assert len(extras) <= 2451 and bound+1 < gap
    assert 2*r+2*b+1 == E and r >= 2*b+2
    assert r-2 > period_bits+1
    print("CRT bit bound, anchor r and b, common low offset bits", bound, r, b, r-2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    wall = perf_counter()
    controls()
    split = process_time()
    prize()
    print("Checks CPU s, symbolic prize bounds CPU s, total elapsed s",
          round(split-start, 4), round(process_time()-split, 4), round(perf_counter()-wall, 4))
    rss = getrusage(RUSAGE_SELF).ru_maxrss
    print("Peak resident MiB", round(rss/(1024**2 if platform == "darwin" else 1024), 2))

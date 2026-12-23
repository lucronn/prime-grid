"""Merge the equal shifts of the oriented norm count before rotating."""

from itertools import islice

from quadratic_line_radius_strip_singular_grid_aligned import ANCHOR, NORMAL, center, pool
from quadratic_line_radius_strip_singular_grid_tower import correction, residues, rotate
from quadratic_line_radius_strip_singular_grid_weight import required


def grouped(counts):
    """Multiply (1 + X Y^h)^count[h] over F2[C3 x C_size]."""
    size = len(counts)
    assert size > 0 and size & (size-1) == 0
    rows = [1, 0, 0]
    stride = 1
    work = 0
    while len(counts) > 1:
        half = len(counts)//2
        carry = [0]*half
        for h, count in enumerate(counts):
            if count % 2:
                rows = [rows[k] ^ rotate(rows[(k-stride) % 3], h*stride, size)
                        for k in range(3)]
                work += 1
            carry[h % half] += count//2
        counts = carry
        stride *= 2
    if counts[0]:
        tail = (counts[0]-1) % 3+1
        for power in (1, 2):
            if tail & power:
                rows = [rows[k] ^ rows[(k-power*stride) % 3] for k in range(3)]
                work += 1
    assert work <= 2*size
    return rows, work


def by_ratios(items, s, group):
    modulus = 1 << (s-1)
    size = modulus//32
    z, coefficient, _ = group
    logs = {pow(33, i, modulus): i for i in range(size)}
    assert len(logs) == size
    base, b = z, 1
    counts = [0]*size
    for q, u, v in items:
        odd = z*(u+coefficient*v) % modulus
        ratio = q*pow(odd, -2, modulus) % modulus
        counts[logs[ratio]] += 1
        base = base*odd % modulus
        b = b*q % modulus
    rows, work = grouped(counts)
    wanted = rows[(-1-len(items)) % 3]
    result = set()
    for value, i in logs.items():
        if (wanted >> i) & 1:
            unit = base*value % modulus
            trace = (unit+2*b*pow(unit, -1, modulus)) % modulus
            result.symmetric_difference_update([(8*b-trace*trace) % (2*modulus)])
    return result, work


def checks():
    samples = [next(pool(ANCHOR)), *islice(pool(NORMAL), 513)]
    tests = maximum = 0
    for s in range(6, 16):
        group = residues(s)
        for n in (17, 158, 513):
            selected = samples[:n+1]
            reduced, work = by_ratios(selected, s, group)
            assert reduced == correction(selected, s, group)
            tests += 1
            maximum = max(maximum, work)
    print("Stock checks and most grouped rotations", tests, maximum)
    chosen = center(16384, 10, required)
    group = residues(10)
    actual, work = by_ratios(chosen, 10, group)
    assert actual == correction(chosen, 10, group)
    print("Ten-bit shifts and raw labels", work, sorted(actual))


def tallies():
    size = 512
    bound = required(15)+1+2_063_687
    for tail in (2, 3, 5, 6, bound//size):
        rows, work = grouped([tail*size]+[0]*(size-1))
        expected = [1, 0, 0]
        for _ in range(tail):
            expected = [expected[i] ^ expected[(i-size) % 3] for i in range(3)]
        assert rows == expected and work <= 2
    count, remainder = divmod(bound, size)
    counts = [count+(i < remainder) for i in range(size)]
    rows, work = grouped(counts)
    # Independent binary expansion by source bin, never materialize the factors.
    separate = [1, 0, 0]
    for i, multiplicity in enumerate(counts):
        while multiplicity:
            block = multiplicity & -multiplicity
            separate = [separate[k] ^ rotate(separate[(k-block) % 3], i*block % size, size)
                        for k in range(3)]
            multiplicity -= block
    assert separate == rows
    print("Synthetic factors, rotations, word ceiling", bound, work, 2*size*3*(size//64))


if __name__ == "__main__":
    checks()
    tallies()

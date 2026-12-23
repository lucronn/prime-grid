"""Toy binary panel elimination and conservative bulk-traffic counts."""

from fractions import Fraction as F
from math import ceil

import numpy as np

from quadratic_line_radius_strip_singular_grid_ray import stock, symbols
from structure import primes_through


def solve(rows, panel_size, group_size):
    """Bit zero is the right-hand side, and every other bit is a variable."""
    rows = rows.copy()
    pivots = []
    for start in range(0, len(rows), panel_size):
        stop = min(len(rows), start+panel_size)
        tables = []
        for base in range(start, stop, group_size):
            end = min(stop, base+group_size)
            mask = 0
            values = [0]
            for i in range(base, end):
                x = rows[i]
                if x < 2:
                    raise ValueError("dependent equations")
                p = 1 << (x.bit_length()-1)
                pivots.append(p)
                mask |= p
                for j in range(i+1, end):
                    if rows[j] & p:
                        rows[j] ^= x
                values += [x ^ v for v in values]
            table = {v & mask: v for v in values}
            assert len(table) == len(values)
            for i in range(end, stop):
                rows[i] ^= table[rows[i] & mask]
            tables.append((mask, table))
        for i in range(stop, len(rows)):
            for mask, table in tables:
                rows[i] ^= table[rows[i] & mask]
    result = 1
    for p, row in zip(reversed(pivots), reversed(rows)):
        if (result & row).bit_count() % 2:
            result |= p
    return result


def wheel_checks():
    for limit in (1024, 4096, 16384):
        wheel = [p for p in primes_through(limit) if p not in (2, 31)]
        n = len(wheel)+1
        cols, target = symbols(stock(n+66), wheel)
        target ^= cols[0] ^ cols[1]
        cols = [target, *cols[2:]]
        width = (n+7)//8
        packed = np.array([list(x.to_bytes(width, "little")) for x in cols], dtype=np.uint8)
        bits = np.unpackbits(packed, axis=1, bitorder="little")
        eq = np.packbits(bits[:, :n].T, axis=1, bitorder="little")
        rows = [int.from_bytes(row, "little") for row in eq]
        solution = solve(rows, 24, 6)
        residual = 0
        for i, x in enumerate(cols):
            if solution >> i & 1:
                residual ^= x
        assert solution & 1 and residual == 0
        print("Equations, selected including anchors", n, solution.bit_count()+1)


def checks():
    count = 0
    for n in range(1, 42):
        rows = [(1 << i) | (i*i+11) % (1 << i) for i in range(n, 0, -1)]
        for group in (1, 2, 3, 6):
            answer = solve(rows, 11, group)
            assert all((r & answer).bit_count() % 2 == 0 for r in rows)
            count += 1
    try:
        solve([7, 4, 7], 2, 2)
    except ValueError:
        print("Triangular checks, rejected repeated row", count, True)
    else:
        raise AssertionError("deficient input accepted")


def traffic():
    n, m, k, t = 2_063_688, 2_100_000, 3072, 6
    row_bytes = 8*ceil((m+1)/64)
    panels = ceil(n/k)
    memory = (2*k+2**t*(k//t))*row_bytes
    # One read and one write of all active rows per panel. Add input, output and replay.
    external = (2*sum(n-start for start in range(0, n, k))+3*n)*row_bytes
    groups = ceil(n/t)
    combines = sum(max(0, n-start-t) for start in range(0, n, t))
    # Table creation and direct elimination inside each group.
    combines += groups*(2**t-1+t*(t-1)//2)
    # One complete row scan per pivot, plus back substitution (two reads).
    main = (3*combines+3*n)*row_bytes
    # Charge a separate 64-bit word load for each pivot-key bit on every combination.
    main += 8*t*combines
    assert memory < 12*10**9
    internal_days = F(main, 320*10**9*86400)
    external_days = F(external, 10**9*86400)
    print("Row bytes, panels, scratch, primary, combinations", row_bytes, panels,
          n*row_bytes, memory, combines)
    print("Bulk device bytes and days, external bytes and days", main, float(internal_days),
          external, float(external_days))
    assert internal_days < 12 and external_days < 5


if __name__ == "__main__":
    traffic()
    checks()
    wheel_checks()

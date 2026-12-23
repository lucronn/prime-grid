"""Use ordinary powers at a fixed index to locate every singleton in 18 or 19 bits."""

from math import isqrt
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import arb, ctx

from grid_sphere_four import SIZE, Y, Z, depths, odd_table, select
from grid_sphere_fourread import coordinates
from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_eta_window import dilate, multiply, theta

BUDGET = 54
POWERS = [5] + [29 + 96 * j for j in range(48)]


def power_masks(limit, addresses, initial):
    """Store index 5+12i at bit L-1-i. W^24 is a sum of four square series."""
    size = len(initial)
    row = gp.mpz.from_bytes(
        np.packbits(initial[::-1], bitorder="little").tobytes(), "little"
    )
    take = size - 1 - addresses // 12
    table = np.empty((len(addresses), len(POWERS)), dtype=bool, order="F")
    for col, power in enumerate(POWERS):
        if col:
            step = (power - POWERS[col - 1]) // 12
            new = gp.mpz(0)
            for scale in (step, 2 * step, 3 * step, 6 * step):
                for t in range(1, isqrt(limit // (12 * scale)) + 1):
                    new ^= row >> (scale * t * t)
            row = new
        data = np.frombuffer(row.to_bytes((size + 7) // 8, "little"), dtype=np.uint8)
        table[:, col] = np.unpackbits(data, bitorder="little")[take]
    return np.ascontiguousarray(table)


def reference(addresses, table):
    """Compute the same entries by multiplying separate Frobenius factors."""
    size = Z // 12
    initial = coordinates(Z)[5::12]
    row = gp.mpz.from_bytes(np.packbits(initial, bitorder="little").tobytes(), "little")
    for col, power in enumerate(POWERS):
        if col:
            gap = power - POWERS[col - 1]
            for p in (gap // 3, 2 * gap // 3):
                new = gp.mpz(0)
                for t in range(1, isqrt(Z // p) + 1):
                    if t % 3:
                        new ^= gp.f_mod_2exp(row << (p * (t * t - 1) // 12), size)
                row = new
            row = gp.f_mod_2exp(row << (gap // 12), size)
        data = np.frombuffer(row.to_bytes((size + 7) // 8, "little"), dtype=np.uint8)
        assert np.array_equal(
            table[:, col], np.unpackbits(data, bitorder="little")[addresses // 12]
        )


def control():
    limit = 6143
    addresses = np.arange(5, limit + 1, 12)
    _, flags = odd_table(limit)
    table = power_masks(limit, addresses, flags)
    w = theta(limit)[0]
    for col, power in enumerate(POWERS):
        value = 1
        for bit in range(power.bit_length()):
            if power & (1 << bit):
                value = multiply(value, dilate(w, 1 << bit, limit), limit)
        assert all(
            bool((value >> int(r)) & 1) == table[i, col]
            for i, r in enumerate(addresses)
        )
        even = dilate(w, 8, limit) if col == 0 else 0
        if col:
            even = 1
            for bit in range((power + 3).bit_length()):
                if (power + 3) & (1 << bit):
                    even = multiply(even, dilate(w, 1 << bit, limit), limit)
        assert (value ^ even) & ((1 << (limit + 1)) - 1) // 3 == 0
    print("Direct small powers checked", len(POWERS))


def full_table():
    ps, flags = odd_table(Z)
    addresses = ps[ps > Y]
    table = power_masks(Z, addresses, flags[: Z // 12])
    assert len(addresses) == SIZE and table[:, 0].all()
    return addresses, table


def run():
    ctx.prec = 128
    start = process_time()
    addresses, table = full_table()
    built = process_time()
    hist = depths(table)
    print(
        "Depths and CPU for build, paths", hist, built - start, process_time() - built
    )
    assert hist == {18: 166_290, 19: 191_708}
    assert 2 * hist[18] + hist[19] == 1 << 19
    for width in (38, 39):
        packed = np.packbits(table[:, 1 : width + 1], axis=1)
        count = len(np.unique(np.ascontiguousarray(packed).view("V5")))
        print("Masks, distinct signatures", width, count)
        assert count == SIZE - int(width == 38)
    for index in (0, 1, 500, 200_000, SIZE - 1):

        def query(draw, col, selected=index):
            return draw == 34 and table[selected, col]

        assert select(addresses, table, 18, query, BUDGET) == (
            34,
            int(addresses[index]),
        )
    clean = arb("0.01965434")
    charge = arb("3.975e-8")
    for cap in (53, 54):
        floor = 1 - (1 - hist[18] * clean / SIZE) * (1 - clean) ** (cap - 19)
        print("Budget and lower bound", cap, floor - cap * charge)
        if cap == 54:
            assert floor - cap * charge > arb("0.50535698")
    print("Seconds per answer", (YEAR - SETUP - 2 * PROOF) // BUDGET)
    reference(addresses, table)
    print("Independently checked address bits", table.size)
    control()
    print("Total CPU", process_time() - start)


if __name__ == "__main__":
    run()

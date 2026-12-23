"""Audit mixed exponent windows and the variable cyclotomic width bound."""

import argparse
import resource
from time import process_time

import numpy as np
from gmpy2 import mpz, popcount

from grid_parallel_pelldiskmiddenserectsignsample import D, grid
from grid_parallel_pelldiskmiddenserectsignsamplerotate import MASK, details, prefix

# Independent uniform zero-based draws with replacement from the active cells.
DRAW = (
    687579,
    1467426,
    1979703,
    2173632,
    1619062,
    1091432,
    796477,
    2349902,
    900941,
    1766036,
    1867526,
    1747293,
)
CELLS = 2_366_467
OBSERVED = (
    (337_467_128, 334_827_913),
    (338_528_704, 335_883_486),
    (337_871_965, 335_230_919),
    (337_170_512, 334_542_469),
    (336_641_883, 334_009_972),
    (335_365_833, 332_746_795),
    (334_312_912, 331_699_992),
    (339_247_706, 336_594_007),
    (338_306_448, 335_657_513),
    (336_145_281, 333_514_969),
    (336_634_684, 334_005_270),
    (338_313_703, 335_670_852),
)
MIN_BITS = 332_197_094
CHARGE = MIN_BITS // 54
YEAR_BITS = 320 * 10**9 * 8 * 31_557_600


def mixed(e):
    # A window starts after one or more leading bits. Its next eight
    # bits are mixed if any of the seven internal transitions is set.
    changes = e ^ (e >> 1)
    pairs = changes | (changes >> 1)
    first_four = pairs | (pairs >> 2)
    last_three = pairs | (changes >> 2)
    flags = first_four | (last_three >> 4)
    return popcount(flags >> 23) - popcount(flags >> (e.bit_length() - 8))


def addresses():
    cols, rows = grid()
    prefix(cols, rows)
    bits = np.unpackbits(np.frombuffer(MASK.read_bytes(), np.uint8), bitorder="little")
    signs = bits[:-6].reshape(-1, 2)
    values = np.multiply.outer(list(rows), list(cols)).ravel()
    positions = np.flatnonzero(
        (values <= 15_884_389_367) & (signs[:, 0] | signs[:, 1]).astype(bool)
    )
    assert len(positions) == CELLS
    results = []
    for index in DRAW:
        address = int(positions[index])
        row, col = divmod(address, len(cols))
        s, q = list(cols)[col], list(rows)[row]
        p, _ = details(cols, rows, s, q)
        results.append((s, q, p, -1 if signs[address, 1] else 1))
    return results


def measure(s, q, p, sign):
    y = mpz(3 * s * q) ** D
    assert y % p == 0
    power = (y // p) * (y + sign)
    windows = power.bit_length() - 31
    count = mixed(power)
    assert 99 * windows <= 100 * count <= 100 * windows
    return int(windows), int(count)


def audit():
    assert len(OBSERVED) == len(DRAW) == 12
    assert all(
        99 * windows <= 100 * count <= 100 * windows for windows, count in OBSERVED
    )
    for i in range(1, 4096):
        e = mpz(i) * (2**47 + 1) + 2**36 - 2**23
        digits = bin(e)[2:]
        literal = sum(
            len(set(digits[j : j + 8])) > 1 for j in range(1, len(digits) - 30)
        )
        assert mixed(e) == literal
    assert 3 * (2 * D) < 2**25
    assert 2**23 > CHARGE + 13
    assert 2**31 > 6 * (CHARGE + 13)
    assert pow(2, 2 * D, 3**15) == 1
    assert all(pow(2, 2 * D // p, 3**15) != 1 for p in (2, 3))
    assert 2 * D > CHARGE
    # An unequal lift requires at least MIN_BITS in the discrepancy norm.
    degrees = [1] + [2 * 3**i for i in range(15)]
    checked = 0
    for left in degrees:
        for right in degrees:
            d = max(left, right)
            if d > 27 * min(left, right):
                continue
            assert 54 * left >= 2 * d and 54 * right >= d
            assert 54 * (left + right) >= 43 * d
            checked += 1
    minimum = MIN_BITS - 28 + 1 - 31
    cost = CHARGE * minimum * CELLS
    fraction = 32 * 100 * YEAR_BITS / (99 * cost)
    print("Degree pairs, bits per window, min windows", checked, CHARGE, minimum)
    print(
        "Full base chain years, 99% mixed years",
        cost / (32 * YEAR_BITS),
        99 * cost / (3200 * YEAR_BITS),
    )
    print("Fraction bound and probability for twelve", fraction, fraction ** len(DRAW))
    assert 3200 * YEAR_BITS < 99 * cost
    assert (3200 * YEAR_BITS) ** len(DRAW) * 1000 < (99 * cost) ** len(DRAW)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
    parser = argparse.ArgumentParser()
    parser.add_argument("--pair", type=int, choices=range(6))
    args = parser.parse_args()
    audit()
    locations = addresses()
    if args.pair is not None:
        for j in (2 * args.pair, 2 * args.pair + 1):
            start = process_time()
            result = measure(*locations[j])
            assert result == OBSERVED[j]
            print("Draw", j, locations[j], result, round(process_time() - start, 3))


if __name__ == "__main__":
    main()

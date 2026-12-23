"""One ordinary x²+7y² screen. The selector receives Boolean answers only."""

import numpy as np
from flint import arb, ctx

from grid_sphere_aligned import EXPONENT, HIGH, LIMIT, RESIDUE_BITS, START_BITS, WIDTH
from grid_sphere_plain import wheel_product
from proth_diffusion_filter import PROOF, SETUP, YEAR

LINES = 1360
BLOCKS = 16
SIZE = 384
BITS = 64
DEPTH = 26
CALLS = 49_000
WORD = 1 << BITS
OCCUPANCY = 5725
SPAN = RESIDUE_BITS + START_BITS - 1
SIEVE = 104_680_000
CUTOFF = 200_000_000


def locate(ask, start, stop, below, depth=DEPTH):
    """Ask for intervals of labels and affine images. None means skip this block."""
    if not ask(start, stop, 1, 0, 0, WORD):
        return None
    slope = 2 * below(WORD // 2) + 1
    shift = below(WORD)
    low, high = 0, WORD
    for _ in range(depth):
        middle = (low + high) // 2
        left = (low, middle)
        right = (middle, high)
        if below(2):
            left, right = right, left
        if not ask(start, stop, slope, shift, *left):
            low, high = right
        elif ask(start, stop, slope, shift, *right):
            return None
        else:
            low, high = left
    # At least one pair exists. Its coordinates are never returned.
    while stop - start > 1:
        middle = (start + stop) // 2
        if ask(start, middle, 1, 0, 0, WORD):
            stop = middle
        else:
            start = middle
    return start


def select(lines, below, size=SIZE, blocks=BLOCKS, budget=CALLS):
    """Consume up to LINES fresh oracles. Stop on the first proposal or exhaustion."""
    remaining = budget

    class BudgetExceeded(Exception):
        pass

    def ask(*args):
        nonlocal remaining
        if not remaining:
            raise BudgetExceeded
        remaining -= 1
        return oracle(*args)

    for line, oracle in zip(range(LINES), lines, strict=False):
        for start in range(0, blocks * size, size):
            try:
                index = locate(ask, start, start + size, below)
            except BudgetExceeded:
                return None, budget
            if index is not None:
                return (line, index), budget - remaining
    return None, budget - remaining


def character_product(count):
    """Upper endpoint for the finite product of 1-chi(p)/p, including 2."""
    odds = np.ones(LIMIT // 2, dtype=bool)
    odds[0] = False
    for p in range(3, 3000, 2):
        if odds[p // 2]:
            odds[p * p // 2 :: p] = False
    assert int(odds.sum()) + 1 == count
    chi = np.array([0, 1, 1, -1, 1, -1, -1])
    direct = arb(1) / 2
    cutoff = 65536
    for p in range(3, cutoff, 2):
        if odds[p // 2]:
            direct *= 1 - arb(int(chi[p % 7])) / p
    scale = 1 << 48
    primes = 2 * np.flatnonzero(odds[cutoff // 2 :]) + cutoff + 1
    tail = int((-chi[primes % 7] * (scale // primes)).sum())
    return direct * (arb(tail + len(primes)) / scale).exp()


def occupancy():
    count, lower, upper = wheel_product(LIMIT)
    rho = character_product(count)
    assert rho < arb(".84218")
    two = arb(2)
    logtwo = two.log()
    error = 1026
    assert (96 + 1 + 10) / (2 * logtwo) + 23 * (1 + 23 * logtwo) < error
    constant = arb.pi() / arb(7).sqrt()
    limit = (logtwo * constant * rho / lower).sqrt()
    z = arb(SIEVE)
    harmonic = (
        2 * limit * (z + error) * (z + error).sqrt() / ((z - error) * arb.pi().sqrt())
    )
    main = WIDTH * upper * harmonic / (z * logtwo)
    assert SPAN - 2 * SIEVE - 80 > 1100 and SPAN - HIGH // 2 > 1100
    occupied = main * (1 + 1 / arb(LIMIT)) + WIDTH * two**-80 + two**-1000
    print("Character product upper, harmonic upper, occupied", rho, harmonic, occupied)
    assert occupied < OCCUPANCY


def collision():
    """Union bound for pairs sharing a low word at one and the same position."""
    logtwo = arb(2).log()
    root = arb(7).sqrt()
    assert SPAN - CUTOFF > 1000 and 2 * BITS < EXPONENT
    assert EXPONENT % 2 == 0 and CUTOFF // 2 - 12_097_365 - BITS - 5 > 87_000_000
    assert 3 * EXPONENT // 2 + 1000 < 2 * 87_000_000
    assert START_BITS >= 100 and (3 + arb(7 * BLOCKS * SIZE) / 2**100) < arb("3.01")
    small = (1 + arb(2) ** -1000) * arb.pi() * (1 + CUTOFF * logtwo / 2) / root
    large = 16 * arb("3.01") / root * (2 + (HIGH - CUTOFF) * logtwo / 4)
    print("Small and large divisibility charges before division by 2^65", small, large)
    assert small + large < 500_000_000
    return arb(500_000_000) * LINES * BLOCKS * SIZE / (2 * WORD)


def bounds():
    ctx.prec = 160
    occupancy()
    alias = collision()
    length = BLOCKS * SIZE
    positions = LINES * length
    clean = (
        arb(length)
        / WIDTH
        * (
            arb(".9999998")
            - arb(length - 1) / (2 * WIDTH)
            - arb(SIZE - 1) * OCCUPANCY / WIDTH
        )
    )
    success = 1 - (1 - clean) ** LINES
    cap = 7300
    mean = arb(positions * OCCUPANCY) / WIDTH
    overflow = (-2 * (cap - mean) ** 2 / (LINES * BLOCKS**2)).exp()
    extra = arb("1.076e-8") * positions / WIDTH
    persistence = arb(cap) / (1 << DEPTH)
    x = arb("1.04")
    available = CALLS - LINES * BLOCKS - 2 * DEPTH - (SIZE - 1).bit_length()
    tail = (2 * x**2 / (4 - x - x**2)) ** cap / x**available
    assert mean < cap and tail < arb("5e-16")
    print("Gross chance, mean blocks, overflow, alias", success, mean, overflow, alias)
    net = success - overflow - alias - persistence - tail - extra
    print(
        "Extra, persistence, calls tail, selection floor", extra, persistence, tail, net
    )
    print("Average seconds available per call", (YEAR - SETUP - 2 * PROOF) / CALLS)
    assert net > arb(".52816")


if __name__ == "__main__":
    bounds()

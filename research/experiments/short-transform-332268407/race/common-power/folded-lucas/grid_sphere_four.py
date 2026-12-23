"""A prime-address panel read using only coefficients of one binary theta power."""

from collections import Counter
from math import isqrt
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import arb, ctx

from grid_sphere_aligned import HIGH
from grid_sphere_plain import digest
from grid_sphere_window import combine, primes
from proth_diffusion_filter import PROOF, SETUP, YEAR

Z = 24_000_000
Y = Z // 25 + 1
M = 332_192_813
S = 110_730_981
DEPTH = 14
SHIFTS = 80
LIMIT = Z + 72 * (SHIFTS - 1) ** 2
BUDGET = 57
SIZE = 357_998
LEVEL = 26_140_000


def odd_table(limit):
    """Coefficients of W^5 at positive indices 5 mod 12, starting at five."""
    ps = primes(limit)
    ps = ps[ps % 12 == 5]
    flags = np.zeros(limit // 12 + 1, dtype=bool)
    for t in range(1, isqrt(limit // 5) + 1, 2):
        if t % 3 == 0:
            continue
        block = ps[: ps.searchsorted(limit // (t * t), side="right")]
        flags[block * (t * t) // 12] = True
        for p in block[: block.searchsorted(t, side="right")]:
            if gp.remove(t, int(p))[1] % 2:
                flags[int(p) * t * t // 12] = False
    return ps, flags


def signatures():
    ps, flags = odd_table(LIMIT)
    addresses = ps[(ps > Y) & (ps <= Z)]
    assert len(addresses) == SIZE and flags.sum() == 437_744
    offsets = 6 * np.arange(SHIFTS) ** 2
    table = np.empty((len(addresses), SHIFTS), dtype=bool)
    for col, shift in enumerate(offsets):
        table[:, col] = flags[addresses // 12 + shift]
    assert table[:, 0].all()
    return addresses, table


def partition(table):
    """Pick the first most balanced column, including at the final split."""
    if len(table) == 2:
        col = int(np.argmax(table[0] != table[1]))
    else:
        counts = table.sum(axis=0, dtype=np.int32)
        col = int(np.argmin(abs(2 * counts - len(table))))
    yes = table[:, col]
    if np.all(yes == yes[0]):
        raise ValueError("indistinguishable addresses")
    return col, yes


def depths(table):
    """Exercise all singleton paths with the same deterministic tie breaks."""
    counts = Counter()

    def visit(rows, depth):
        if len(rows) == 1:
            counts[depth] += 1
            return
        if len(rows) == 2:
            assert np.any(rows[0] != rows[1])
            counts[depth + 1] += 2
            return
        _, yes = partition(rows)
        visit(rows[yes], depth + 1)
        visit(rows[~yes], depth + 1)

    visit(table, 0)
    return counts


def select(addresses, table, minimum, query, cap=BUDGET):
    """query(draw, c) returns one bit. Stop on the first odd parity."""
    draw = 0
    while cap > minimum:
        cap -= 1
        if query(draw, 0):
            rows = table
            possible = addresses
            while len(rows) > 1 and cap:
                col, yes = partition(rows)
                keep = yes if query(draw, col) else ~yes
                rows, possible = rows[keep], possible[keep]
                cap -= 1
            if len(rows) == 1:
                return draw, int(possible[0])
            return None
        draw += 1
    return None


def obstructions():
    """Give every exceptional even index its own inert prime."""
    slots = {8 * t * t for t in range(1, isqrt(Z // 8) + 1) if t % 3}
    assert len(slots) == 1155
    for c in range(1, SHIFTS):
        slots.update(8 * (t * t - 9 * c * c) for t in range(1, 3 * c) if t % 3)
    assert len(slots) == 5619
    qr = {}
    p = LIMIT
    for r in sorted(slots):
        p = int(gp.next_prime(p))
        while p % 4 != 3:
            p = int(gp.next_prime(p))
        qr[r] = p
    assert p == 24_640_019
    return qr


def wheel():
    """All p from 5 through Y to the first exponent with p^e > Z."""
    base = (gp.primorial(Y) // 6) ** 2
    for p in map(int, primes(isqrt(Z))[1:]):
        power = p * p
        while power <= Z:
            base *= p
            power *= p
    return base


def encode(qr):
    """Return B0,C and log2 L for B=B0+(2^S C)v, 0<=v<L."""
    pairs = []
    for r, p in qr.items():
        square = p * p
        residue = (r * pow(2, M, square) + p) % square
        pairs.append((gp.mpz(residue), gp.mpz(square)))
    ternary = gp.mpz(3) ** DEPTH
    residue, odd = combine(
        [combine(pairs), (ternary, 3 * ternary), (gp.mpz(0), wheel())]
    )
    # Align one step above D/2. All inversions use the short odd modulus.
    offset = (2 * Z + 1) * gp.powmod(2, M - 1, odd) + 1
    code = (residue - offset) * gp.powmod(2, -S, odd) % odd
    first = (gp.mpz(1) << (M - 1)) + 1 + ((odd + code) << S)
    length_bits = M - 2 - S - odd.bit_length()
    return first, odd, length_bits


def panel(first, odd, length_bits, below):
    draw = below(gp.mpz(1) << length_bits)
    return first + ((odd * draw) << S)


def bounds(hist, odd, length_bits, qr):
    ctx.prec = 128
    two = arb(2)
    logtwo = two.log()
    f = two
    for p in list(map(int, primes(Y))) + list(qr.values()):
        f *= arb(p) / (p - 1)
    assert arb("24.54077") < f < arb("24.54078")
    assert (M - 1) * logtwo > 100_000_000 * arb(10).log()
    assert HIGH < 3 * S - 1 and Z + 1 < 1 << (HIGH - M)
    assert Y * Y > Z and Z < 25 * Y
    assert S + odd.bit_length() + 2 * LEVEL < HIGH // 2
    assert length_bits - HIGH // 2 - 2 * LEVEL > 35_000
    p = arb("24.54077") / (HIGH * logtwo)
    q = arb("24.54078") / ((M - 1) * logtwo)
    pair = q * arb("24.54078") * (1 + 1 / arb(Y)) / (LEVEL * logtwo)
    clean = p - (SIZE - 1) * pair - two**-100
    leakage = SIZE * (arb("24.54078") / ((M - 162) * logtwo * Y) + two**-79)
    assert SIZE * clean > arb("0.01965434") and leakage < arb("3.975e-8")
    assert sum(hist.values()) == SIZE
    remaining = arb(0)
    accepted = 0
    for cap in range(min(hist) + 1, BUDGET + 1):
        accepted += hist[cap - 1]
        assert 0 <= remaining < arb("0.75")
        remaining += (1 - remaining) * accepted * clean - remaining * (
            SIZE - accepted
        ) * (q + two**-100)
        if cap in (BUDGET - 1, BUDGET):
            print("Budget, net lower estimate", cap, remaining - cap * leakage)
    assert remaining - BUDGET * leakage > arb("0.50642")
    print("Wheel ratio, isolated term, per-panel leakage", f, SIZE * clean, leakage)
    print("Seconds available per coefficient", (YEAR - SETUP - 2 * PROOF) / BUDGET)


def full():
    start = process_time()
    qr = obstructions()
    first, odd, length_bits = encode(qr)
    assert (odd.bit_length(), length_bits) == (3_049_709, 218_412_121)
    step = odd << S
    unit = gp.mpz(1)
    assert first - step > unit << (M - 1)
    assert first + (step << length_bits) < unit << M
    state = gp.random_state(20261228)
    b = panel(first, odd, length_bits, lambda n: gp.mpz_random(state, n))
    assert b % 24 == 9 and gp.bit_scan1(b - 1) >= S
    print("Wheel bits, draw bits, B digest", odd.bit_length(), length_bits, digest(b))
    del b, first, step
    encoded = process_time()
    addresses, table = signatures()
    hist = depths(table)
    assert (int(addresses[0]), int(addresses[-1])) == (960_017, 23_999_981)
    print("Depths", sorted(hist.items()))
    print("Mean depth", sum(k * n for k, n in hist.items()) / SIZE)
    bounds(hist, odd, length_bits, qr)
    print("Encoding CPU, total CPU", encoded - start, process_time() - start)


if __name__ == "__main__":
    full()

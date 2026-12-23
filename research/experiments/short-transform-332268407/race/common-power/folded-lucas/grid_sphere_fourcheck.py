"""Independent wheel residues, positive-pair signatures and U3 support checks."""

from math import isqrt, prod
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import fmpz

from grid_sphere_four import (
    BUDGET,
    DEPTH,
    LIMIT,
    SHIFTS,
    SIZE,
    M,
    S,
    Y,
    Z,
    encode,
    obstructions,
    odd_table,
    select,
    signatures,
)
from grid_sphere_fourread import coordinates
from grid_sphere_window import primes
from proth_eta_window import indices, insert_row


def check_wheel():
    qr = obstructions()
    first, odd, _ = encode(qr)
    k = first + (gp.mpz(Z) << M)
    assert k % (3 ** (DEPTH + 1)) == 3**DEPTH
    assert gp.bit_scan1(k - 1) >= S
    powers = []
    for p in map(int, primes(Y)[1:]):
        power = p
        while power <= Z:
            power *= p
        powers.append(power)
    # Independent product tree. Checking divisibility by its root suffices for
    # all of these conditions because each prescribes the same residue.
    while len(powers) > 1:
        powers = [
            prod(powers[i : i + 32], start=gp.mpz(1)) for i in range(0, len(powers), 32)
        ]
    assert k % powers[0] == 0
    extra = prod((gp.mpz(p) ** 2 for p in qr.values()), start=gp.mpz(1))
    assert odd == powers[0] * extra * 3 ** (DEPTH + 1)
    assert len(set(qr.values())) == len(qr)
    code = k % extra
    unit = gp.powmod(2, M, extra)
    for r, p in qr.items():
        assert LIMIT < p and p % 4 == 3 and fmpz(p).is_prime()
        assert (code % (p * p) - r * (unit % (p * p))) % (p * p) == p
    assert all(
        r in qr
        for c in range(SHIFTS)
        for t in range(1, 3 * c)
        if t % 3
        for r in [8 * (t * t - 9 * c * c)]
    )
    assert all(8 * t * t in qr for t in range(1, isqrt(Z // 8) + 1) if t % 3)
    for c in range(1, SHIFTS):
        assert gp.remove(72 * c * c, 3)[1] < DEPTH
    assert 5 * 3**DEPTH < Z
    print("Odd wheel primes, exceptional slots", len(primes(Y)), len(qr))


def check_blockers():
    # Odd r=pR with p <= 24, p=5 mod 12 and R>Y. A single common
    # list avoids both possible p. Test every eligible R, even for p=17.
    candidates = primes(Z // 5)
    candidates = candidates[(candidates > Y) & (candidates % 12 == 1)]
    assert len(candidates) == 64_896
    for ell in map(int, primes(71)):
        if ell in (3, 5, 17):
            continue
        squares = np.arange(ell) ** 2 % ell
        candidates = candidates[np.isin((-2 * candidates) % ell, squares)]
    assert not len(candidates)
    blockers = [p for p in map(int, primes(5100)) if p**2 > Z and p % 8 in (5, 7)]
    assert len(blockers) >= 2
    print("Residual big primes after the common blocker list", len(candidates))


def check_table():
    high = coordinates(LIMIT)
    ps, flags = odd_table(LIMIT)
    assert np.array_equal(flags[: len(high[5::12])], high[5::12])
    expected = np.zeros_like(high)
    t = np.arange(1, isqrt(LIMIT // 8) + 1)
    t = t[t % 3 != 0]
    expected[8 * t * t] = True
    assert np.array_equal(expected[::2], high[::2])
    positions, table = signatures()
    assert np.array_equal(ps[(ps > Y) & (ps <= Z)], positions)
    for col in range(SHIFTS):
        assert np.array_equal(table[:, col], high[positions + 72 * col * col])
    for width in (77, 78):
        packed = np.packbits(table[:, :width], axis=1)
        words = np.ascontiguousarray(packed).view("V10")
        assert (len(np.unique(words)) == SIZE) == (width == 78)
    print("Small-series comparisons, address bits", len(high[5::12]), table.size)

    # Exercise actual query calls on empty, singleton, double and triple rows.
    for chosen in ([], [0], [SIZE // 2], [SIZE - 1], [20, 720], [1, 2, 3]):
        bits = np.bitwise_xor.reduce(table[chosen], axis=0)
        queries = []

        def query(draw, col, answer=bits, calls=queries):
            calls.append((draw, col))
            return draw == 1 and answer[col]

        result = select(positions, table, 12, query)
        assert len(queries) <= BUDGET and len(set(queries)) == len(queries)
        if len(chosen) == 1:
            assert result == (1, positions[chosen[0]])
        elif len(chosen) % 2 == 0:
            assert result is None
        else:
            print("Three simultaneous marks, proposal", positions[chosen], result)
    for hits in range(80):
        for good in range(hits + 1):
            # The payoff is affine in the remaining success floor.
            for continuation in (0, 3):
                payoff = continuation if hits % 2 == 0 else 4 * int(hits == good == 1)
                rhs = continuation + (4 - continuation) * good * (2 - hits)
                rhs -= continuation * (hits - good)
                assert payoff >= rhs


def project(polynomial):
    """Filter powers divisible by 3, then substitute X+X²+X³ for X³."""
    answer = 0
    for power in indices(polynomial):
        if power % 3:
            continue
        term = 1
        for bit in indices(power // 3):
            shift = 1 << bit
            term = (term << shift) ^ (term << (2 * shift)) ^ (term << (3 * shift))
        answer ^= term
    return answer


def section_checks():
    checks = 0
    sizes = []
    for m in (5, 7, 9, 11, 13):
        n = 5 * ((1 << m) + 1)
        power = project(1 << n)
        assert power.bit_count() == 55 * 3 ** ((m - 5) // 2)
        sizes.append(power.bit_count())
        for e in range(1, 4):
            p = 3**e
            s = m - 2 * p.bit_length()
            if s < 3:
                break
            if e > 1:
                power = project(power)
            assert power.bit_length() == n + 1
            alpha = 5 * pow(p, -1, 1 << s) % (1 << s)
            need = 3 if e % 2 else 1
            for residue in range(3):
                eligible = [i for i in indices(power) if i % 3 == residue]
                pivots = {}
                for j in range(1, 1 << s, 2):
                    if j & alpha == j and j & need == need:
                        row = sum(1 << i for i in eligible if i & j == j)
                        insert_row(pivots, row)
                assert len(pivots) == 1 << (alpha.bit_count() - need.bit_count())
                checks += 1
    assert checks == 21
    print("Initial supports, derivative ranks checked", sizes, checks)
    exponents = []
    for e in range(1, DEPTH + 1):
        p = 3**e
        s = M - 2 * p.bit_length()
        if e == 1:
            assert s % 2 == 1
            exponents.append((s + 1) // 2 - 1)
            continue
        period = 2 * 3 ** (e - 1)
        block, rem = divmod((p - 5) * ((1 << period) - 1), p)
        assert rem == 0 and block % 2 == 0 and block.bit_count() == period // 2
        copies, tail = divmod(s, period)
        exponents.append(
            copies * (period // 2) + (block % (1 << tail)).bit_count() - e % 2
        )
    assert min(exponents) == 166_095_737
    print("Lower log2 supports for each residue", exponents)


if __name__ == "__main__":
    start = process_time()
    check_wheel()
    check_blockers()
    check_table()
    section_checks()
    print("Independent checks CPU", process_time() - start)

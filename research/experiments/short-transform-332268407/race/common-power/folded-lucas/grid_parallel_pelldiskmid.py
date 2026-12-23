"""Trial-screen a single positive branch serving two adjacent Proth multipliers."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import ceil
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldisk import M, T, prime_segments
from grid_parallel_pelldiskodds import LOW, SQUARE_PART, large_square_tail
from grid_strip_holdout import small_primes
from sieve import prime_stats
from suffix import schedule

WIDTH = 1 << 27
COUNT = 2 * (WIDTH - 1)
ZERO_BOUND = 1 << 16
PAGESIZE = 1 << 19


def forward(primes, q):
    """Compute every residue by positive powering to check the inverse-power roots."""
    value = np.ones_like(primes)
    for bit in bin(q)[2:]:
        value = value * value % primes
        if bit == "1":
            value = (2 * value) % primes
    return value


def digest(flags):
    h = sha256()
    for base in range(0, len(flags), PAGESIZE):
        h.update(np.packbits(flags[base : base + PAGESIZE], bitorder="little"))
    return h.hexdigest()


def trial(q, count, limit):
    """Screen N_j=1+(2j+3)2^q. All labels must exceed the trial primes."""
    assert (
        q >= 4
        and limit.bit_length() < q
        and limit < 1 << 30
        and 2 * count + 3 < 1 << 31
    )
    flags = bytearray([1]) * count
    number = 1
    total = 2
    for primes in prime_segments(2, limit):
        roots = np.fromiter(
            ((-3 * ((p + 1) // 2) - pow(2, -q - 1, p)) % p for p in primes.tolist()),
            np.int64,
            len(primes),
        )
        assert not np.any((1 + forward(primes, q) * (2 * roots + 3)) % primes)
        number += len(primes)
        total += int(primes.sum())
        for p, j in zip(primes.tolist(), roots.tolist(), strict=True):
            if j < count:
                flags[j::p] = bytes((count - 1 - j) // p + 1)
    assert (number, total) == prime_stats(limit)
    return np.frombuffer(flags, np.uint8)


def apply_partner_test(flags, q, limit):
    """Require a certified zero parity at the other label of the pair."""
    assert len(flags) % 2 == 0 and q >= 3
    # Check one interval at a time so no second full-size array is needed.
    lifts = []
    for p in small_primes(limit):
        if p == 2 or p % 8 == 1:
            continue
        square = p * p
        j = (-3 * ((square + 1) // 2) - pow(2, -q - 1, square)) % square
        assert (1 + (2 * j + 3) * pow(2, q, square)) % square == 0
        lifts.append((p, j))
    for base in range(0, len(flags), 1 << 23):
        page = flags[base : base + (1 << 23)]
        zeros = bytearray(len(page))
        for p, j in lifts:
            root = (j - base) % (p * p)
            first = root % p
            if first >= len(zeros):
                continue
            keep = zeros[root :: p * p]
            zeros[first::p] = bytes([1]) * ((len(zeros) - 1 - first) // p + 1)
            zeros[root :: p * p] = keep
        partners = np.frombuffer(zeros, np.uint8).reshape(-1, 2)[:, ::-1]
        page.reshape(-1, 2)[:] &= partners


def remove_powers(flags, q):
    """Set aside k where 2^q k is a perfect power, including odd-power splits."""
    top = 2 * len(flags) + 1
    for p in small_primes(top.bit_length()):
        if q % p:
            continue
        for u in range(3, 1 + int(fmpz(top).root(p)), 2):
            flags[(u**p - 3) // 2] = 0


def bases(js, q):
    """First odd prime base with negative Jacobi symbol on this short list."""
    result = np.zeros(len(js), np.uint16)
    left = np.arange(len(js))
    for p in small_primes(317):
        if p == 2:
            continue
        # Every N is one mod four, so (p/N)=(N/p).
        residues = np.zeros(p, dtype=bool)
        residues[np.arange(p) ** 2 % p] = True
        values = (1 + pow(2, q, p) * (2 * js[left] + 3)) % p
        keep = residues[values]
        result[left[~keep]] = p
        left = left[keep]
        if not len(left):
            break
    assert not len(left)
    return result


@cache
def square_rate():
    return large_square_tail() / SQUARE_PART


def selection_bounds(count, second):
    """One proof attempt after exact decoding, with two different tie rules."""
    mean = LOW * count
    allowance = square_rate() * count
    r = ceil(second * mean)
    positive = mean * (2 * r - second * mean) / (r * (r + 1))
    first = positive - allowance
    uniform = positive - allowance / (r + 1)
    return first, uniform


def check_selection_model(count, second):
    """Exhibit equality for uniform selection in the relaxed count model."""
    mean = LOW * count
    allowance = square_rate() * count
    r = ceil(second * mean)
    at_r = mean * (r - second * mean) / r
    above = mean * (second * mean - r + 1) / (r + 1)
    # X counts primes, F counts composite marks. Put F=1 only on part of X=r.
    weights = {
        (0, 0): 1 - at_r - above,
        (r, 0): at_r - allowance,
        (r, 1): allowance,
        (r + 1, 0): above,
    }
    assert min(weights.values()) >= 0 and sum(weights.values()) == 1
    assert sum(x * p for (x, f), p in weights.items()) == mean
    assert sum(x * (x - 1) * p for (x, f), p in weights.items()) == second * mean**2
    assert sum(f * p for (x, f), p in weights.items()) == allowance
    success = sum(p * x / (x + f) for (x, f), p in weights.items() if x + f)
    assert success == selection_bounds(count, second)[1]


def prize():
    assert M == 332_192_808 and M % 2 == 0 and T == 71_582_789
    assert M * arb(2).log() > 99_999_999 * arb(10).log()
    assert (M + 29) * arb(2).log() < 100_000_009 * arb(10).log()
    flags = trial(M, COUNT, T)
    population = int(flags.sum())
    trial_hash = digest(flags)
    print("Trial survivors and hash", population, trial_hash)
    assert (
        population == 16_666_339
        and trial_hash
        == "9e16c9b7e2d960fec2552a518035a7bee746ad759ff729afad937ffd963d4188"
    )
    pairs = np.count_nonzero(flags[::2] & flags[1::2])
    print("Both sides survive", pairs)
    assert pairs == 342_073
    apply_partner_test(flags, M, ZERO_BOUND)
    certified = int(flags.sum())
    print("Trial with opposite parity certified zero", certified)
    assert certified == 14_347_126
    assert not np.any(flags[::2] & flags[1::2])
    remove_powers(flags, M)
    clean = int(flags.sum())
    clean_hash = digest(flags)
    print(
        "Clean both signs, minus, plus, digest",
        clean,
        int(flags[::2].sum()),
        int(flags[1::2].sum()),
        clean_hash,
    )
    assert (
        clean == 14_346_140
        and clean_hash
        == "077882e6ba8e8c6c56356002fbb2a56988283e5f845e4f588c59d037035cde07"
    )
    stats = np.zeros(318, dtype=np.int64)
    for start in range(0, COUNT, PAGESIZE):
        js = start + np.flatnonzero(flags[start : start + PAGESIZE])
        proof = bases(js, M)
        stats += np.bincount(proof, minlength=len(stats))
    print("Witness bases", [(int(p), int(stats[p])) for p in np.flatnonzero(stats)])
    assert int(stats.sum()) == clean and np.flatnonzero(stats)[-1] == 107
    for n in (1 << 26, WIDTH):
        count = int(flags[: 2 * (n - 1)].sum())
        print(
            "Width, clean count, mean floor, square allowance",
            n,
            count,
            float(LOW * count),
            float(square_rate() * count),
        )
        for tolerance in (15, 25, 30, 35, 40):
            second = Fraction(100 + tolerance, 100)
            check_selection_model(count, second)
            first, uniform = selection_bounds(count, second)
            print(
                "Tolerance %, first, uniform", tolerance, float(first), float(uniform)
            )
    mean = LOW * clean
    second = (6 * mean - 6 - 3 * square_rate() * clean) / mean**2
    assert 2 < second * mean < 3
    assert selection_bounds(clean, second)[1] == Fraction(1, 2)
    print("Uniform selection 50% threshold for the second moment", float(second))
    order, rounds = schedule(M, 29)
    total = M + 29 - 2 + order - 1
    print(
        "Verifier order and rounds, updates and one-year ms/update",
        order,
        rounds,
        total,
        365 * 86400 * 1000 / total,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    prize()
    print("CPU seconds", process_time() - start)

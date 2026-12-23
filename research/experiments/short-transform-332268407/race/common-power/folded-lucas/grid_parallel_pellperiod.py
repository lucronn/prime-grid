"""Minimum single odd multiplier for the screened sparse grid's 50% reference target."""

from hashlib import sha256
from math import isqrt, prod
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx

from grid_parallel_pellbinary import (
    SIZE,
    SPARSE_DIGEST,
    S,
    sieve_primes,
    sparse_residues,
    survivor_mask,
)
from grid_strip_holdout import small_primes

MAXIMUM = 6 * SIZE - 1
CUT = isqrt(MAXIMUM)
CHUNK = 1 << 21
WANT = 4_972_308
BOUNDARY = 15_007_823


def prime_powers():
    """Record the required increment for each power of every small prime."""
    result = {}
    for p in small_primes(CUT):
        if p < 5:
            continue
        q = p
        while q <= MAXIMUM:
            result[q] = p
            q *= p
    return result


def classes(live, powers):
    """Assign each large prime-power requirement to its unique group."""
    marked = np.zeros(int(live.sum()), np.uint32)
    small = np.zeros(SIZE, dtype=bool)
    offset = 0
    for lo in range(0, SIZE, CHUNK):
        hi = min(lo + CHUNK, SIZE)
        values = 6 * np.arange(lo, hi, dtype=np.uint32) + 5
        tag = np.zeros(hi - lo, dtype=np.uint32)
        for q, p in powers.items():
            first = (-5 * pow(6, -1, q) - lo) % q
            values[first::q] //= p
            if q > CUT:
                tag[first::q] = q
        # Any leftover value is one or a prime above CUT.
        assert ((values == 1) | ((values > CUT) & (tag == 0))).all()
        useful = live[lo:hi]
        tag[values > 1] = values[values > 1]
        small[lo:hi] = useful & (tag == 0)
        amount = int(useful.sum())
        marked[offset : offset + amount] = tag[useful]
        offset += amount
    assert offset == len(marked)
    unique, counts = np.unique(marked, return_counts=True)
    assert unique[0] == 0 and counts[0] == small.sum()
    return small, unique[1:], counts[1:]


def balanced_product(bases):
    values = [gmp.mpz(prod(bases[i : i + 256])) for i in range(0, len(bases), 256)]
    while len(values) > 1:
        if len(values) % 2:
            values.append(gmp.mpz(1))
        values = [x * y for x, y in zip(values[::2], values[1::2], strict=True)]
    return values[0]


def model_checks(counts, bases, take):
    rho = arb("1.3940150224269674e-7")
    goal = -arb(2).log() / (-rho).log1p()
    assert WANT - arb("0.638") < goal < WANT
    print("Reference threshold, chance at target", goal, 1 - (1 - rho) ** WANT)
    # Round each omitted group upward to keep the aggregate upper bound rigorous.
    unit = 1 << 40
    p = bases[~take].astype(np.int64)
    assert counts[~take].max() <= 2 and len(p) < 2**22
    numerator = int(((counts[~take] * unit + p - 1) // p).sum())
    assert numerator * 1000 < 91 * unit
    print("Upper bound on short returns from unselected groups", numerator, unit, numerator / unit)
    # Endpoint checks for the concavity argument in the note.
    b = BOUNDARY
    for size, hi in ((1, 3800), (2, b - 1000), (3, MAXIMUM)):
        for endpoint in (5, hi):
            prime = arb(endpoint)
            assert 1 - 4 / prime - 2 * prime.log() / (size * arb(b).log()) > 0
    assert 3800**3 > MAXIMUM and isqrt(b) == 3873
    assert arb(74) / 3800 + arb(2000) / (b - 1000) < arb("0.021")
    assert 5**13 > MAXIMUM and 24 * arb(CUT).log() / (arb(b).log() * 290) < arb("0.06")


def run():
    live = survivor_mask(sieve_primes(), sparse_residues, SPARSE_DIGEST)
    powers = prime_powers()
    small, rare, counts = classes(live, powers)
    coreset = int(small.sum())
    core = [q for q in powers if q <= CUT]
    minimum = min((int(small[-5 * pow(6, -1, q) % q :: q].sum()), q) for q in core)
    assert (coreset, len(core), minimum) == (1_846_171, 2312, (290, 19759))
    assert coreset + counts.sum() == live.sum() == 6_661_680
    print("Cut, core labels, increments, minimum incidence", CUT, coreset, len(core), minimum)
    del small, live
    bases = rare.copy()
    for q, p in powers.items():
        if q <= CUT:
            continue
        i = int(np.searchsorted(rare, q))
        if i < len(rare) and rare[i] == q:
            bases[i] = p

    # p^2 <= BOUNDARY^count. All p meet the inequality at count >= 3.
    assert MAXIMUM**2 < BOUNDARY**3
    take = (
        (counts >= 3)
        | ((counts == 2) & (bases <= BOUNDARY))
        | ((counts == 1) & (bases <= isqrt(BOUNDARY)))
    )
    assert len(rare) == 2_023_694 and take.sum() == 367_152
    assert coreset + int(counts[take].sum()) == WANT
    by_count = tuple(int((take & group).sum()) for group in (counts == 1, counts == 2, counts >= 3))
    assert by_count == (125, 143791, 223236)
    print(
        "Large groups, selected by size, selected labels",
        len(rare),
        by_count,
        int(counts[take].sum()),
    )
    # A higher power requires every lower power, even if nobody asks for it alone.
    proper = take & (rare != bases)
    selected_powers = set(rare[proper].tolist())
    assert len(selected_powers) == 478
    for q in selected_powers:
        assert q // powers[q] <= CUT or q // powers[q] in selected_powers
    model_checks(counts, bases, take)
    v = balanced_product([powers[q] for q in core] + bases[take].tolist())
    assert v.bit_length() == 7_780_926
    digest = sha256(v.to_bytes((v.bit_length() + 7) // 8, "little")).hexdigest()
    assert digest == "cbb20f9ae267987f97dae747443314d4b99405803843f9061f7a2cdf88ad661b"
    print("Multiplier bit length and SHA-256", v.bit_length(), digest)
    value = arb(int(v >> (v.bit_length() - 160)), 1)
    log_v = arb(v.bit_length() - 160) + value.log() / arb(2).log()
    log_power = log_v + 3 * S - 65 + arb(0, arb(2) ** -120)
    exponent_bits = 1 + int(log_power.floor().unique_fmpz())
    assert exponent_bits == 339_973_735
    print("log2 multiplier, exponent bits", log_v, exponent_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    run()
    print("CPU seconds", process_time() - start)

"""Independently check every prime, 13-row score and first divisor in the C++ stream."""
from argparse import ArgumentParser
from hashlib import sha256
from time import process_time

import gmpy2
import numpy as np

from prime_thirteen_directions import STEP
from prime_thirteen_exponents import segment
from structure import primes_through


MILLION = 1_000_000
RANGES = ((500_000, 84 * MILLION), (333 * MILLION, 450 * MILLION))
RECORD = np.dtype([("p", "<u4"), ("single", "u1"), ("double", "u1"), ("k", "u1")])
DIGEST = "d11f1bcd1ca5ac1a8cb83276ebd5c28cda739098cad5fb7ae4d556112fc5d82a"


def records(path):
    rows = np.memmap(path, mode="r", dtype=RECORD)
    assert sha256(rows).hexdigest() == DIGEST
    return rows


def eligibility(offset=0):
    # Each column represents one k. A zero rules out 2kx+1 as a divisor.
    bits = np.left_shift(np.uint32(1), np.arange(32, dtype=np.uint32))
    k = np.arange(1, 33) + offset
    tables = []
    for modulus in [4, *primes_through(149)[1:]]:
        products = np.arange(modulus)[:, None] * k
        if modulus == 4:
            allowed = np.isin(products % 4, (0, 3))
        else:
            allowed = (2 * products + 1) % modulus != 0
        tables.append(allowed.astype(np.uint32) @ bits)
    return offset, tables


def first_hits(x, sieve):
    offset, tables = sieve
    remaining = np.full(len(x), 0xffffffff, dtype=np.uint32)
    for table in tables:
        remaining &= table[x % len(table)]
    hits = np.zeros(len(x), dtype=np.uint8)
    for k in range(1, 33):
        active = np.flatnonzero((remaining & (1 << (k - 1))) != 0)
        passed = [gmpy2.powmod(2, p, 2 * (k + offset) * p + 1) == 1 for p in x[active].tolist()]
        found = active[np.asarray(passed, dtype=bool)]
        hits[found] = k + offset
        remaining[found] = 0
    return hits


def replay(rows):
    sieve = eligibility()
    pos = 0
    for begin, end in RANGES:
        score_time = screen_time = 0
        count = 0
        for m in range(begin // MILLION, end // MILLION):
            start = process_time()
            low, high = max(begin, m * MILLION), (m + 1) * MILLION
            pad = 12 * STEP
            flags = segment(low - pad, high + pad)
            offset = np.flatnonzero(flags[pad:-pad]) + pad
            x = (offset + (low - pad)).astype(np.uint32)
            chunk = rows[pos:pos + len(x)]
            assert np.array_equal(chunk["p"], x)
            for key, step in (("single", STEP), ("double", 2 * STEP)):
                scores = sum(flags[offset + j * step] for j in range(-6, 7) if j)
                assert np.array_equal(chunk[key], scores)
            score_time += process_time() - start
            start = process_time()
            assert np.array_equal(chunk["k"], first_hits(x, sieve))
            screen_time += process_time() - start
            pos += len(x)
            count += len(x)
        print("Begin, checked, sieve and score CPU, screen CPU", begin, count, score_time, screen_time)
    assert pos == len(rows)
    print("Checked all", pos, DIGEST)


def extended_hits(rows, path):
    data = np.fromfile(path, dtype=np.uint8)
    assert len(data) == len(rows) and data.max() <= 128
    assert sha256(data).hexdigest() == "7741505084f6978f1c616bbcd5993f92cd721dd5484704182794dce2b7be4a43"
    assert np.array_equal(np.where(data <= 32, data, 0), rows["k"])
    return data


def extend(rows, path):
    prize = rows[rows["p"].searchsorted(333 * MILLION):]
    expected = extended_hits(prize, path)
    sieves = [eligibility(offset) for offset in (32, 64, 96)]
    for begin in range(0, len(prize), 100_000):
        chunk = prize[begin:begin + 100_000]
        hits = chunk["k"].copy()
        for sieve in sieves:
            active = hits == 0
            hits[active] = first_hits(chunk["p"][active], sieve)
        assert np.array_equal(hits, expected[begin:begin + len(chunk)])
    print("Checked through 128, passes and digest", np.count_nonzero(expected == 0),
          sha256(expected).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream")
    parser.add_argument("--extension")
    args = parser.parse_args()
    data = records(args.stream)
    if args.extension:
        extend(data, args.extension)
    else:
        replay(data)

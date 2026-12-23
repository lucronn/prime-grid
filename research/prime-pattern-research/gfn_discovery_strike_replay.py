"""Independently replay the two sign samples by quadratic reciprocity."""

from fractions import Fraction
from hashlib import sha256
from math import prod
from random import Random
from time import process_time
from typing import NamedTuple

from flint import fmpz
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, select


STEP = 1 << 22
BOUNDARIES = (124_768_504_415, 322_930_246_719, 1 << 39)
SEEDS = (202612228401, 202612228402)
PRIMES = (3, 5, 7, 11, 13, 17, 19)


class Census(NamedTuple):
    wheel_mass: int
    thinned: int
    certified: int
    minimum: int
    maximum: int
    total: int
    deficit: int
    gate_hash: str
    record_hash: str


EXPECTED = (
    Census(284_293_433_722_681_178, 313_720, 32_726, 15_913, 16_747, 2_144_733_116, 9_492_238,
           "27e78325e043dac2d7c213e9362d46c8f986826c34f9dcfc7d07d0a3726216e1",
           "c1212b3789126a96949df3d03e20320af6c101aafc2fc80ebadf28e98d74f3ad"),
    Census(325_416_089_891_070_791, 397_380, 40_576, 19_797, 20_780, 2_659_215_079, 10_531_210,
           "1c4bb86f24c031f9716e0aa7a86a95326cc9a670e70c8bc2b55599a156aa9ae8",
           "7d834bbfdf8d993b02d22047fd0b6fe963c279f594bad84917cd4ef35a7be940"),
)


def wheel():
    period = prod(PRIMES)
    allowed = bytearray([1])*period
    for p in PRIMES:
        first = next(i for i in range(p) if (i*STEP+1) % p == 0)
        allowed[first::p] = bytes(period//p)
    assert sum(allowed) == prod(p-1 for p in PRIMES)
    return allowed


def wheel_size(allowed, start, stop):
    def prefix(k):
        periods, tail = divmod(k, len(allowed))
        return periods*prod(p-1 for p in PRIMES) + allowed.count(1, 0, tail)

    return prefix(stop) - prefix(start)


def draw(rng, limit):
    bits = limit.bit_length()
    while (x := rng.getrandbits(bits)) >= limit:
        pass
    return x


def proposals(allowed, start, stop, seed):
    rng = Random(seed)
    kept = []
    thinned = 0
    for _ in range(1 << 19):
        while True:
            k = start + draw(rng, stop-start)
            if allowed[k % len(allowed)]:
                break
        if draw(rng, k) < start:
            thinned += 1
            if fmpz(STEP*k+1).is_prime():
                kept.append(k)
    # These particular draws were distinct. Never drop repeats from the estimator.
    assert len(kept) == len(set(kept))
    return thinned, np.asarray(kept, dtype="<u8")


def positions(owners, seed):
    rng = Random(seed+100)
    result = []
    while len(result) < 1 << 17:
        pos = draw(rng, SIZE*SIZE)
        if owners[pos]:
            result.append(pos)
    return np.asarray(result, dtype="<u4")


def odd_factors(x):
    """The sign of 2 is positive. Repeated odd prime factors cancel in pairs."""
    while x % 2 == 0:
        x //= 2
    p = 3
    while p*p <= x:
        if x % p:
            p += 2
        else:
            yield p
            x //= p
    if x > 1:
        yield x


def negative(q_indices, p):
    """Compute (p/q)=(q/p) by Euler's criterion in the small field."""
    assert 2 < p < 1 << 31 and fmpz(p).is_prime()
    residue = (q_indices % p * STEP + 1) % p
    # The largest intermediate product is below 2^62.
    value = np.ones_like(residue)
    for digit in bin((p-1)//2)[2:]:
        value = value*value % p
        if digit == "1":
            value = value*residue % p
    assert np.all((value == 1) | (value == p-1))
    return np.packbits(value == p-1)


def factor_table(rows, columns):
    """Recover the factors from the numeric key, without using the pair/triple IDs."""
    atoms = list(VARIABLE)
    row_ids = []
    for row in rows:
        factors = [x for x in VARIABLE if row.key % x == 0]
        d = row.key//prod(factors)
        assert len(factors) == 2 and d*prod(factors) == row.key and 458 <= d <= 638
        if d not in atoms:
            atoms.append(d)
        row_ids.append([atoms.index(x) for x in factors+[d]])
    column_ids = []
    for key, _ in columns:
        factors = [x for x in VARIABLE if key % x == 0]
        assert len(factors) == 3 and prod(factors) == key
        column_ids.append([atoms.index(x) for x in factors])
    assert len(atoms) == 119
    return atoms, np.array(row_ids), np.array(column_ids)


def counts(indices, cells, rows, columns, table):
    atoms, row_ids, column_ids = table
    parity = np.packbits(indices & 1)
    signs = np.zeros((len(atoms), len(parity)), dtype=np.uint8)
    cache = {}
    for i, x in enumerate(atoms):
        factors = (x,) if x in VARIABLE else odd_factors(x)
        for p in factors:
            if p not in cache:
                cache[p] = negative(indices, p)
            signs[i] ^= cache[p]

    hit_counts = np.empty(len(cells), dtype="<u4")
    for offset in range(0, len(cells), 512):
        block = cells[offset:offset+512]
        r, c = divmod(block, SIZE)
        factors = np.column_stack((row_ids[r], column_ids[c]))
        mismatch = np.broadcast_to(parity, (len(block), len(parity))).copy()
        for ids in factors.T:
            mismatch ^= signs[ids]
        # Unused low bits of the last byte are zero in every XOR input.
        hit_counts[offset:offset+len(block)] = len(indices)-np.bitwise_count(mismatch).sum(axis=1)

        # Check one complete product and one modulus per block in the large field.
        j = offset % len(indices)
        q = STEP*int(indices[j])+1
        base = rows[r[0]].key*columns[c[0]][0]
        compatible = pow(base, (q-1)//2, q) == (q-1 if int(indices[j]) % 2 else 1)
        assert compatible == (np.unpackbits(mismatch[0])[j] == 0)
    return hit_counts


def replay():
    allowed = wheel()
    columns = axis()
    rows = select(columns)
    table = factor_table(rows, columns)
    packed = b"".join(row.unique.to_bytes((SIZE+7)//8, "little") for row in rows)
    masks = np.frombuffer(packed, dtype=np.uint8).reshape(SIZE, -1)
    owners = np.unpackbits(masks, axis=1, count=SIZE, bitorder="little").ravel()
    assert owners.sum() == 5_801_814
    for i, seed in enumerate(SEEDS):
        begin = process_time()
        start, stop = (x*STEP for x in BOUNDARIES[i:i+2])
        mass = wheel_size(allowed, start, stop)
        thinned, indices = proposals(allowed, start, stop, seed)
        cells = positions(owners, seed)
        hits = counts(indices, cells, rows, columns, table)
        records = np.column_stack((cells, hits)).astype("<u4", copy=False)
        deficit = int(np.maximum(len(indices) - 2*hits.astype(np.int64), 0).sum())
        actual = Census(mass, thinned, len(indices), int(hits.min()), int(hits.max()),
                        int(hits.sum()), deficit, sha256(indices).hexdigest(),
                        sha256(records).hexdigest())
        print(seed, actual)
        assert actual == EXPECTED[i]
        print("Mean deficit", Fraction(deficit, len(indices)*len(cells)))
        print("CPU seconds", process_time()-begin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the geometry and sign checks")
    replay()

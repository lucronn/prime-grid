"""Direct coarse-cell reads on the first 32,767 integers above the viewer."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

import grid_record_normscan as archive
from grid_record_normscan import LAST, MASK, MASK_SHA, RESIDUES, remaining_labels as previous
from grid_record_pellstrip import generator, mul
from grid_strip_holdout import small_primes
from grid_translate_family import B, E, J, R


STOP = 1 << 29
SCALE = 1 << B
DROP = (R-4*B-24)//4
RECORDS = Path(__file__).with_suffix(".tsv")


def screened_mask():
    bits = np.fromfile(MASK, dtype=np.uint8)
    assert sha256(bits).hexdigest() == MASK_SHA
    return bits.reshape(4, -1)


def retained(rows, j):
    if abs(j) > J or j % 12 not in RESIDUES:
        return False
    i = (j+J)//12
    return bool(rows[RESIDUES.index(j % 12), i//8] & (1 << (i % 8)))


def sign(low, high):
    """Sign of low + 2^R high."""
    assert abs(low).bit_length() < R and (low or high)
    return 1 if (high or low) > 0 else -1


def orient(p, q, j, d):
    """Reduce x+y sqrt(2) in the real cone, then choose its signed x."""
    while True:
        x, y = p*j+2*q*SCALE, q*j+p*SCALE
        if sign(q-p, y-x) > 0 and sign(q+p, y+x) > 0:
            break
        p, q = mul((p, q), (3, -2*sign(p, x)))
    if (p-q-d) % 4:
        p = -p
    assert (p-q-d) % 4 == 0
    return p, q


def query(p, q, d):
    """Evaluate a rational cell (p/d,q/d) modulo 2^(R-DROP) symbolically."""
    assert d > 2*J and p*p-2*q*q == d*d and gcd(q, d) == 1
    assert max(abs(p), abs(q), d) < 2**64
    assert 2*(R-DROP)-1 > R+B+132
    sigma = 1 if p > 0 else -1
    j = (-pow(2, -R, d)-sigma*p*SCALE*pow(q, -1, d)+J) % d-J
    if j > J:
        return None
    x, y = p*j+2*sigma*q*SCALE, q*j+sigma*p*SCALE
    value = pow(2, R, d)
    assert (p+x*value) % d == (q+y*value) % d == 0
    assert p*x-2*q*y == d*d*j
    assert x*x-2*y*y == d*d*(j*j-2*SCALE*SCALE)
    if (p-q-d) % 4 or sign(q-p, y-x) < 0 or sign(q+p, y+x) < 0:
        return None
    return j


def prime_interval():
    flags = bytearray([1])*(STOP-LAST)
    for p in small_primes(isqrt(STOP)):
        start = -LAST % p
        flags[start::p] = bytes(len(range(start, len(flags), p)))
    return [LAST+i for i, flag in enumerate(flags) if flag and i]


def scan(rows):
    primes = prime_interval()
    split = [d for d in primes if d % 8 in (1, 7)]
    assert (len(primes), len(split)) == (1652, 812)
    records = []
    for d in split:
        unit = generator(d)
        p, q0 = mul(unit, unit)
        for q in (q0, -q0):
            j = (-pow(2, -R, d)-p*SCALE*pow(q, -1, d)+J) % d-J
            if not retained(rows, j):
                continue
            a, b = orient(p, q, j, d)
            assert query(a, b, d) == j
            modulus = d*d
            residue = (pow(2, E, modulus)-(1+pow(2, R, modulus)*j)**2) % modulus
            assert residue and residue % d == 0
            records.append((d, j, residue//d, a, b))
    return sorted(records)


def verify(rows, records):
    """Recompute all roots by ordinary modular arithmetic and all hits by Horner evaluation."""
    expected = set()
    for d in range(LAST+2, STOP, 2):
        if d % 8 not in (1, 7) or not fmpz(d).is_prime():
            continue
        root = int(fmpz(2).sqrtmod(d))
        for t in (root, -root):
            j = (SCALE*t-pow(pow(2, R, d), -1, d)+J) % d-J
            if retained(rows, j):
                expected.add((d, j))
    assert {(d, j) for d, j, *_ in records} == expected
    assert len(expected) == len(records) == len({j for _, j in expected})
    for d, j, witness, p, q in records:
        assert all(d % m for m in range(2, isqrt(d)+1))
        w = pow(2, R, d*d)
        assert (((2*SCALE*SCALE-j*j)*w-2*j)*w-1) % (d*d) == d*witness
        assert witness % d and query(p, q, d) == j


def check_parity(records):
    """Replay the separate mask of composites awaiting a divisor-pair parity."""
    with TemporaryDirectory() as folder:
        flags = archive.recover(folder)
    hits = np.fromfile(archive.RECORDS, dtype="<i4").reshape(-1, 2)
    assert sha256(hits).hexdigest() == archive.RECORD_SHA
    for chunk in np.array_split(hits, 16):
        flags[archive.indices(chunk[:, 0])] = 2
    assert archive.digests(flags) == (MASK_SHA, archive.UNRESOLVED_SHA)
    rows = np.stack([np.packbits(row == 1, bitorder="little") for row in flags])
    pending = scan(rows)
    verify(rows, pending)
    assert [(d, j, w) for d, j, w, *_ in pending] == [
        (536839087, 129168039, 129959792),
        (536851729, -113710941, 272284580),
        (536866151, 161392515, 481813204),
    ]
    for (_, j, *_), small in zip(pending, (7, 7, 41), strict=True):
        assert archive.valuation(small, j) == 2
    for d, j, *_ in records + pending:
        assert archive.valuation(d, j) == 1
        flags[archive.indices(j)] = 2
    assert archive.digests(flags) == (
        "396a1c0c264e417db78f2d8f9c45de9c8a32462e6d7d86196d43162af258f8e0",
        "3f7a71b6963b47d098d2b0e3f86a1a1c528396d9c223bc263f0c846bf21046fa",
    )
    totals = archive.totals(flags).sum(axis=0)
    assert totals[:2].tolist() == [13_075_745, 913_535]
    print("Possible primes, composites with unresolved parity, total unresolved",
          *totals[:2], sum(totals[:2]))
    return flags


def remaining_labels():
    """Apply the verified extension to the original four ordered index arrays."""
    records = scan(screened_mask())
    for residue, labels in previous():
        excluded = [j for _, j, *_ in records if j % 12 == residue]
        indices = np.searchsorted(labels, excluded)
        assert np.array_equal(labels[indices], excluded)
        yield residue, np.delete(labels, indices)


def main():
    rows = screened_mask()
    started = process_time()
    records = scan(rows)
    elapsed = process_time()-started
    verify(rows, records)
    counts = Counter(d for d, *_ in records)
    assert len(records) == 42 and len(counts) == 41 and counts.most_common(1) == [(536862679, 2)]
    if "--check-parity" in argv:
        check_parity(records)
    output = "prime\tj\tresidue_over_prime\tp\tq\n"
    output += "".join("\t".join(map(str, row))+"\n" for row in records)
    if RECORDS.exists():
        assert RECORDS.read_text() == output
    else:
        RECORDS.write_text(output)
    print("Records, CPU ms excluding verification, SHA-256", len(records),
          round(elapsed*1000, 3), sha256(output.encode()).hexdigest())
    print("Shared prime", [row for row in records if row[0] == 536862679])
    print("Removed by residue", sorted(Counter(row[1] % 12 for row in records).items()))
    counts = [(residue, len(labels)) for residue, labels in remaining_labels()]
    assert sum(n for _, n in counts) == 13_075_787-len(records)
    print("Remaining by residue", counts, sum(n for _, n in counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    main()

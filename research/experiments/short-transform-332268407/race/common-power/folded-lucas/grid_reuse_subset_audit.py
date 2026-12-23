"""Audit the subset sieve by joining residue-indexed bit masks."""

from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np


def read_factors():
    selected = []
    with Path(__file__).with_name("grid_radial_seed.cert").open("rb") as stream:
        for record in iter(lambda: stream.read(99), b""):
            assert len(record) == 99
            p = int.from_bytes(record[13:35], "big")
            if p % 15015 == 1:
                assert p.bit_length() == 176 and fmpz(p).is_prime()
                selected.append(p)
                if len(selected) == 25:
                    break
    assert len(set(selected)) == 25 and prod(selected).bit_length() == 4390
    return selected


def products(values, q, first):
    rows = [first]
    for value in values:
        c = value % q
        rows.extend([x*c % q for x in rows])
    return rows


def audit(factors):
    low = 12
    cols = 1 << low
    count = 1 << (len(factors)-low)
    live = [(1 << cols)-1]*count
    live[0] -= 1  # The empty subset is outside the grid.
    powers = [1 << x for x in range(cols)]
    root = prod(factors)
    for q in range(3, 16382, 2):
        if any(q % d == 0 for d in range(3, isqrt(q)+1, 2)):
            continue
        base = -pow(2, 332179680, q)*pow(root, 3, q) % q
        left = products(factors[:low], q, base)
        right = products([pow(f, -1, q) for f in factors[low:]], q, 1)
        # 1 + A*v_left*v_right vanishes iff -A*v_left = 1/v_right.
        forbidden = [0]*q
        for residue, bit in zip(left, powers, strict=True):
            forbidden[residue] |= bit
        for j, residue in enumerate(right):
            if forbidden[residue]:
                live[j] &= ~forbidden[residue]
        if q in (401, 1021, 4093, 16381):
            print(q, sum(x.bit_count() for x in live))

    digest = sha256()
    for begin in range(0, count, 256):
        part = b"".join(x.to_bytes(cols//8, "little") for x in live[begin:begin+256])
        digest.update(np.unpackbits(np.frombuffer(part, dtype=np.uint8), bitorder="little"))
    print(digest.hexdigest())
    assert sum(x.bit_count() for x in live) == 9932675
    assert digest.hexdigest() == "e403dd93a5b3c2916b0e1136d3e031078f58c9623115394ade5dfd26d27acb26"


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    audit(read_factors())
    print("CPU seconds", process_time()-start)

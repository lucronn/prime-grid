"""Check each rational identity and re-evaluate the prize tables by literal progressions."""

from hashlib import sha256
from time import process_time

import numpy as np

from proth_cm58wrapbatch_check import block_mask
from proth_cm58wraprows import FIRST, U, ONE, X, components, ctx


def verify_identity(r, pieces):
    """Compare rational functions from a sufficiently long formal prefix."""
    length = sum(period for _, period, _ in pieces)
    parts = [*range(2, r+1), r, r+3]
    periods = [period for _, period, _ in pieces]
    for d in range(1, r+4, 2):
        needed = sum(j & -j for j in parts if j % d == 0)
        assert needed <= sum(j & -j for j in periods if j % d == 0)
    stream = 0
    for _, width, bits in pieces:
        assert bits.bit_length() <= width
        while width < length:
            bits |= bits << width
            width *= 2
        stream ^= bits
    for part in parts:
        stream ^= stream << part
    assert stream % (1 << length) == 1


def evaluate_piece(r, d, period, bits):
    """Visit one representative sequence at each distinct square residue."""
    scale = 58*pow(4, U, 8*period)
    residues = (1+scale*(FIRST+6*np.arange(d))**2) % (8*period)
    distinct, lookup = np.unique(residues, return_inverse=True)
    lower = r//4+1
    n = distinct+8*period
    h = (n-1)//4
    if min(h) < lower:
        h += ((lower-min(h)+2*period-1)//(2*period))*2*period
        n = 4*h+1
    lengths = (h-lower) % (2*period)
    m = np.arange(int(max(lengths)))[None, :]+lower
    end = lengths[:, None]+lower
    t = m*n[:, None]-1-r*(h[:, None]-1-m+2)-r*(r+1)//2
    word = np.unpackbits(np.frombuffer(bits.to_bytes((period+7)//8, "little"), dtype=np.uint8),
                         bitorder="little")
    values = np.bitwise_xor.reduce(word[t % period], axis=1, where=m < end)
    return values[lookup]


def main():
    ctx.threads = 1
    start = process_time()
    tables = {}
    base = ONE
    entries = 0
    for r in range(1, 232):
        if r > 1:
            base *= ONE+X**r
        pieces = list(components(r, base*(ONE+X**r)*(ONE+X**(r+3))))
        verify_identity(r, pieces)
        for d, period, bits in pieces:
            entries += d
            values = tables.setdefault(d, np.zeros(d, dtype=np.uint8))
            values ^= evaluate_piece(r, d, period, bits)
    digest = sha256(b"".join(tables[d].tobytes() for d in sorted(tables))).hexdigest()
    assert digest == "43a7254168357174ef39bcc9e36050955cf5373a80204fe7c7d46364beb95a25"
    chunks = block_mask({d: row.tolist() for d, row in tables.items()})
    assert chunks == [1, 0, 0, 1, 0, 0, 0, 0]
    print("Verified component entries, digest, eighths", entries, digest, chunks)
    print("CPU", process_time()-start)


if __name__ == "__main__":
    main()

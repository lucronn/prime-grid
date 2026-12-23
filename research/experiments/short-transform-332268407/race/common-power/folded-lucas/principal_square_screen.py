"""Local square classes of products and quotients of dyadic cyclotomic binomials."""
from math import prod
from time import process_time

from flint import fmpz
import numpy as np


M = 332_192_807
LIMIT = 1 << 30
BLOCK_BYTES = 1 << 18
SMALL = 7_340_033
PROTH = {
    1: (4, 8, 16),
    3: (5, 6, 8, 12, 18, 30, 36, 41, 66, 189, 201, 209, 276, 353, 408, 438, 534),
    5: (13, 39, 85),
    7: (20, 50, 52),
    9: (1411,),
    15: (44, 78, 522),
    21: (16,),
}


def certify(k, u):
    """Prove q prime, generate its odd subgroup and check every sum with one."""
    q = (k << u) + 1
    assert k % 2 and k < (1 << u)
    witness = next(a for a in range(2, 256) if pow(a, (q-1)//2, q) == q-1)
    for a in range(1, 256):
        root = pow(a, 1 << u, q)
        subgroup = {pow(root, j, q) for j in range(k)}
        if len(subgroup) == k:
            break
    assert len(subgroup) == k and pow(root, k, q) == 1
    assert all(pow(1+z, (q-1)//2, q) == 1 for z in subgroup)
    return q, witness, a


def pattern(q):
    """Pack eight copies of the allowed h residues into q bytes."""
    inv = pow(2, -M, q)
    live = np.zeros(q, dtype=np.uint8)
    for start in range(1, (q+1)//2, 1 << 16):
        x = np.arange(start, min(start+(1 << 16), (q+1)//2), dtype=np.int64)
        live[(((x*x-1) % q)*inv) % q] = 1
    assert live.sum() == (q-1)//2 and live[0]
    pack = int.from_bytes(np.packbits(live, bitorder="little"), "little")
    for copies in (1, 2, 4):
        pack |= pack << (copies*q)
    period = pack.to_bytes(q, "little")
    return period + (period*(BLOCK_BYTES//q+1))[:BLOCK_BYTES]


def screen_small(qs):
    patterns = [pattern(q) for q in qs]
    counts = [0]*len(qs)
    labels = []
    assert LIMIT % (8*BLOCK_BYTES) == 0
    for offset in range(0, LIMIT//8, BLOCK_BYTES):
        mask = (1 << (8*BLOCK_BYTES))-1
        if not offset:
            mask -= 1
        for i, (q, data) in enumerate(zip(qs, patterns)):
            start = offset % q
            mask &= int.from_bytes(memoryview(data)[start:start+BLOCK_BYTES], "little")
            counts[i] += mask.bit_count()
        raw = np.frombuffer(mask.to_bytes(BLOCK_BYTES, "little"), dtype=np.uint8)
        occupied = np.flatnonzero(raw)
        row, bit = np.nonzero(np.unpackbits(raw[occupied, None], axis=1, bitorder="little"))
        labels.append(8*(offset+occupied[row])+bit)
    out = np.concatenate(labels).tolist()
    assert counts[-1] == len(out)
    print("packed prefix", list(zip(qs, counts)))
    return out


def screen():
    start = process_time()
    tests = sorted(certify(k, u) for k, exponents in PROTH.items() for u in exponents)
    print("certified", len(tests), "CPU", process_time()-start)
    qs = [q for q, _, _ in tests]
    labels = screen_small([q for q in qs if q <= SMALL])
    print("packed CPU", process_time()-start, flush=True)
    for q in qs:
        if q <= SMALL:
            continue
        prime = fmpz(q)
        shift = fmpz(pow(2, M, q))
        labels = [h for h in labels if (1+shift*h).jacobi(prime) == 1]
        print("bits", q.bit_length(), "count", len(labels), labels[:8])
    for h in labels:
        assert 0 < h < LIMIT
        assert all(pow(1+h*pow(2, M, q), (q-1)//2, q) == 1 for q in qs)
    assert labels == [92_516_557, 256_191_367]
    assert [(1 + h*pow(2, M, 9)) % 9 for h in labels] == [3, 3]
    print("final two residues mod 9", [3, 3])
    print("total CPU", process_time()-start)
    return labels


def two_primes():
    """Stronger local sets for a single quotient, including all zero coordinates."""
    moduli = []
    values = [0]
    for k, u in ((1, 16), (3, 18)):
        q, _, seed = certify(k, u)
        root = pow(seed, 1 << u, q)
        powers = {0} | {pow(root, j, q) for j in range(k)}
        sums = {(x+y) % q for x in powers for y in powers} - {0}
        residues = {((a*pow(b, -1, q)-1)*pow(2, -M, q)) % q for a in sums for b in sums}
        step = prod(moduli)
        values = [h + step*((new-h)*pow(step, -1, q) % q)
                  for h in values for new in residues]
        moduli.append(q)
    minimum = min(h or prod(moduli) for h in values)
    assert minimum == 1_840_671_670 and minimum >= LIMIT
    print("single quotient CRT", len(values), "least positive h", minimum)


if __name__ == "__main__":
    two_primes()
    screen()

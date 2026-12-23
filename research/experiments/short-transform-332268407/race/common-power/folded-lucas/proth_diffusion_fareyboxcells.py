"""Exact occupancy of the twelve multiplicative signs at the prize exponent."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareyboxwalk import (
    FIRST, U, PAIRS, BITS, WORDS, parameters, diffuse, ctx, fmpz, np,
)
from proth_diffusion_fareygenus import symbol
from proth_diffusion_fareyboxzeros import mask, N, MASK_HASH


BLOCK = 1 << 19


def squares(p):
    """One bit of sign information per nonzero residue, one byte for lookup."""
    negative = np.ones(p, dtype=np.uint8)
    for start in range(1, p//2+1, BLOCK):
        x = np.arange(start, min(start+BLOCK, p//2+1), dtype=np.int64)
        negative[x*x % p] = 0
    assert negative.sum() == (p+1)//2
    return negative


def enumerate_words(live):
    labels = np.empty(N, dtype=np.int32)
    size = 0
    for start in range(0, len(live), BLOCK):
        selected = np.flatnonzero(np.frombuffer(live[start:start+BLOCK], dtype=np.uint8))
        labels[size:size+len(selected)] = selected+start
        size += len(selected)
    assert size == N
    codes = np.zeros(N, dtype=np.uint16)
    for j in range(0, BITS, 2):
        probes = [parameters(a, b, U, FIRST) for a, b in PAIRS[j:j+2]]
        p = probes[0][2]
        assert p == probes[1][2] and fmpz(p).is_prime()
        table = squares(p) if p < 100_000_000 else None
        for bit, (unit, c, _) in enumerate(probes, j):
            assert all(live[i] == 0 for i in range(-c % p, len(live), p))
            for start in range(0, N, BLOCK):
                block = labels[start:start+BLOCK]
                if table is not None:
                    negative = table[(block+c) % p]
                else:
                    modulus = fmpz(p)
                    residues = (block.astype(np.int64)+c).tolist()
                    negative = np.fromiter((fmpz(i).jacobi(modulus) < 0 for i in residues),
                                           dtype=np.uint8, count=len(block))
                values = (negative ^ int(unit < 0)).astype(np.uint16)
                codes[start:start+BLOCK] |= values << bit
        del table
    for j in [*range(0, N, 8191), N-1]:
        s = FIRST+6*int(labels[j])
        direct = [int(symbol(a, b, U, s)) for a, b in PAIRS]
        assert 0 not in direct
        assert int(codes[j]) == sum((v < 0) << k for k, v in enumerate(direct))
    counts = np.bincount(codes, minlength=WORDS)
    assert counts.sum() == N
    return counts


def measure(counts):
    smallest = int(counts.min())
    print("Min, first minimum, maximum, cells", smallest, counts.argmin(),
          counts.max(), np.count_nonzero(counts))
    print("Histogram SHA-256", sha256(counts.astype("<u4").tobytes()).hexdigest())
    masses = diffuse(counts, BITS)
    y = int(masses.argmin())
    smallest_mass = int(masses[y])
    assert smallest_mass == sum(int(n)*3**(BITS-(i ^ y).bit_count())
                                for i, n in enumerate(counts))
    assert int(masses.sum()) == N*4**BITS
    print("Minimum smoothed mass, first center", smallest_mass, y)
    for name, maximum in [("Uniform in cell", 1/smallest),
                          ("Proportional to heat", 3**BITS/smallest_mass)]:
        print(name, "gain limit, twelve-draw percentage at 1, 1.78825, 2.2",
              maximum*N, [1200*mean*maximum for mean in (1, 1.78825, 2.2)])


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    live = mask()
    assert sha256(live).hexdigest() == MASK_HASH
    middle = process_time()
    counts = enumerate_words(live)
    measure(counts)
    print("Mask, histogram and total CPU", middle-start,
          process_time()-middle, process_time()-start)

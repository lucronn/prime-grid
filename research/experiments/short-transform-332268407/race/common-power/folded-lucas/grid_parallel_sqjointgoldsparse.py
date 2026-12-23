"""Fixed-coordinate parity and the extra square-shift projection in the paired grid."""
from collections import Counter
from functools import lru_cache
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointgold import representations
from grid_strip_holdout import small_primes


def ternary_tables(depth):
    """Index t means 8t+7. The two full products order the three axes differently."""
    size = 1 << depth
    left = (representations(depth, 2) & 1).astype(np.uint8)
    right = (representations(depth, 4) & 1).astype(np.uint8)
    square = np.zeros(size, np.uint8)
    for e in range(1, isqrt(2*size-1)+1, 2):
        square[(e*e-1)//2] = 1
    projected = square & right
    full = np.zeros(size, np.uint8)
    swapped = np.zeros(size, np.uint8)
    sparse = np.zeros(size, np.uint8)
    for b in range(1, isqrt(4*size-3)+1, 2):
        offset = (b*b-1)//4
        full[offset:] ^= right[:size-offset]
        sparse[offset:] ^= projected[:size-offset]
    for d in range(1, isqrt(2*size-1)+1, 2):
        offset = (d*d-1)//2
        swapped[offset:] ^= left[:size-offset]
    assert np.array_equal(full, swapped)
    return full, sparse


def check_slices(depth):
    full, sparse = ternary_tables(depth)
    comparisons = Counter()
    first = []
    for k in range(3, depth+4):
        total = 1 << k
        if full[(total-1)//8]:
            first.append(k)
        if k < 5 or k % 2 == 0:
            continue
        for a in range(1, isqrt(total-1)+1, 2):
            n = total-a*a
            odd = [(int(p), e) for p, e in fmpz(n).factor() if e % 2]
            predicted = a % 8 in (3, 5) and len(odd) == 1 and odd[0][1] % 4 == 1
            assert bool(full[n//8]) == predicted
            comparisons[int(full[n//8]), int(sparse[n//8])] += 1
    assert first == [3, 4, 6]
    assert (full[503//8], sparse[503//8]) == (1, 0)
    assert (full[119//8], sparse[119//8]) == (0, 1)
    print("Ternary coefficients, odd unit slices", len(full), first)
    print("Odd-exponent slices, (full, projected) counts", sum(comparisons.values()),
          sorted(comparisons.items()))


@lru_cache(maxsize=None)
def parity(y):
    """Independent positive circle count at 1+y², stepping by the required parity."""
    n = 1+y*y
    count = 0
    for v in range(2 if y % 4 else 4, y+1, 4):
        x = isqrt(n-v*v)
        count += x*x+v*v == n
    return count % 2


def coefficient(n, scale, shifted):
    if shifted:
        u = isqrt(n)
        if u*u != n:
            return 0
    else:
        y = isqrt(n-1)
        if y*y+1 != n or y % scale:
            return 0
        u = y//scale
    if not u or (scale == 2 and u % 2 == 0) or (scale == 8 and u % 3 == 0):
        return 0
    return parity(scale*u)


def check_hecke():
    primes = list(small_primes(5000))
    for scale, shifted, index, modulus, residue in (
        (2, False, 5, 4, 3), (8, False, 257, 4, 3),
        (2, True, 1, 25, 11), (8, True, 4, 25, 17),
    ):
        selected = [p for p in primes if p % modulus == residue]
        for r in selected:
            for s in selected:
                n = index*s
                value = coefficient(n*r, scale, shifted)
                if n % r == 0:
                    value ^= coefficient(n//r, scale, shifted)
                assert value == (r == s)
        print("Scale, shifted, identity matrix size", scale, shifted, len(selected))

    power = 166_096_404
    assert 2*power+9 < 332_192_818
    log_r = power*arb(2).log()
    for phi, loss in ((2, 28), (20, 32)):
        assert (1/arb(phi)-1/(840*log_r))/log_r > arb(2)**(-loss)
        print("Totient and rank lower-bound log2", phi, power-loss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    begin = process_time()
    check_slices(17)
    check_hecke()
    print("CPU seconds", round(process_time()-begin, 3))

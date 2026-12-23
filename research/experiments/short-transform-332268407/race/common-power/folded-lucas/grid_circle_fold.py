"""Binary Pascal fold of the Gaussian parity coefficients on the upper third."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_straight_transfer import ELIGIBLE, remaining_mask
from proth_eta import COUNT, EXPONENT


def pascal(exponents, size):
    """Return the parity of each binomial column, using Lucas's theorem."""
    counts = np.bincount(exponents % size, minlength=size)
    bits = (counts % 2).astype(np.uint8)
    for i in range(size.bit_length()-1):
        pair = bits.reshape(-1, 2, 1 << i)
        pair[:, 0, :] ^= pair[:, 1, :]
    return bits


def direct(e):
    """Count positive odd-first representations without the sign choice or filters."""
    n = 16*e+1
    return sum(isqrt(n-16*y*y)**2 == n-16*y*y for y in range(1, isqrt(e)+1))


def fold(e, M, common):
    # M = 2 H^2 with H a power of two. The whole range gives a single
    # product reused across the batch when common=True.
    bound = 3*M*M//2-1 if common else e
    v = np.arange(-M, M+1)
    g = 4*v*v-v
    keep = (g <= bound) & (v != 0) & ((1-8*v) % 3 != 0)
    assert np.count_nonzero(keep & (g > M*M-M) & (g <= M*M)) == 1
    y = np.arange(1, 3*M//2 if common else isqrt(e)+1)
    y = y[y % 3 != 0]
    return pascal(g[keep]-1, M*M)[::-1], y*y


def one_block(M):
    u = np.arange(1, M//2, 2)
    u = u[u % 3 != 0]
    return pascal(u*u, M)[M//2:]


def prime_to_six_parity(h):
    return int(1 <= h % 6 <= 4)


def all_queries(left, right, size):
    """One shared dot product per offset and a subset XOR transform."""
    stride = len(left)//size
    bins = np.empty(size, np.uint8)
    for s in range(size):
        offset = s*stride
        bins[s] = np.bitwise_xor.reduce(left[offset:] & right[:len(right)-offset])
    for i in range(size.bit_length()-1):
        pair = bins.reshape(-1, 2, 1 << i)
        pair[:, 1, :] ^= pair[:, 0, :]
    return bins


def small():
    seen = primes = extra = first_bits = 0
    for r in (2, 3, 4):
        H = 1 << r
        M = 2*H*H
        shared, squares = fold(0, M, True)
        unshifted = pascal(squares, M*M)
        answers = all_queries(shared, unshifted, 32)
        assert not unshifted[:2*M].any()
        block = one_block(M)
        for k in (35, 38, 41, 44, 47):
            e = k*M*M//32
            assert e % M == 0 and isqrt(e)**2 != e
            expected = direct(e) % 2
            prime = bool(fmpz(1+16*e).is_prime())
            assert expected or not prime
            narrow, narrow_squares = fold(e, M, False)
            first = narrow * pascal(narrow_squares-e, M*M)
            assert int(first.sum()) % 2 == expected
            reduced = prime_to_six_parity(isqrt(e)//H)
            assert int(first[:M].sum()) % 2 == reduced
            first_bits += reduced
            # In this scaled family e may be a multiple of M only.
            if e % (4*M) == 0:
                shifted = shared * pascal(squares-e, M*M)
                assert int(shifted.sum()) % 2 == expected
                assert not shifted[:2*M].any()
                assert np.array_equal(shifted[2*M+M//2:3*M], block)
            assert answers[-k % 32] == expected
            seen += 1
            primes += prime
            extra += expected and not prime
        print("r, M, shared block support", r, M, int(block.sum()))
    print("Tests, primes, extra odd counts, nonzero clipped blocks", seen, primes, extra, first_bits)
    M = 512
    k_values = [k for k in range(512, 768) if k % 3 == 2 and isqrt(2*k)**2 != 2*k]
    start = process_time()
    left, squares = fold(0, M, True)
    answers = all_queries(left, pascal(squares, M*M), 512)
    elapsed = process_time()-start
    primes = extra = 0
    for k in k_values:
        e = k*M*M//512
        expected = direct(e) % 2
        assert answers[-k % 512] == expected
        prime = bool(fmpz(1+16*e).is_prime())
        assert expected or not prime
        primes += prime
        extra += expected and not prime
    print("Single table, labels, primes, extra odd counts, CPU seconds",
          len(answers), len(k_values), primes, extra, round(elapsed, 6))


def rank_test(r):
    H = 1 << r
    J = H//2
    K = 1 << ((r-1)//2-2)
    rows = {}
    for w in range(K+1, 2*K, 4):
        # Take the upper half of each raw row before the invertible transform.
        bits = 0
        for d in range(J):
            z = w*d % J
            if z >= J//2 and (w+2*H*d) % 3 != 2:
                bits |= 1 << (z-J//2)
        while bits:
            key = bits.bit_length()
            if key not in rows:
                rows[key] = bits
                break
            bits ^= rows[key]
        assert bits
    assert len(rows) == K//4
    print("r, independent upper rows", r, len(rows))


def full():
    packed = remaining_mask()
    flags = np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little")
    first = ((1 << 27)-2)//3
    assert len(flags) == COUNT and int(flags.sum()) == ELIGIBLE
    assert int(flags[first:].sum()) == 1_595_878
    assert all(not flags[(2*s*s-2)//3]
               for s in range(8192, isqrt((3*COUNT-1)//2)+1) if s % 3)
    r = (EXPONENT-4+27-2)//4
    assert 4*r+2 == EXPONENT-4+27
    print("First label, eligible upper labels, log2 M", first, int(flags[first:].sum()), 2*r+1)
    log_j = r-1
    log_k = (log_j-36)//3
    assert log_j >= 3*log_k+36
    print("Clipped support log2 lower bound", log_k-2)
    print("Common support log2 lower bound", log_j//2-4)
    for index, answer, residue in ((44_739_244, 0, 299_464_675),
                                   (44_739_251, 1, 603_450_810)):
        assert flags[index]
        start = process_time()
        target = fmpz(2+3*index) << (EXPONENT-4-2*r)
        root = target.isqrt()
        assert root*root <= target < (root+1)*(root+1)
        assert root % 1_000_000_007 == residue
        assert prime_to_six_parity(int(root % 6)) == answer
        print("Index, floor root mod 12, block parity, CPU seconds", index, int(root % 12),
              answer, round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    small()
    for level in (9, 11, 13, 15):
        rank_test(level)
    full()

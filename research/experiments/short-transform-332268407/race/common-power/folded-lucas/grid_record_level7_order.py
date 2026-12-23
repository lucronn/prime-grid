"""Remove lower ideal orders from the signed level-seven trace parities."""
from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_level7 import DEGREE, reader
from grid_record_normscan import E, R, remaining_labels
from grid_sphere_order import form_bound
from proth_eta_onepole import class_number


def levels(degree):
    # Only squarefree ratios contribute in binary Möbius inversion.
    ratios = [1]
    for prime, _ in fmpz(degree).factor():
        p = int(prime)
        assert p % 24 != 7 or p == 7
        ratios += [k*p for k in ratios]
    return [(degree//k, k) for k in ratios if k != degree]


def exact_order(read, degree):
    assert gcd(degree, 6) == 1
    answer = np.zeros((2, 8), np.uint8)
    for lower, power in levels(degree):
        mapping = [pow(1+4*i, power, 32)//4 for i in range(8)]
        assert sorted(mapping) == list(range(8))
        answer[:, mapping] ^= np.array(read(lower), np.uint8)
    return answer


def literal(degree):
    """Trial on small curves. Identify descent by integer trace powering."""
    q = 1 << degree
    bound = isqrt(4*q)
    signed = [(q+1) % 7, -(q+1) % 7]
    table = np.zeros((2, 8), np.uint8)
    lower_symbols = set()
    lower_primes = set()
    for d in range(1, degree):
        if degree % d:
            continue
        size = 1 << d
        for a in range(1, isqrt(4*size)+1, 2):
            factors = fmpz(4*size-a*a).factor()
            odd_part = [int(p) for p, e in factors if e % 2]
            if len(odd_part) == 1:
                lower_primes.add(odd_part[0])
            u, v = 2, a
            for _ in range(1, degree//d):
                u, v = v, a*v-size*u
            lower_symbols.add(abs(v))
    full = table.copy()
    counts = [0, 0, 0]
    primes = set()
    for z in range(-bound+(1+bound) % 4, bound+1, 4):
        if z % 3 == 0 or z % 7 not in signed:
            continue
        counts[0] += 1
        n = 4*q-z*z
        factors = fmpz(n).factor()
        odd = [(int(p), int(e)) for p, e in factors if e % 2]
        if len(odd) != 1 or odd[0][1] % 4 != 1:
            continue
        p = odd[0][0]
        assert p % 24 == 7 and p not in primes and pow(p, 3, 7) == 6
        primes.add(p)
        counts[1] += 1
        pos = (signed.index(z % 7), (z//4) % 8)
        table[pos] ^= 1
        descends = abs(z) in lower_symbols
        assert descends == (p in lower_primes)
        if p < 200_000 and not descends:
            assert class_number(p) % degree == 0
        if descends:
            counts[2] += 1
        else:
            full[pos] ^= 1
    return table, full, counts


def lower_bound():
    # Upper bound for h(-p) by squarefree-divisor counting, allowing only 3-free a.
    total = form_bound(isqrt((1 << 53)//3))
    assert total == 332066199 < min(E-2, DEGREE)
    return total


def main():
    ctx.threads = 1
    start = process_time()
    read = cache(reader())
    for degree in (5, 7, 11, 13, 25, 35):
        original, full, counts = literal(degree)
        assert np.array_equal(read(degree), original)
        assert np.array_equal(exact_order(read, degree), full)
        print("Small degree, traces, hits, lower orders", degree, *counts)
    print("Small-prime class number bound", lower_bound())
    for degree in (E-2, DEGREE):
        full = exact_order(read, degree)
        assert full.sum() == 7
        print("Degree", degree, "ordinary", read(degree), "exact order", full.tolist())
    assert exact_order(read, E-2).tolist() == [
        [1, 0, 0, 1, 0, 1, 0, 0], [1, 1, 1, 0, 0, 0, 0, 1]]
    assert np.array_equal(exact_order(read, DEGREE), read(DEGREE))
    assert pow(2, R, 7) == 2 and pow(2, E-2, 7) == 2
    bins = np.zeros(7, np.int64)
    for _, js in remaining_labels():
        bins += np.bincount((1 + 2*js) % 7, minlength=7)
    assert bins.tolist() == [2615244, 0, 2615503, 2615305, 2615348, 2614387, 0]
    print("Remaining by trace residue mod 7", bins)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

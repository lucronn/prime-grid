"""Check a cycle-count parity identity and a collision of projected observables."""
from math import gcd, lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_descent import certificate, scalar_class
from grid_eisenstein_fold import R
from grid_eisenstein_monomial import B, YEAR, four, parameters
from grid_eisenstein_wheel import CUTOFF, M, segments


def wheel_residue():
    _, A = parameters()
    modulus = 2**16
    z = pow(3, M, modulus)*pow(A, 2, modulus) % modulus
    count = 0
    for primes in segments(CUTOFF):
        extra = primes[(primes > 2*B) & (primes % 3 == 1)]
        # Unsigned integer products wrap modulo 2^64, preserving the low bits.
        z = z*int(np.prod(extra, dtype=np.uint64)) % modulus
        count += len(extra)
    assert count == 2_190_730 and z == 12_109 and z % 4 == 1
    print("Wheel Z modulo 65536", z)


def scale():
    """Size of a primitive-root field and of a direct modular powering route."""
    with ctx.workprec(128):
        log_step = (M-1)*arb(3).log()
        squares = int((log_step/arb(2).log()).floor().unique_fmpz())
        digits = 1+int(((log_step+arb(2).log())/arb(10).log()).floor().unique_fmpz())
    assert squares == 111_724_558 and digits == 33_632_444
    bits = 5_628_696*332_192_806 - 1_028_988_264_776
    print("Extension degree digits, direct squares, one-write years",
          digits, squares, bits*squares/(8*320e9*YEAR))


def representative(x, modulus):
    r = x % modulus
    return min(r, modulus-r)


def long_cycles(modulus, U, G):
    """Enumerate nonzero residues up to sign on small CRT examples only."""
    visited = set()
    count = 0
    for start in range(1, (modulus+1)//2):
        if start in visited:
            continue
        x = start
        size = 0
        while x not in visited:
            visited.add(x)
            x = representative(4*x, modulus)
            size += 1
        assert x == start
        assert (size % U == 0) == (start % G != 0)
        count += size % U == 0
    assert len(visited) == (modulus-1)//2
    return count


def nullity(modulus, U):
    """Eliminate columns of I + P^(U/3) + P^(2U/3) as binary bit sets."""
    step = pow(4, U//3, modulus)
    dimension = (modulus-1)//2
    pivots = {}
    for i in range(1, dimension+1):
        j = representative(i*step, modulus)
        k = representative(j*step, modulus)
        column = (1 << (i-1)) ^ (1 << (j-1)) ^ (1 << (k-1))
        while column:
            pivot = column.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = column
                break
            column ^= pivots[pivot]
    return dimension-len(pivots)


def small_examples():
    # These examples test the group lemma with explicit factors, including powers.
    cases = [
        (1, [], [5, 5, 11]),
        (1, [7], []),
        (1, [7], [5, 5, 11]),
        (1, [7, 67], [5]),
        (2, [19], [7, 7]),
        (2, [19, 199], []),
        (3, [271], [19]),
        (4, [163], [7, 7]),
    ]
    for m, hits, others in cases:
        U = 3**m
        assert all(fmpz(p).is_prime() and p > 3 for p in hits+others)
        assert len(set(hits)) == len(hits) and not set(hits).intersection(others)
        for p in hits:
            assert p % 4 == 3 and (p-1) % U == 0 and (p-1) % (3*U) != 0
            assert pow(4, (p-1)//3, p) != 1
        assert all((q-1) % U for q in others)
        G, C = prod(hits), prod(others)
        cycles = long_cycles(G*C, U, G)
        size = nullity(G*C, U)
        assert size == 2*(U//3)*cycles
        assert size % 4 == (2*len(hits)) % 4
        print("m, G, C, selected cycles, nullity", m, G, C, cycles, size)


def collision():
    """Keep the same position and the same small endpoint data across two grids."""
    a, b, d = 11, 9, 91
    A = lcm(*(v for v in range(1, 27) if gcd(v, 6) == 1))
    assert A == 185_910_725
    m = 282
    U = 3**m
    q = 71
    assert fmpz(q).is_prime() and q % 12 == 11 and A % ((q-1)//2) == 0
    assert fmpz(R).is_prime() and R % 3 == 2
    c = q*(q-1)
    second = 1+6*R*(R-1)*(R+1)*q
    positions = four(7, 13)
    records = []
    common = []
    for factor in (1, second):
        K = A*A*factor
        z = U*K
        E = A*A*z*(z+1)//3
        assert U > 64*K*K and gcd(K, 6) == 1 and z % 4 == 1
        labels = [1+z*(z+1)*x*x//den for x, _, den in positions]
        flags = [bool(fmpz(n).is_prime()) for n in labels]
        modulus = prod(labels)
        endpoint = pow(2, E, modulus)
        selected = gcd(modulus, endpoint*endpoint+endpoint+1)
        assert selected == prod(n for n, prime in zip(labels, flags) if prime)
        if factor == 1:
            assert flags == [False, True, False, False]
            assert gcd(modulus, pow(4, 2*U, modulus)-1) == 1
        else:
            assert not any(flags)
        n = labels[positions.index((a, b, d))]
        assert bool(fmpz(n).is_prime()) == (factor == 1)
        assert scalar_class(q, z, a, b) == 2
        assert certificate(mpz(n), K*A, m, c)[2] == (n if factor == 1 else 1)
        x, w, _ = certificate(mpz(R), K*A, m, c)
        affine = int(x*pow(w, -1, R) % R)
        common.append((z % R, n % 8, n % R, pow(2, E, R), affine))
        records.append(n)
        print("Factor, prime flags, small observations", factor, flags, common[-1])
    assert common[0] == common[1] == (1_723_066_401, 7, 1_921_804_663,
                                      2_340_931_200, 2_595_884_569)
    both = prod(records)
    obstruction = gcd(both, pow(4, 2*U*A**4*second, both)-1)
    assert obstruction == 1
    print("Shared fixed-point obstruction gcd", obstruction)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    wheel_residue()
    scale()
    small_examples()
    collision()
    print("CPU seconds", process_time()-start)

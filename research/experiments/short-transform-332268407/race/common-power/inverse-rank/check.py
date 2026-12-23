"""Check the inverse-graph rank bounds and small identity submatrices."""

import json
from math import factorial, gcd, isqrt
from pathlib import Path
import sys

M = 332192808
RESULT = Path(__file__).with_name("result.json")


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def sieve_bound():
    """Use exact integers. Only bit exponents refer to full-size candidates."""
    ell, h, bound = 8192, 256, 1 << 28
    split = M // 3 + 10
    modulus_bits = M - 3 * ell
    check(M % 6 == ell % 2 == 0, "wrong congruence")
    check(2 * split < modulus_bits, "spliced s may wrap")
    check(2 * (M // 3) - ell > split, "s spacing too small")
    check(3 * (1 << 20) < 1 << 22, "cube root interval")
    # log 2 < 0.7 follows from the first four terms for exp(0.7).
    check(6000 + 4200 + 1470 + 343 > 12000, "log bound")
    check(3 * 26 * 7 < 550, "harmonic bound")
    check(55**256 * (1 << 190) < factorial(256), "tail bound")
    check((3 * bound)**256 < 1 << 7680, "rounding bound")
    check(24 * (1 << 84) > bound * (bound-1) * (bound-2), "product")
    width = 1 << (ell - h - 22)
    choices = (width // 6) - 1
    lower = choices * ((1 << (190-84)) - 1) // (1 << 190) - (1 << 7680)
    check(lower > 1 << 7825, "rank bound")
    return dict(m=M, gap=3*ell, high_zero_bits=h, modulus_bits=modulus_bits,
                split=split, trial_bound=bound, rank_exceeds_power=7825)


def ceil_cube_root(n):
    lo, hi = 0, 1 << ((n.bit_length()+2)//3)
    while hi - lo > 1:
        mid = (lo + hi)//2
        if mid**3 < n:
            lo = mid
        else:
            hi = mid
    return hi


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()-1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return len(pivots)


def small_matrix(m, ell, h, k, bound):
    X, T = 1 << m, 1 << ell
    t = 1 << (m//3 - ell)
    modulus = t**3
    block = 1 << (m//3 + 10)
    lower = k * T**3
    upper = lower + (T**3 >> h)
    first, stop = ceil_cube_root(lower), ceil_cube_root(upper)
    check((first-1)**3 < lower <= first**3, "lower boundary")
    check((stop-1)**3 < upper <= stop**3, "upper boundary")
    indices = range(first+(1-first)%6, stop, 6)
    # Trial division on the product, independent of the inverse calculation.
    pairs = []
    for a in indices:
        r = 1 + t*a
        s = 1 - t*a + (t*a)**2
        check(r*s == 1 + modulus*a**3, "product identity")
        if all((r*s) % p for p in range(2, bound+1)):
            pairs.append((r, s))
    matrix = []
    sieve = factorial(bound)
    for r, s in pairs:
        row = 0
        for j, (other_r, other_s) in enumerate(pairs):
            x = r % block + other_r // block * block
            y = s % block + other_s // block * block
            product = x*y
            hit = (1 < x < y and 0 <= product - (1+k*X) < X >> h
                   and product % modulus == 1 and product % 3 == 2
                   and gcd(product, sieve) == 1)
            if hit:
                row |= 1 << j
        matrix.append(row)
    rank = binary_rank(matrix)
    check(matrix == [1 << i for i in range(len(pairs))], "off-diagonal entry")
    check(rank == len(pairs) and rank > 1, "failed rank check")
    return dict(m=m, ell=ell, h=h, k=k, bound=bound, raw=len(indices),
                rank=rank, entries=rank**2)


def curve_bound():
    p, k = 1073741971, 128280337
    exponent = M // 6 - 66
    check((1 << 30) < p < (1 << 31) and k < 1 << 27 and k%6 == 1, "range")
    check(all(p % d for d in range(2, isqrt(p)+1)), "prime control")
    residue = pow(2, M, p)
    check((1 + residue*k) % p == 0, "factor control")
    check(2*k+1 < p, "q bound")
    # a <= 2^exponent implies z=6a < 2^(exponent+3).
    check(62 + exponent+3 <= M//6 - 1, "r bound")
    check(31 + 2*(exponent+3) <= M//3 - 1, "s bound")
    # Replay the exact curve with small X and a complete finite grid.
    m, p_small = 120, 11
    X, t = 1 << m, 1 << (m//3)
    k_small = (-pow(X, -1, p_small)) % p_small
    q_small = (1 + k_small*X) // p_small
    for a in range(257):
        z = 6*a
        r = p_small + p_small**2*t*z
        s = q_small - t*z + p_small*t*t*z*z
        carry = k_small + p_small*t*k_small*z + p_small**3*z**3
        check(r*s == 1 + X*carry, "curve identity")
        check(1 < r < isqrt(X) < s < X, "inverse range")
        check((carry < 1 << 20) == (a == 0), "wrong selected point")
    return dict(p=p, k=k, residue=residue, curve_power=exponent, small_points=257)


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no option")
    tests = [(300,16,3,1,97), (300,16,3,7,97), (360,18,6,13,257)]
    result = dict(bound=sieve_bound(), matrices=[small_matrix(*args) for args in tests],
                  curve=curve_bound())
    if sys.argv[1:]:
        with RESULT.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    check(json.loads(RESULT.read_bytes()) == result, "replay mismatch")
    print(result)

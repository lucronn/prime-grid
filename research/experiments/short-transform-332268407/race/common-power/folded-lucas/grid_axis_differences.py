"""Audit the packed grid's two-axis finite differences and one-point tally."""
from math import comb, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_mat, nmod_poly
from gmpy2 import powmod

from grid_axis_mark import jump_exponent
from grid_axis_packed import choices, multiplier
from grid_axis_project import controls, quarter_sum
from grid_strip_holdout import small_primes


def one_point(n, exponent):
    """Read the boundary at 3x = 3**exponent, with no coordinate search."""
    u = powmod(3, exponent, n)
    return int(powmod(u, 4, n) == n - 1)


def difference_matrix(h):
    return nmod_mat([[(-1)**(i-j) * comb(i, j) % 4 if j <= i else 0
                      for j in range(h)] for i in range(h)], 4)


def check_differences(n, prime):
    y = isqrt(n)
    h = y // 2
    block = h & -h
    grid = [[(81 * pow(1 + a + b*y, 4, n) + 1) // n % 4
             for a in range(h)] for b in range(h)]
    delta = difference_matrix(h)
    differences = delta * nmod_mat(grid, 4) * delta.transpose()
    weights = [comb(h, i + 1) % 4 for i in range(h)]
    entries = [(i, w) for i, w in enumerate(weights) if w]
    total = 0
    for i, u in entries:
        for j, v in entries:
            coefficient = int(differences[i, j]) * u * v
            if coefficient % 2:
                assert (i + 1) % block == (j + 1) % block == 0
                assert 2**(i.bit_count() + j.bit_count()) >= block**2
            total += coefficient
    assert total % 4 == prime

    folded = [[0]*block for _ in range(block)]
    for b, row in enumerate(grid):
        for a, value in enumerate(row):
            folded[b % block][a % block] += value
    delta = difference_matrix(block)
    folded_diffs = delta * nmod_mat(folded, 4) * delta.transpose()
    high = block - 1
    low = block // 2 - 1
    corner = int(folded_diffs[high, high])
    correction = 2 * int(folded_diffs[low, high] + folded_diffs[high, low])
    assert (corner + correction) % 4 == prime
    return int(correction % 4 != 0)


def translation_rank(n):
    """Rank of all cyclic shifts from a polynomial gcd, without an n by n matrix."""
    mask = [int(pow(3*x, 4, n) == n - 1) for x in range(n)]
    assert sum(mask) == 4
    polynomial = nmod_poly(mask, 2)
    period = nmod_poly([1] + [0]*(n-1) + [1], 2)
    return n - polynomial.gcd(period).degree()


def small_labels():
    labels = list(controls())
    corrections = rank_checks = 0
    for n in labels:
        prime = int(fmpz(n).is_prime())
        assert one_point(n, (n-1)//8) == quarter_sum(n) % 4 == prime
        corrections += check_differences(n, prime)
        if prime:
            assert translation_rank(n) == n - 1
            rank_checks += 1
    print("Small labels, full rank checks, nonzero corrections",
          len(labels), rank_checks, corrections)
    assert corrections and rank_checks == 14


def scaled_labels():
    f = prod(p for p in small_primes(211) if p % 4 == 1)
    weights = choices(4, 5)
    tags = [int(multiplier(j, 5, weights)) for j in range(16)]
    widths = []
    primes = 0
    for k in range(160, 258, 2):
        q = 1 << k
        shared = jump_exponent(f, k, 5, weights) // 4
        for tag in tags:
            odd = (f*tag)**2
            n = 1 + q*odd
            assert n > q*q and odd % q > odd//q + 1
            exponent = (n-1)//8
            assert shared % exponent == 0 and (shared//exponent) % 2 == 1
            prime = int(fmpz(n).is_prime())
            assert one_point(n, exponent) == one_point(n, shared) == prime
            primes += prime
            widths.append(n.bit_length())
    print("Scaled labels, primes, bit range", len(widths), primes, min(widths), max(widths))
    assert len(widths) == 784 and primes == 27


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    small_labels()
    scaled_labels()
    print("CPU seconds after imports", process_time() - started)

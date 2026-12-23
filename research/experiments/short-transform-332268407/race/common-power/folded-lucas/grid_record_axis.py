"""Compute the piece of the four-square test that contracts by Frobenius."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_record_linear import CUTOFFS, RECORD, S, SIZE
from grid_strip_holdout import small_primes

PAIR = (579, 803)


def theta(d, bound, parity=None):
    coefficients = [0]*(bound+1)
    for x in range(isqrt(bound//d)+1):
        if parity is None or x % 2 == parity:
            coefficients[d*x*x] = 1 if x == 0 else 2
    return fmpz_poly(coefficients)


def ternary(bound):
    plain = theta(1, bound)
    first = (plain*plain*theta(3, bound)).truncate(bound+1)
    mixed = theta(1, bound, 0)*theta(3, bound, 1)
    mixed += theta(1, bound, 1)*theta(3, bound, 0)
    return first, (mixed*plain).truncate(bound+1)


def small():
    bound = 100_000
    r, opposite = ternary(bound)
    for n in range(1, bound//4+1):
        assert r[4*n] == r[n]+4*opposite[n]
        assert opposite[4*n] == 2*opposite[n]
        if n % 3 == 1:
            assert r[n] > 0
    print("Checked identities and positivity up to", bound//4)

    # The three unit-weight coordinates are symmetric. Restrict all other
    # coordinates to multiples of p and test the projected count directly.
    p = 7
    fixed = theta(1, bound)
    lifted = theta(p*p, bound)**2*theta(3*p*p, bound)
    projected = (3*fixed*lifted).truncate(bound+1)
    raw = (fixed**3*theta(3, bound)).truncate(bound+1)
    for b in range(1, p*p-2):
        n = 1+b*p*p
        assert projected[n] == 6*r[b] and raw[n] >= projected[n]
    boundary = 1+(p*p-2)*p*p
    assert projected[boundary] == 6*r[p*p-2]+6
    print("Checked the projection through the first extra square", boundary)


def count(n):
    """A separate direct count with two loops over signed coordinates."""
    total = opposite = 0
    for z in range(-isqrt(n//3), isqrt(n//3)+1):
        length = n-3*z*z
        for x in range(-isqrt(length), isqrt(length)+1):
            y = isqrt(length-x*x)
            if y*y != length-x*x:
                continue
            ways = 1 if y == 0 else 2
            total += ways
            if (x-z) % 2:
                opposite += ways
    return total, opposite


def matching():
    p = (1 << 61)-1
    assert fmpz(p).is_prime()
    assert RECORD % 2 == 1 and S % 2 == 1
    assert (108*(3*SIZE-1)).bit_length()+S < RECORD-1
    # Check both families through the original trial cutoff using small residues.
    for q in small_primes(CUTOFFS[-1]):
        stride = pow(2, S, q)*(pow(2, RECORD, q)-1)**2 % q
        assert all((1+stride*(3*j+2)) % q for j in PAIR)
    g = fmpz.primorial_ui(CUTOFFS[-1])
    for j in PAIR:
        k = 3*j+2
        r, opposite = count(2*k)
        assert r == opposite == 192
        assert count(8*k)[0] == 960
        n = 1+p*p*8*k
        assert g.gcd(n) == 1
        assert (4*8*k)**2 < p
        factors = fmpz(n).factor()
        prime = bool(fmpz(n).is_prime())
        signed = 1
        for q, exponent in factors:
            sign = 1 if q % 12 in (1, 11) else -1
            signed *= sum((sign*q)**i for i in range(exponent+1))
        assert (-12*signed % p == 0) == prime
        if j == 579:
            assert n == 3_077_693*57_471_453_461_155_021*418_187_996_257_998_721
        else:
            witness = pow(3, (n-1)//p, n)
            assert witness != 1 and pow(witness, p, n) == 1
        print("Label, N, projected, total mod P, prime", j, n, 6*960, -12*signed % p, prime)
    print("Full-size projected counts both equal", 6*192, "times (2^", (S-1)//2+2, "- 3)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    small()
    matching()
    print("CPU seconds", round(process_time()-start, 3))

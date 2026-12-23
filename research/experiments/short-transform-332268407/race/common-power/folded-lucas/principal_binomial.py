"""Check folded binomial predictions, their information content, and two large controls."""
from fractions import Fraction
from math import gcd
from time import process_time

from flint import arb, ctx, fmpq, fmpq_mat, fmpz, fmpz_mod_poly_ctx


def odd_entries(anchor):
    """First 32 odd coefficients of (1+U(X))(1-U(-X)) from a given anchor."""
    blocks = [Fraction(1), Fraction(anchor), Fraction(anchor)]
    entries = []
    for k in range(1, 64):
        for j in range(3):
            blocks[j] *= Fraction(6 * (1 - k) + j - 3, 6 * k - j)
        if k % 2:
            entries.append(2 * (blocks[0] - blocks[1] + blocks[2]))
    return entries


def reduce_fraction(value, n):
    return value.numerator * pow(value.denominator, -1, n) % n


def rank_checks(predicted):
    def determinant(size, stride):
        rows = [[predicted[i + stride*j] for j in range(size)] for i in range(size)]
        return fmpq_mat([[fmpq(a.numerator, a.denominator) for a in row]
                         for row in rows]).det()

    sizes = [max(abs(a.numerator).bit_length(), a.denominator.bit_length())
             for a in predicted]
    print("first predictions, max bits", predicted[:2], max(sizes))
    for size, stride in [(4, 4), (16, 1)]:
        det = determinant(size, stride)
        assert det
        print("minor size, stride, numerator bits, denominator bits",
              size, stride, abs(det.numerator).bit_length(), det.denominator.bit_length())


def proth(n):
    n = fmpz(n)
    for base in range(2, 1000):
        symbol = fmpz(base).jacobi(n)
        if symbol == 0:
            assert 1 < gcd(base, n) < n
            return False
        if symbol == -1:
            return pow(fmpz(base), (n-1)//2, n) == n-1
    raise AssertionError("No Jacobi witness in range")


def folded(d, n):
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    mod = x**d + 1
    u = pow(x+1, 3*d, mod)
    v = ring([int(u[i]) if i % 2 == 0 else -int(u[i]) for i in range(d)])
    a = ((1+u)*(1-v)) % mod
    reflected = ((1+v)*(1-u)) % mod
    return a, u*u % mod == 1, a*reflected % mod == 0


def scaled(predicted):
    print("M N prime anchor A1 matched/testable full_ms proth_us")
    for exponent in range(6, 19, 2):
        d = 1 << (exponent-1)
        n = 6*d + 1
        assert n < (d-1)**2
        prime = bool(fmpz(n).is_prime())
        start = process_time()
        for _ in range(2000):
            direct = proth(n)
        proth_us = (process_time()-start)*1e6/2000
        assert direct == prime
        start = process_time()
        a, square, product = folded(d, n)
        full_ms = (process_time()-start)*1e3
        assert square == product == prime
        anchor = int(fmpz.bin_uiui(3*d, d) % n)
        assert not prime or anchor == 2
        assert (10*int(a[1]) - 3*anchor + 10) % n == 0
        actual = odd_entries(anchor)
        matched = tested = 0
        for index, expected in enumerate(predicted):
            k = 2*index + 1
            if k >= d or any(gcd(6*r-j, n) > 1 for r in range(1, k+1) for j in range(3)):
                break
            value = int(a[k])
            assert reduce_fraction(actual[index], n) == value
            tested += 1
            matched += value == reduce_fraction(expected, n)
        assert tested and (matched == tested) == (anchor == 2)
        print(exponent, n, prime, anchor, a[1], f"{matched}/{tested}",
              f"{full_ms:.4f}", f"{proth_us:.3f}")


def rough_control(predicted):
    """Cross-check all 32 actual entries modulo N by exact binomial recurrence."""
    d = 1 << 19
    n = 6*d + 1
    assert n % 727 == 0 and all(n % j for j in range(2, 727))
    anchor = int(fmpz.bin_uiui(3*d, d) % n)
    actual = odd_entries(anchor)
    assert anchor == 618677
    for k in (1, 63):
        value = sum((-1)**j*fmpz.bin_uiui(3*d, j*d+k) for j in range(3))
        assert 2*value % n == reduce_fraction(actual[k//2], n)
    matches = sum(reduce_fraction(x-y, n) == 0 for x, y in zip(actual, predicted))
    print("M=20 rough control, N, anchor, agreements", n, anchor, matches)


def digits(exponent):
    # The correction log(1 + 1/(3*2^M)) lies strictly between 0 and 2^-64.
    assert exponent > 64
    with ctx.workprec(128):
        lower = exponent*arb(2).log() + arb(3).log()
        low = (lower/arb(10).log()).floor().unique_fmpz()
        high = ((lower + arb(2)**-64)/arb(10).log()).floor().unique_fmpz()
        assert low is not None and high == low
        return int(low) + 1


def symbolic_residue(value, exponent):
    """Return (a,k,b) for the exact canonical residue (a+kN)/b."""
    a, b = value.numerator, value.denominator
    residue = (3*pow(2, exponent, b) + 1) % b
    k = -a*pow(residue, -1, b) % b
    assert (a+k*residue) % b == 0
    assert abs(a).bit_length() < exponent and (k > 0 or a >= 0)
    return a, k, b


def first_carry(exponent, q):
    """Lucas obstruction to C = binom(3D,D) at q, using only short residues."""
    for i in range(32):
        power = q**i
        low = pow(2, exponent-1, power*q)
        bottom, top = low//power, (3*low//power) % q
        if bottom > top:
            return i, bottom, top
    raise AssertionError("No carry seen in the first 32 digits")


def full_size(predicted):
    # Prime divisors of 1+3a² are 1 mod 6 for a even.
    exponents = (332_192_808, 332_192_850, 332_192_868)
    factors = {}
    for q in range(7, 1 << 20, 6):
        if not fmpz(q).is_prime():
            continue
        for exponent in exponents:
            if exponent not in factors and (3*pow(2, exponent, q)+1) % q == 0:
                factors[exponent] = q
    assert factors == {332_192_850: 785527, 332_192_868: 887989}
    zero_anchor = odd_entries(0)
    for exponent in exponents:
        start = process_time()
        compact = [symbolic_residue(value, exponent) for value in predicted]
        elapsed_ms = 1000*(process_time()-start)
        assert compact[0] == (-2, 3 if exponent % 4 == 0 else 4, 5)
        print("M, digits, samples, symbolic ms", exponent, digits(exponent),
              len(compact), round(elapsed_ms, 3))
        if exponent not in factors:
            print("survived through 2^20, prime status unknown")
            continue
        q = factors[exponent]
        assert q > 6*63 and (3*pow(2, exponent, q)+1) % q == 0
        carry = first_carry(exponent, q)
        # Lucas gives C=0 mod q. The C-dependent blocks vanish for the entire prefix.
        for i, actual in enumerate(zero_anchor):
            k = 2*i+1
            numerator = 2*int(fmpz.bin_uiui((q-1)//2, k) % q)
            assert reduce_fraction(actual, q) == numerator % q
        hits = sum(reduce_fraction(actual-guess, q) == 0
                   for actual, guess in zip(zero_anchor, predicted))
        assert reduce_fraction(zero_anchor[0], q) == q-1
        print("q, Lucas digit (index,D,3D), agreements mod q", q, carry, hits)


if __name__ == "__main__":
    predictions = odd_entries(2)
    rank_checks(predictions)
    scaled(predictions)
    rough_control(predictions)
    full_size(predictions)

"""Two binary projections of the shared carry decision for Mersenne inputs."""

from hashlib import sha256
from math import isqrt
from time import process_time

from flint import fmpz, nmod_poly

from principal_carry_screen import value
from principal_mersenne_sieve import FIRST, previous


def divide_binomial(bits, shift, degree):
    """Formal series division by 1+x^shift with a known quotient degree."""
    keep = (1 << (degree+1))-1
    quotient = bits & keep
    step = shift
    while step <= degree:
        quotient ^= (quotient << step) & keep
        step *= 2
    assert quotient ^ (quotient << shift) == bits
    return quotient


def gaussian(n, p):
    k = (n-1)//(2*p)
    assert n == 2*p*k+1
    polynomial = 1
    for j in range(1, k+1):
        polynomial ^= polynomial << (n-j)
    degree = k*(n-1-k)
    for j in range(k, 0, -1):
        polynomial = divide_binomial(polynomial, j, polynomial.bit_length()-1-j)
    assert polynomial.bit_length() == degree+1
    shift = k*(k+1)//2
    quotient = divide_binomial(polynomial, 1, degree-1)
    correction = quotient.bit_count() % 2
    if n == (1 << p)-1:
        assert correction == int(p % 4 == 3)
    terms = range(-shift % n, degree, n)
    bit = correction ^ (sum((quotient >> i) & 1 for i in terms) % 2)
    projected = 0
    shifted = polynomial << (shift % n)
    mask = (1 << n)-1
    while shifted:
        projected ^= shifted & mask
        shifted >>= n
    return projected, bit, len(terms)


def rows(n, p, cutoff):
    result = {1}
    for offset in (4, -p % 4):
        start = 1+2*p*offset
        for t in range(start, isqrt(n)+1, 8*p):
            if t < cutoff:
                continue
            result.add(t)
            high = n//t
            if high % (2*p) == 1 and high % 8 in (1, 7):
                result.add(high)
    return sorted(result)


def rational(n, indices):
    """Cancel all polynomial gcds before inverting the denominator."""
    x = nmod_poly([0, 1], 2)
    modulus = x**n+1
    numerator = denominator = x**0
    for j in indices:
        numerator *= x**j+x**n
        denominator *= x**j+1
    common = numerator.gcd(denominator)
    numerator, rem = divmod(numerator, common)
    assert not rem
    denominator, rem = divmod(denominator, common)
    assert not rem
    unit, inverse, _ = denominator.xgcd(modulus)
    assert unit == x**0
    result = (numerator*inverse) % modulus
    packed = sum(int(bit) << i for i, bit in enumerate(result))
    return packed, sum(map(int, result.coeffs()[1::2])) % 2


def reference(n):
    """Direct cyclic product giving a one at each primitive root."""
    vector = 1
    mask = (1 << n)-1
    for j in range(1, n):
        vector ^= ((vector << j) & mask) ^ (vector >> (n-j))
    return vector


def controls():
    cases = {(p, (1 << p)-1) for p in (3, 5, 7, 11)}
    for p in (3, 5, 7, 11, 13, 17, 19):
        primes = [q for q in range(1+2*p, 2300, 2*p)
                  if q % 8 in (1, 7) and fmpz(q).is_prime()]
        cases.update((p, q) for q in primes if q % 8 == 7 and q < 750)
        cases.update((p, q*r) for q in primes for r in primes
                     if q < r and q*r < 2300 and q*r % 8 == 7)
    screen = value(6)
    totals = [0, 0, 0, 0]
    for p, n in sorted(cases):
        expected = bool(fmpz(n).is_prime())
        if 64 < n <= 4096:
            assert (screen.gcd(n) == 1) == expected
            totals[3] += 1
        selected = rows(n, p, 2*p+1)
        first, bit, terms = gaussian(n, p)
        second, direct = rational(n, selected)
        assert first == second == reference(n)
        assert bit == direct == expected
        totals[expected] += 1
        totals[2] += len(selected)
        if n == (1 << p)-1:
            print("Mersenne p, index, folded terms, rows, bit",
                  p, (n-1)//(2*p), terms, selected, bit)
    print("composite, prime, total rows, shared-integer comparisons", totals)
    # This scalar detects prime powers in general. The Mersenne proof excludes them.
    assert gaussian(343, 3)[1] == rational(343, rows(343, 3, 7))[1] == 1


def witnesses():
    """Enough old-sieve survivors for the bound, even after the sparse exclusions."""
    reported = set(previous())
    found = []
    for p in range(FIRST, 335701274, 2):
        q = 16*p+1
        if p in reported or not fmpz(p).is_prime() or not fmpz(q).is_prime():
            continue
        if pow(2, p, q) != 1:
            continue
        if any(fmpz(2*b*p+1).is_prime() and pow(2, p, 2*b*p+1) == 1
               for b in range(1, 8)):
            continue
        assert pow(fmpz(2), p, q) == 1
        assert all(pow(fmpz(2), p, 2*b*p+1) != 1 for b in range(1, 8))
        found.append(p)
    assert len(found) == 56
    digest = sha256(b"".join(p.to_bytes(4, "little") for p in found))
    print("witness count, first, last, digest", len(found), found[0], found[-1],
          digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    started = process_time()
    controls()
    witnesses()
    print("CPU seconds", round(process_time()-started, 4))

"""Verify the small-offset valuation bounds for two generalized Fermat strips."""

from hashlib import sha256
from math import isqrt
from time import process_time

from gfn_aligned_supply import HIGH, LOW, N


BOUND = 128
OFFSETS = [j for j in range(-BOUND, BOUND+1) if j not in (-1, 0)]
ODD_PRIMES = [p for p in range(3, 2*BOUND, 2)
              if all(p % d for d in range(3, isqrt(p)+1, 2))]
FOURTH_LOW = 589_412_950_000
FOURTH_HIGH = 640_079_089_663


def newton_roots(p, modulus, fourth):
    """Double the precision of each unit root using x f'(x) = D C^n."""
    degree = 4*N if fourth else N
    by_value = {}
    for x in range(1, p):
        base = 4*x**4 if fourth else x
        by_value.setdefault(pow(base, N, p), []).append(x)
    result = []
    for j in OFFSETS:
        for first in by_value.get((-1-j) % p, []):
            x = first
            m = p
            while m < modulus:
                m = min(m*m, modulus)
                base = 4*x**4 if fourth else x
                value = pow(base, N, m)
                correction = (value+1+j) * pow(degree*value, -1, m)
                x = x*(1-correction) % m
            assert x % p == first
            result.append((j, x))
    return sorted(result)


def principal_roots(p, modulus, fourth):
    """Divide the target by a residue's power and invert D on 1+pZ."""
    degree = 1 << (23 if fourth else 21)
    scalar = pow(2, 1 << 22, modulus) if fourth else 1
    inverse = pow(degree, -1, modulus//p)
    result = []
    for r in range(1, p):
        value = scalar*pow(r, degree, modulus) % modulus
        first = (-1-value+BOUND) % p - BOUND
        for j in range(first, BOUND+1, p):
            if j in (-1, 0):
                continue
            ratio = (-1-j) * pow(value, -1, modulus) % modulus
            assert ratio % p == 1
            x = r*pow(ratio, inverse, modulus) % modulus
            assert x % p == r
            result.append((j, x))
    return sorted(result)


def small_check():
    cases = 0
    for fourth in (False, True):
        for p in (3, 5, 7, 11, 13):
            for k in (2, 3):
                modulus = p**k
                literal = []
                for x in range(1, modulus):
                    if x % p:
                        value = pow(4*x**4 if fourth else x, N, modulus)
                        literal.extend((j, x) for j in OFFSETS if (value+1+j) % modulus == 0)
                        cases += 1
                assert sorted(literal) == newton_roots(p, modulus, fourth)
                assert sorted(literal) == principal_roots(p, modulus, fourth)
    print("Small unit rows checked exhaustively", cases)


def verify_strip(fourth, low, high, bits, prime_cap):
    start = process_time()
    # For p | 2C the only contribution comes from the nonzero 1+j.
    assert max(abs(1+j) for j in OFFSETS) < 2**8
    small_part = 2**7
    max_bits = 0
    count = 0
    digest = sha256()
    for p in ODD_PRIMES:
        modulus = p
        k = 1
        while modulus < 1 << bits:
            modulus *= p
            k += 1
        assert p**(k-1) < 1 << bits <= modulus
        max_bits = max(max_bits, modulus.bit_length())
        # The same cap covers nonunits because p^v_p(1+j) <= 129.
        assert p**(k-1) > BOUND+1
        small_part *= p**(k-1)
        if p == 3:
            assert k-1 == prime_cap
        roots = newton_roots(p, modulus, fourth)
        assert roots == principal_roots(p, modulus, fourth)
        for j, x in roots:
            base = 4*x**4 if fourth else x
            assert (pow(base, N, modulus)+1+j) % modulus == 0
            first = low + (x-low) % modulus
            assert first > high, (fourth, p, j, k, first)
            digest.update(f"{p} {k} {j} {x}\n".encode("ascii"))
        count += len(roots)
    assert small_part < 1 << 11_000
    print("Fourth powers, unit roots, max modulus bits, small-part bits, v3 cap",
          fourth, count, max_bits, small_part.bit_length(), prime_cap)
    print("Root list SHA-256, CPU", digest.hexdigest(), process_time()-start)


def main():
    assert N == 1 << 21 and len(ODD_PRIMES) == 53 and len(OFFSETS) == 255
    assert (1 << 158) <= LOW <= HIGH < (1 << 159)
    assert (1 << 158) <= 4*FOURTH_LOW**4 < 4*FOURTH_HIGH**4 < (1 << 159)
    small_check()
    verify_strip(False, 1 << 158, (1 << 159)-1, 180, 113)
    verify_strip(True, FOURTH_LOW, FOURTH_HIGH, 50, 31)
    # Sum of the two weighted tails for an arbitrary fraction A/B.
    lower = 158*N - 11_001
    assert 2*127*159*N*9 < 288*8*lower
    assert 2*159*N//3 + 288 < 1 << 28
    print("Maximum full-height input weight strictly below", 2*159*N//3 + 288)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all arithmetic checks")
    main()

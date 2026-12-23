"""Independent divisor, field and Lucas U controls for the binary-step experiment."""

from collections import Counter
from math import gcd, isqrt

from cf_sieve import prime_quotients
from character import jacobi
from overlap_check import factor
from reciprocal_check import power
from structure import primes_through
from theta_check import field_check
from theta_decode import Field


ODD_PRIMES = primes_through(257)[1:]


def replay(n, k):
    """Use small-prime reciprocity, an independent U ladder and squared differences."""
    if n < 3 or not 0 < k < (1 << n)-1:
        raise ValueError("Outside the Lucas size bound")
    modulus = (k << n)-1
    for q in ODD_PRIMES:
        residue = (1-k*pow(2, n, q)) % q
        if residue == 0:
            return False
        if pow(residue, (q-1)//2, q) == q-1:
            p = 2*q-2
            break
    else:
        raise ArithmeticError("Outside the measured witness coverage")
    u, v = 0, 1
    for digit in bin(k)[2:]:
        even = u*(2*v-p*u) % modulus
        odd = (v*v-u*u) % modulus
        if digit == "1":
            u, v = odd, (p*odd-even) % modulus
        else:
            u, v = even, odd
    z = (p*p-4)*u*u % modulus
    for _ in range(n-3):
        z = z*(z+4) % modulus
    return z == modulus-2


def independent_counts():
    from dyadic import LIMIT, SMALL, corrections, low_counts, parameter, prove, scalar

    field = Field(12)
    z = field.generator(65)
    tags = [power(z, i, 12) for i in range(LIMIT)]
    primes = primes_through(isqrt(LIMIT << max(SMALL)))
    totals = Counter()
    for n in SMALL:
        table = low_counts(n, LIMIT)
        correction = corrections(n, LIMIT)
        screened = set()
        raw_value = masked_value = 0
        for k in range(1, LIMIT+1):
            value = (k << n)-1
            parts = factor(value, primes)
            prime = parts == [(value, 1)]
            expected = 1 << (len(parts)-1)
            missing = sum(value % d == 0 and gcd(d, value//d) == 1 for d in range(1, k))
            assert correction[k] == missing and table[k]+missing == expected
            assert expected % 2 == prime == prove(n, k) == replay(n, k)
            p = parameter(value)
            if p is not None:
                assert jacobi(p+2, value) == -1 and jacobi(p-2, value) == 1
                totals["parameters"] += 1
            if parts[0][0] > LIMIT:
                screened.add(k)
                assert missing == (k > 1)
                if prime:
                    masked_value ^= tags[k-1]
            if prime:
                raw_value ^= tags[k-1]
            totals["raw"] += 1
            totals["primes"] += prime
            totals["nontrivial missing"] += missing-(k > 1)
        masked = low_counts(n, LIMIT, screened)
        small = [int(k in screened and k > 1) for k in range(LIMIT+1)]
        assert scalar(field, z, table, correction) == raw_value
        assert scalar(field, z, masked, small) == masked_value == raw_value
        totals["masked"] += len(screened)
    print("complete arithmetic census", dict(totals))


def target_checks():
    from dyadic import B, N_BITS, ORDER

    counts, sums = prime_quotients(28)
    assert (counts[B], sums[B]) == (7_603_553, 494_848_669_845_962)
    assert counts[2*B]-counts[B] == 7_027_290
    assert sums[2*B]-sums[B] == 1_411_967_951_135_692
    rows = 146_137  # dyadic_sieve.c --band
    cuts = (N_BITS-59)-54+1
    dense_bytes = 7*rows**2*(cuts-1)
    print("masked cuts, dense bytes, seconds at 320 GB/s", cuts, dense_bytes,
          dense_bytes/(320*10**9))
    field_check()
    z = Field(56).generator(ORDER)
    factors = factor(ORDER, primes_through(isqrt(ORDER)))
    assert power(z, ORDER, 56) == 1
    assert all(power(z, ORDER//p, 56) != 1 for p, _ in factors)
    print("TF27 count and sum, circle factors", counts[B], sums[B], factors)


def masked_minors(widths, exponents):
    primes = primes_through(2 << max(widths))
    totals = Counter()
    for bits in widths:
        bound = 1 << bits
        for n in exponents:
            h = 1 << n
            allowed = set()
            for k in range(1, bound+1):
                powers = [e for _, e in factor(h*k, primes)]
                if len(powers) > 1 and gcd(*powers) == 1:
                    if all((h*k-1) % p for p in primes if p <= bound):
                        allowed.add(k)
            selected = []
            for p in primes:
                if not bound < p < 2*bound or p % 4 != 3:
                    continue
                k = pow(h, -1, p)
                if k in allowed and (h*k-1) % (p*p):
                    selected.append(((h*k-1)//p, p))
            totals["pairs"] += len(selected)
            for r in range(2*bits, n-2*bits-4):
                width = 1 << (r+2)
                assert 4*bound**2 <= width <= h//(8*bound**2)
                for d1, p in selected:
                    for d2, _ in selected:
                        d = d1 % width + (d2//width)*width
                        e = -pow(d, -1, h) % h
                        k = (d*e+1)//h
                        assert (k <= bound) == (d1 == d2)
                        if d1 == d2:
                            assert e == p and k in allowed and gcd(d, e) == 1
                        totals["entries"] += 1
                        totals["off diagonal"] += d1 != d2
    print("small masked census", dict(totals))
    return totals


if __name__ == "__main__":
    independent_counts()
    masked_minors(range(2, 5), range(15, 24))
    extended = masked_minors(range(5, 10), range(32, 81))
    assert extended["off diagonal"] >= 100
    target_checks()

"""Check the proper-edge parity criterion and its small binary field hash."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod
from time import process_time

from flint import fmpz, nmod_poly

from proth_eta_binary import EXPONENT, SIZES


LIMIT = (EXPONENT+28)//5
DEGREE = LIMIT-2
SURVIVORS = SIZES["full"]
WIDTH = 1 << 13
MODULUS = (1 << 64) | 0x1B
DEMO = 0xD9E8BDF15ACC0367


def v2(x):
    assert x > 0
    return (x & -x).bit_length()-1


def bucket(d, cap):
    """The low cap-1 bits of either proper divisor suffice."""
    width = min(cap-1, d.bit_length())
    low = d & ((1 << width)-1)
    if low % 4 == 3:
        low += 1
    else:
        low -= 1
    return cap if low == 0 else min(cap, 1+v2(low))


def field_product(x, y):
    value = 0
    while y:
        if y & 1:
            value ^= x
        y >>= 1
        x <<= 1
        if x >> 64:
            x ^= MODULUS
    return value


def powers(step, count, initial=1):
    result = [initial]
    for _ in range(1, count):
        result.append(field_product(result[-1], step))
    return result


def field_checks():
    def poly(word):
        return nmod_poly([(word >> i) & 1 for i in range(word.bit_length())], 2)

    modulus = poly(MODULUS)
    assert modulus.factor() == (1, [(modulus, 1)])
    low = powers(DEMO, WIDTH)
    step = field_product(low[-1], DEMO)
    high = powers(step, DEGREE//WIDTH+1)
    scale = 0xEB79A4918BC7F6B5
    projected = powers(step, DEGREE//WIDTH+1, scale)
    for e in (0, 1, 2, 60, WIDTH-1, WIDTH, WIDTH+1, DEGREE-1, DEGREE):
        i, j = divmod(e, WIDTH)
        result = field_product(high[i], low[j])
        assert poly(result) == pow(poly(DEMO), e, modulus)
        assert poly(field_product(projected[i], low[j])) == poly(scale)*poly(result) % modulus
    assert (len(low)+len(high))*8 == 130_424
    return low


def bound_checks():
    m = EXPONENT
    coarse = (m+27)//3
    assert coarse+1 == 110_730_945 and 2*coarse+3 < m
    assert 5*LIMIT == m+28 and LIMIT == 66_438_567
    assert 3*((m+27)//4)+2 < m
    # (3/4)(32/31)^2 < 4/5, used three times in the size argument.
    assert 15*32**2 < 16*31**2
    assert DEGREE < 1 << 26
    assert SURVIVORS*DEGREE*100_000_000 < 1956*(1 << 64)
    # When 8T³ divides pv²-1, even the smallest possible p exceeds the cap.
    cases = 0
    for s in range(5, 11):
        T = 1 << s
        for factor in range(1, T, 2):
            for sign in (-1, 1):
                v = factor*T+sign
                p = pow(v*v, -1, 8*T**3)
                assert p % (4*T) == 1+2*T
                assert 4*p*v*v >= 3*T**5
                cases += 1
    assert cases == 2016


def hash_budget():
    # Conservative presence bounds from proth_eta_binary.md.
    for method, bits, presence in (("compact", 27, 513_785), ("full", 25, 580_518)):
        count = SIZES[method]
        for width in (bits, 64):
            collision = Fraction(DEGREE, 1 << 64)
            if width < 64:
                collision += Fraction(1, 1 << width)
            expected = count*collision
            floor = Fraction(presence, 1_000_000)*(1-expected/2)
            assert floor > Fraction(1, 2)
            print(method, width, "bits,", (width*count+7)//8, "bytes,",
                  "alias bound", float(expected), "conditional floor", float(floor))


def small(low):
    counts = Counter()
    for m in range(3, 14, 2):
        for h in range(2, 1 << m, 3):
            n = 1+(h << m)
            bits = 0
            parity = 0
            hashed = 0
            for d in range(3, isqrt(n)+1, 2):
                if n % d:
                    continue
                a, b = d, n//d
                if a % 3 == 2:
                    a, b = b, a
                assert (a % 3, b % 3) == (1, 2)
                k = bucket(a, m)
                assert k == bucket(b, m) == min(m, v2(d*d-1))
                bits ^= a ^ b
                parity ^= 1 << (k-3)
                hashed ^= low[k-3]
                counts["edges"] += 1

            # Independently factor the input and find its distinguished prime.
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            prime = factors == [(n, 1)]
            half = prod(e+1 for p, e in factors)//2
            assert (parity.bit_count() & 1) == ((half-1) & 1)
            assert (parity == 0) == prime
            assert (hashed == 0) == prime  # Fixed seed for these controls only.
            assert (half % 2 == 1 and bits % (1 << m) == 0) == prime
            counts["inputs"] += 1
            counts["primes"] += prime
            if prime or half % 2 == 0:
                continue
            p, = [p for p, e in factors if e % 2]
            j = v2(p-1)
            assert 3 <= j < m and v2(bits) == j and v2(parity) == j-3
            counts["aliases"] += 1
            if sorted(e for _, e in factors) == [1, 2]:
                assert parity == 3 << (j-3)
                counts["single square"] += 1
    return counts


if __name__ == "__main__":
    start = process_time()
    bound_checks()
    table = field_checks()
    print("Toy progression", dict(small(table)))
    hash_budget()
    print("CPU seconds", round(process_time()-start, 3))

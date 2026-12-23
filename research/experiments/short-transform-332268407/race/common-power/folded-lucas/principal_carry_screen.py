"""A deterministic shared integer for screening every prime power through 2^b."""

from collections import Counter
from math import comb, gcd, lcm, prod
from statistics import median
from time import process_time

from flint import fmpz


def schedule(b):
    """Pairs of binary exponents in C(2^i,2^j), and a final shift for the prime two."""
    assert b >= 1
    indices = [(b, b-1)]
    t = 1
    while 2*t < b:
        indices.append((b-t, b-2*t))
        t *= 2
    return indices, b-t


def value(b):
    indices, shift = schedule(b)
    return prod(fmpz.bin_uiui(1 << i, 1 << j) for i, j in indices) << shift


def hanson(b):
    """Hanson's integer using an ordinary multinomial and a short final product."""
    x = 1 << b
    remaining = x
    denominator = 1
    parts = []
    while denominator+1 <= x:
        parts.append(x//(denominator+1))
        denominator *= denominator+1
    result = fmpz(1)
    for k in parts[:-1]:
        result *= fmpz.bin_uiui(remaining, k)
        remaining -= k
    assert 0 <= remaining-parts[-1] <= len(parts)
    return result*prod(range(parts[-1]+1, remaining+1))


def valuation(n, p):
    exponent = 0
    while n % p == 0:
        exponent += 1
        n //= p
    return exponent


def controls():
    counts = Counter()
    for b in range(1, 16):
        indices, shift = schedule(b)
        x = 1 << b
        terms = [comb(1 << i, 1 << j) for i, j in indices]
        scalar = prod(terms) << shift
        assert scalar == value(b) and valuation(scalar, 2) == b
        alternative = hanson(b)
        if b <= 12:
            full = lcm(*range(1, x+1))
            assert scalar % full == alternative % full == 0
        for d in range(2, x+1):
            first = next((idx for idx, (i, j) in enumerate(indices)
                          if pow(2, j, d) > pow(2, i, d)), None)
            assert (first is None) == ((1 << shift) % d == 0)
            counts["all moduli"] += 1
            assert scalar % d == 0
            if fmpz(d).is_prime():
                power = d
                depth = 0
                while power <= x:
                    power *= d
                    depth += 1
                assert valuation(scalar, d) >= depth and valuation(alternative, d) >= depth
                counts["prime valuations"] += 1
        for n in range(x+1, min(x*x, x+1024)+1):
            prime = bool(fmpz(n).is_prime())
            assert (gcd(scalar, n) == 1) == prime
            counts["prime" if prime else "composite"] += 1
    print(counts)


def threshold():
    # At 2^21 test the exact product against the full LCM from independent prime powers.
    from principal_factorial_screen import primes
    small, trial = primes()
    xs = [2]+list(map(int, small))+list(map(int, trial))
    ceiling = 1 << 21
    powers = []
    for p in xs:
        t = p
        while t*p <= ceiling:
            t *= p
        powers.append(t)
    lcm_value = prod(fmpz(prod(powers[i:i+512])) for i in range(0, len(powers), 512))
    assert value(21) % lcm_value == hanson(21) % lcm_value == 0
    assert prod(fmpz(prod(xs[i:i+512])) for i in range(0, len(xs), 512)) == fmpz.primorial_ui(ceiling)
    print("full prime powers", len(xs), "LCM bits", lcm_value.bit_length())


def benchmark():
    for b in (16, 19, 21):
        x = 1 << b
        def dyadic():
            return prod(fmpz.bin_uiui(1 << i, 1 << (i-1)) for i in range(1, b+1))

        def timing(function):
            durations = []
            for _ in range(5):
                start = process_time()
                result = function()
                durations.append(1000*(process_time()-start))
            return result, round(median(durations), 3)

        shared, ms = timing(lambda: value(b))
        old, old_ms = timing(dyadic)
        alternative, hanson_ms = timing(lambda: hanson(b))
        primorial, prime_ms = timing(lambda: fmpz.primorial_ui(x))
        assert shared % primorial == old % primorial == alternative % primorial == 0
        print("b,terms,bits,ms", b, len(schedule(b)[0]),
              [a.bit_length() for a in (shared, old, alternative, primorial)],
              [ms, old_ms, hanson_ms, prime_ms])


def targets():
    for b in (166_096_418, 166_096_454, 250_000_000):
        indices, shift = schedule(b)
        assert len(indices) == (b-1).bit_length() == 28
        assert 2*shift <= b
        print("target", b, "last pair", indices[-1], "shift", shift)
    # If 2^43 < D_6 < 2^44, then D_6^(2^i) <= D_{6+i} < (2 D_6)^(2^i).
    d = 1
    for _ in range(6):
        d *= d+1
    assert 1 << 43 < d < 1 << 44
    assert 45*2**21 < 166096418 < 166096454 < 43*2**22
    assert 45*2**22 < 250000000 < 43*2**23
    # Published prime q=2^e-1, and composite n=q^3 inside the joint bit range.
    # Compute the units-digit test for these particular indices without expanding q.
    e = 136_279_841
    b = 250_000_000
    assert b < 3*(e-1) and 3*e < 2*b
    hits = [(i, j) for i, j in schedule(b)[0] if j % e > i % e]
    assert hits == [(182_891_136, 115_782_272)]
    print("published divisor carry", hits)
    # A finite analogue with a directly computed shared integer.
    q = 8191
    assert q == 2**13-1 and fmpz(q).is_prime()
    terms = [fmpz.bin_uiui(1 << i, 1 << j) for i, j in schedule(21)[0]]
    assert [z % q == 0 for z in terms] == [j % 13 > i % 13 for i, j in schedule(21)[0]]
    assert value(21).gcd(q**3) > 1


if __name__ == "__main__":
    controls()
    threshold()
    benchmark()
    targets()

"""Check binomial roughness tests, local congruences and prize-scale bounds."""

from fractions import Fraction
from hashlib import sha256
from math import comb, gcd, lcm, prod
from random import Random

from flint import fmpz

from proth_eta import COUNT, EXPONENT
from proth_eta_band import LE
from proth_eta_band31 import DIGEST, FILE, LIVE, STOP


BLOCKS = 1 << 22
WIDTH = 200
SAMPLES = 10
MULTIPLIERS = 1 << 96


def signed_binomial(n, k):
    """Exact integer reference, restricted to the small examples."""
    value = comb(n-1, k)
    return -value if k % 2 else value


def shared_gcd(numbers, probes):
    modulus = prod(numbers)
    common = modulus
    for multiplier, k in probes:
        assert 0 <= k < modulus
        residue = signed_binomial(multiplier*modulus, k) % modulus
        common = gcd(common, residue-1)
    return common


def local_checks():
    blocks = repeated = steps = 0
    for n in range(3, 402, 2):
        values = [signed_binomial(n, k) for k in range(n)]
        for prime, e in fmpz(n).factor():
            p = int(prime)
            power = p**e
            short = [signed_binomial(n//p, j) % power for j in range(n//p)]
            for k, value in enumerate(values):
                assert value % power == short[k//p]
                blocks += 1
                repeated += e > 1
            for start in range(0, len(short), p):
                window = short[start:start+p]
                for h in range(1, len(window)):
                    pairs = sum(a == b == 1 for a, b in zip(window, window[h:]))
                    assert pairs <= h-1
                    steps += 1
    assert signed_binomial(49, 42) % 49 == 1  # H_6 vanishes modulo 7.
    print("Local reductions, repeated-prime checks, shift bounds", blocks, repeated, steps)


def multiplier_checks():
    tested = harmonic_zeros = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        for e in (1, 2, 3):
            n = p**e * 37
            harmonic = 0
            for j in range(1, p):
                harmonic = (harmonic+pow(j, -1, p)) % p
                # r=1,...,p includes the zero residue class.
                roots = sum(signed_binomial(r*n, j*p) % (p**e) == 1
                            for r in range(1, p+1))
                if e == 1:
                    assert 1 <= roots <= j
                else:
                    assert roots == (1 if harmonic else p)
                    harmonic_zeros += not harmonic
                tested += p
    print("Top multiplier cases and vanishing harmonic sums", tested, harmonic_zeros)


def shared_checks():
    rng = Random(332192807)
    for m in (11, 15, 19, 23, 27):
        numbers = [1+((2+3*t) << m) for t in range(16)]
        least = {n: min(int(p) for p, _ in fmpz(n).factor()) for n in numbers}
        active = [n for n in numbers if least[n] > 16]
        assert all(gcd(prod(active)//n, n) == 1 for n in active)
        bound = 128
        expected = [n for n in active if least[n] > bound]
        assert 0 < len(expected) < len(active)
        exact = shared_gcd(active, ((1, 1 << j) for j in range(5, 8)))
        assert [n for n in active if exact % n == 0] == expected
        probes = [(1, rng.randrange(bound)) for _ in range(SAMPLES)]
        probes.append((rng.randrange(1, MULTIPLIERS+1), bound))
        random_gcd = shared_gcd(active, probes)
        survivors = [n for n in active if random_gcd % n == 0]
        assert set(expected) <= set(survivors)
        print("Small m, active, rough, seeded survivors", m, len(active),
              len(expected), len(survivors))


def archived():
    """Compute the local prediction at known prime divisors, without huge binomials."""
    data = FILE.read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    records = len(data)//LE.size
    failures = [0]*5
    for i in range(1025):
        index = i*(records-1)//1024
        t, p = LE.unpack_from(data, index*LE.size)
        assert STOP//2 < p < STOP and fmpz(p).is_prime()
        n_mod = (1+(2+3*t)*pow(2, EXPONENT, p*p)) % (p*p)
        quotient, remainder = divmod(n_mod, p)
        assert quotient and not remainder
        for j in range(len(failures)):
            block = (STOP << j)//p
            # The lower index is below p, so n/p mod p suffices.
            value = signed_binomial(quotient, block) % p
            if j == 0:
                assert block == 1 and value == (1-quotient) % p
            failures[j] += value != 1
    assert failures[0] == 1025
    print("Predicted local rejections out of 1025, indices 2^31 to 2^35", failures)


def bounds():
    assert STOP == 2**31 and 2*BLOCKS < STOP and 3*COUNT < STOP
    a = Fraction(1, 100)-Fraction(1, BLOCKS)
    c = Fraction(1, WIDTH)+Fraction(1, BLOCKS)
    assert a > c and a*(a-c) > c*(WIDTH-1)*(WIDTH-2)/BLOCKS
    assert 22+2*BLOCKS < 10_000_000-22
    risk = LIVE*(Fraction(1, 100**SAMPLES)+Fraction(BLOCKS, MULTIPLIERS))
    assert risk < Fraction(1, 2**44)
    assert 2*166_096_418 > EXPONENT+28
    assert EXPONENT+1-166_096_418 > 2**27
    assert EXPONENT+1-20_000_000 > 2**28
    # Tiny controls for the harmonic numerator and central-binomial bounds.
    common = 1
    for n in range(1, 513):
        common = lcm(common, n)
        assert common <= 4**n
        if n % 2 == 0:
            assert common % comb(n, n//2) == 0
    print("Upper bound on batch miss probability", float(risk))
    print("Product bit-length range", LIVE*(EXPONENT+1)+1, LIVE*(EXPONENT+28))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    bounds()
    local_checks()
    multiplier_checks()
    shared_checks()
    archived()

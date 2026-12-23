"""Replay two shared short twists and check the root identity separately from its setup."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, gcd, prod
from random import Random
from time import process_time

from flint import arb, fmpz

from proth_eta import CLEAN, COUNT, DIGEST, EXPONENT, LIMIT, MASK, special_multipliers
from proth_eta_lambert import direct
from twist_all import MODULUS_BITS, bias_bound, twist_weight


BITS = 96
SECOND_CAP = 100_000
DEMO = 290096


def draw(rng, bits=BITS):
    """Reproducible proposals for the controls. The bound assumes independent true draws."""
    bound = 1 << bits
    while True:
        prime = rng.randrange(1, bound, 2)
        if fmpz(prime).is_prime() and rng.randrange(bits*bound//4) < twist_weight(prime, bits):
            assert prime > 3
            return prime


def enumerated_count(n, prime):
    # An independent choice via Euler's criterion modulo the small auxiliary prime.
    residue = pow(n, (prime-1)//2, prime)
    if residue == 0:
        return None
    assert residue in (1, prime-1)
    d = -prime if residue == 1 else -3*prime
    roots = sum((x*x-d) % n == 0 for x in range(1, n//2+1))
    return roots


def controls(primes):
    checks = nonunits = repeated = 0
    for n in range(17, 8192, 24):
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        for p in (5, 7, *primes):
            result = enumerated_count(n, p)
            if result is None:
                assert 1 < gcd(p, n) < n
                nonunits += 1
                continue
            assert result == direct(factors, p, True)
            assert (result == 1) == (len(factors) == 1)
            if fmpz(n).is_prime():
                assert result == 1
            repeated += any(e > 1 for _, e in factors)
            checks += 1
    print("Half-interval counts, gcd exits, repeated-factor checks", checks, nonunits, repeated)

    # A positive test of the 29-factor exception for both possible choices of d.
    for p in primes:
        for d in (-p, -3*p):
            def split(q):
                return fmpz(q).is_prime() and fmpz(d).jacobi(q) == 1

            first = next(q for q in range(17, 10000, 24) if split(q))
            rest = [q for q in range(73, 10000, 24) if split(q)][:28]
            n = first*prod(rest)
            assert len(rest) == 28 and n % 24 == 17
            assert fmpz(n).jacobi(p) == (1 if d == -p else -1)
            count = prod(1+int(fmpz(d).jacobi(q)) for q in [first, *rest])//2
            assert count == 1 << 28 and count % 29 == 1
    print("Planted 29-factor collisions", 2*len(primes))


def bounds():
    assert EXPONENT+28 < MODULUS_BITS
    assert next(i for i in range(1, 29) if pow(2, i, 29) == 1) == 28
    alpha = Fraction(1, 1 << 28) + bias_bound(BITS)
    expected = CLEAN*alpha
    collision = CLEAN*alpha**2
    overflow = expected/SECOND_CAP
    assert expected < Fraction("72.226") and collision < Fraction("0.000896")
    assert overflow < Fraction("0.000723")
    low, high = arb(149)/10**9, arb(151)/10**9
    mean = high*CLEAN
    error = mean**13/factorial(13)
    for j in range(2, 13):
        error += mean**j*comb(j, 2)/(factorial(j)*(LIMIT-j-1))
    found = 1-(1-low)**CLEAN-error
    loss = collision+overflow
    model = found-arb(loss.numerator)/loss.denominator
    cost = 1000+arb("4.5")*(CLEAN+SECOND_CAP)+2*2_256_001
    assert model > arb("0.57866") and cost < 365*86400
    print("GRH bounds per composite, expected extra composite calls, collisions, cap loss",
          *map(float, (alpha, expected, collision, overflow)))
    print("Modeled lower probability and conditional seconds", float(model), float(cost))


def replay(primes):
    raw = bytearray(MASK.read_bytes())
    assert len(raw) == COUNT//8 and sha256(raw).hexdigest() == DIGEST
    for t in special_multipliers():
        raw[t//8] ^= 1 << (t%8)
    start = process_time()
    a, b = primes
    p, q = fmpz(a), fmpz(b)
    h, k = pow(2, EXPONENT, a), pow(2, EXPONENT, b)
    counts = [0]*4
    flags = bytearray()
    for j, bits in enumerate(raw):
        while bits:
            bit = bits & -bits
            bits ^= bit
            t = 8*j+bit.bit_length()-1
            u = 2+3*t
            s = int(fmpz(1+u*h).jacobi(p))
            r = int(fmpz(1+u*k).jacobi(q))
            if not s or not r:
                raise AssertionError(("demo prime divides candidate", t))
            if len(flags) % 8192 == 0:
                for aux, sign in ((a, s), (b, r)):
                    delta = pow(2, EXPONENT, aux)
                    assert pow(1+u*delta, (aux-1)//2, aux) == sign % aux
            code = int(s < 0)+2*int(r < 0)
            counts[code] += 1
            flags.append(code)
    assert len(flags) == CLEAN
    assert sha256(flags).hexdigest() == "c75edb880bbeb5ce71214f8a9b0810a4cd68ff42da85c11c46edaa9644496bf4"
    print("Branch histogram", counts, "sha256", sha256(flags).hexdigest())
    print("Both branch choices for all labels, CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true", help="Compute the cheap branches on all clean labels")
    args = parser.parse_args()
    rng = Random(DEMO)
    demo_primes = draw(rng), draw(rng)
    print("Example auxiliary primes", demo_primes)
    bounds()
    controls(demo_primes)
    if args.full:
        replay(demo_primes)

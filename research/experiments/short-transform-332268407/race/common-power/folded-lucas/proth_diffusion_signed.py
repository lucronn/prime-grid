"""Test signed diffusion within a candidate and the cost of sampling its sign."""

from math import comb, gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_eta_lambert import symbol


VOTES = 255
TRIALS = 128


def full(n, z):
    return sum(symbol(s * (z * s * s - 1), n) for s in range(n))


def majority(p, z, rng):
    count = score = 0
    while count < VOTES:
        s = rng.randrange(p)
        vote = symbol(s * (z * s * s - 1), p)
        if vote:
            count += 1
            score += vote
    return 1 if score > 0 else -1


def probability(positive, total):
    # Exact integer counts for VOTES iid draws given a nonzero term.
    ways = sum(comb(VOTES, j) * positive**j * (total - positive)**(VOTES - j)
               for j in range(VOTES // 2 + 1, VOTES + 1))
    return ways / total**VOTES


def coset(p, base, trace, rng):
    support = p - 2 - symbol(base, p)
    expected = probability((support + abs(trace)) // 2, support)
    correct = 0
    for _ in range(TRIALS):
        t = rng.randrange(1, p)
        z = base * t * t % p
        prediction = majority(p, z, rng)
        correct += prediction * symbol(t, p) * trace > 0
    return expected, correct


def scaled():
    counts = {}
    seen = set()
    for m in (5, 7, 9, 11):
        cases = primes = 0
        for t in range(32):
            k = 2 + 3 * t
            if k >= 1 << m:
                break
            n = 1 + (k << m)
            if n in seen:
                continue
            seen.add(n)
            roots = sum((x * x + 1) % n == 0 for x in range(n))
            prime = pow(3, (n - 1) // 2, n) == n - 1
            assert prime == bool(fmpz(n).is_prime())
            assert roots % 4 == full(n, 1) % 4 == 2 * prime
            assert full(n, 3) % 4 == 0
            cases += 1
            primes += prime
        counts[m] = cases, primes
    print("Scaled modulus counts, primes", counts, flush=True)


def direct_checks():
    tested = primes = 0
    for n in range(17, 402, 24):
        a = full(n, 1)
        b = full(n, 3)
        prime = bool(fmpz(n).is_prime())
        if prime:
            assert a*a + b*b == 4*n and a*b != 0
            primes += 1
        for z in range(n):
            result = full(n, z)
            assert result % 4 == (a % 4 if symbol(z, n) == 1 else 0)
            if prime and z:
                base = 1 if symbol(z, n) == 1 else 3
                root = next(t for t in range(1, n) if base * t * t % n == z)
                reference = a if base == 1 else b
                assert result == reference * symbol(root, n)
            tested += 1
    print("All z checks, prime moduli", tested, primes, flush=True)


def sample_checks():
    rng = Random(20261221)
    for m in (5, 7, 9, 11, 13, 15):
        # First prime in this progression. Give the scorer the exact orientation.
        p = next(1 + (k << m) for k in range(5, 1 << m, 6)
                 if fmpz(1 + (k << m)).is_prime())
        a, b = full(p, 1), full(p, 3)
        assert a*a + b*b == 4*p and gcd(b, p) == 1
        assert (pow(a * pow(b, -1, p), 2, p) + 1) % p == 0
        first = coset(p, 1, a, rng)
        second = coset(p, 3, b, rng)
        print("Prime and traces", p, a, b, "expected accuracy",
              round((first[0] + second[0])/2, 6),
              "observed", first[1] + second[1], "/", 2 * TRIALS, flush=True)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_checks()
    sample_checks()
    scaled()
    print("CPU seconds", round(process_time() - start, 3))

"""Small factorizations, untrusted seeds, two independent generators and scale checks."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path
import json

from flint import ctx, fmpz

from mixed_suffix import check, generate, plan, verify
from suffix import schedule


def factor(n):
    factors = [(int(q), e) for q, e in fmpz(n).factor()]
    assert all(fmpz(q).is_prime() for q, _ in factors)
    assert prod(q**e for q, e in factors) == n
    return factors


def divisors(n):
    values = [1]
    for q, e in factor(n):
        values = [d*q**i for d in values for i in range(e+1)]
    return sorted(values)[1:-1]


def divisor_check():
    counts = Counter()
    for h in range(3, 256, 2):
        # Direct minimization, independently of the exponent formula.
        u = next(i for i in range(1, h+1) if i**3 % h == 0)
        for m in range(4, 25):
            for sign in (1, -1):
                spec = plan(h, m, sign)
                assert spec.odd == u
                size = u << spec.bits
                n = (h << m) + sign
                ds = divisors(n)
                exceptional = any(d % size == 1 or (sign == -1 and d % size == size-1)
                                  for d in ds)
                assert exceptional == spec.excluded, (h, m, sign, ds)
                counts["inputs"] += 1
                counts["proper divisors"] += len(ds)
                counts["exceptional inputs"] += exceptional
    print("Dyadic divisor controls", dict(counts))


def other_bases():
    counts = Counter()
    for base in range(3, 13):
        for h in range(2, 32):
            if gcd(h, base) > 1:
                continue
            u = next(i for i in range(2, h+1) if h % i == 0 and i**3 > h and i**3 % h == 0)
            for m in range(4, 12):
                size = u*base**(m//4+1)
                core = h*base**m
                for sign in (1, -1):
                    if sign == -1 and isqrt(core)**2 == core:
                        continue
                    ds = divisors(core+sign)
                    assert all(d % size != 1 and (sign == 1 or d % size != size-1) for d in ds)
                    counts["inputs"] += 1
                    counts["proper divisors"] += len(ds)
    print("Other bases, strict odd-part inequality", dict(counts))


def quadratic_power(z, exponent, n):
    """Return (constant, linear) for X**exponent in Z/n[X]/(X²−zX+1)."""
    a, b = 1, 0
    for digit in bin(exponent)[2:]:
        a, b = (a*a-b*b) % n, (2*a*b+z*b*b) % n
        if digit == "1":
            a, b = -b % n, (a+z*b) % n
    return a, b


def independent_checks(h, m, sign, seed):
    n = (h << m) + sign
    order = h << (m//4 + 1)

    def test(exponent):
        if sign == 1:
            return (pow(seed, exponent, n)+1) % n
        constant, linear = quadratic_power(seed, exponent//2, n)
        return (2*constant+seed*linear) % n

    half = order//2
    binary = test(half) == 0
    odd = all(gcd(n, test(half//p**(e-(e-1)//3))) == 1 for p, e in factor(h))
    return binary, odd


def adversarial():
    # Each tuple is a composite with a seed meeting every order requirement.
    cases = [(343, 6, 1, 8441), (274625, 31, 1, 79921574672867),
             (27, 6, -1, 1171), (3375, 23, -1, 18210733124), (81, 6, -1, 3786)]
    for row in cases:
        h, m, sign, seed = row
        n = (h << m) + sign
        assert len(factor(n)) == 2
        assert independent_checks(*row) == (True, True)
        assert plan(h, m, sign).excluded and not verify(*row)
    for row in ((9, 4, 1, 12), (7, 4, -1, 0)):
        assert independent_checks(*row) == (True, False)
        assert not plan(*row[:3]).excluded and not verify(*row)
    for row in ((1, 4, 1, 0), (2, 4, 1, 0), (5, 3, 1, 0), (5, 4, 0, 0),
                (5, 4, -1, -1), (5, 4, -1, 79), (5, 4, 1, 81), (5, 4, 1, 1.0)):
        try:
            verify(*row)
        except ValueError:
            continue
        raise AssertionError(row)
    print("5 guarded composites, 2 failures of binary-only checks, 8 input errors")


def every_seed():
    counts = Counter()
    for h in range(3, 32, 2):
        for m in range(4, 8):
            for sign in (1, -1):
                n = (h << m) + sign
                prime = bool(fmpz(n).is_prime())
                total = sum(verify(h, m, sign, z) for z in range(n))
                # Count the eligible elements in the cyclic group or inverse pairs.
                expected = 0
                if prime:
                    count = 1 << (m//4)
                    for p, e in factor(h):
                        count *= p**e-p**((e-1)//3)
                    expected = count if sign == 1 else count//2
                assert total == expected, (h, m, sign, total, expected)
                counts["inputs"] += 1
                counts["seeds"] += n
                counts["accepted"] += total
                counts["primes"] += prime
    print("Exhaustive", dict(counts))


def generator_check():
    for sign in (1, -1):
        counts = Counter()
        for m in (*range(96, 240), 256, 384, 512):
            for h in range(3, 256, 2):
                n = (h << m) + sign
                if n % 24 != (17 if sign == 1 else 7):
                    continue
                cert = generate(h, m, sign)
                prime = bool(fmpz(n).is_prime())
                assert (cert is not None) == prime, (h, m, sign)
                counts["tested"] += 1
                if not prime:
                    continue
                assert check(h, m, sign, cert)
                counts["primes"] += 1
                counts["mixed" if cert.mixed else "fallback"] += 1
                s = m//4+1 if cert.mixed else schedule(m, h.bit_length()).order_bits
                exponent = (1 if cert.mixed else h) << (m-s)
                if sign == 1:
                    expected = pow(3, exponent, n)
                else:
                    a, b = quadratic_power(4, exponent, n)
                    expected = (2*a+4*b) % n
                assert expected == cert.seed
                if cert.mixed:
                    assert all(independent_checks(h, m, sign, cert.seed))
        assert counts["mixed"] > 0 and counts["fallback"] > 0
        print("Independent generator", sign, dict(counts))

    counts = Counter()
    for m in range(4, 13):
        for h in range(3, min(255, (1 << m)-2), 2):
            for sign in (1, -1):
                n = (h << m) + sign
                if n % 24 != (17 if sign == 1 else 7):
                    continue
                cert = generate(h, m, sign)
                assert (cert is not None) == bool(fmpz(n).is_prime())
                counts["tested"] += 1
                if cert:
                    assert check(h, m, sign, cert)
                    counts["mixed" if cert.mixed else "full"] += 1
    assert counts["full"] > 0
    print("Small producers without a binary schedule", dict(counts))


def scale():
    exponent = 332_192_807
    bounds = []
    for a in range(27):
        m = exponent+a
        bits = 28-a
        if bits < 3:  # h is odd, greater than one, coprime to 3.
            continue
        bounds.append((m//4, schedule(m, bits).order_bits-1))
    old = max(y for x, y in bounds)
    new = max(x for x, y in bounds)
    # An initial full power plus one short probe per distinct odd prime.
    assert prod((5, 7, 11, 13, 17, 19, 23, 29)) > 2**28
    extras = 8*(2*27)+7
    seconds = json.loads(Path(__file__).with_name("shift_budget.json").read_bytes())
    full = seconds["result"]["seconds_per_proof_slot"]
    unit = Fraction(full, 332_268_407)
    print("Binary maximum, mixed range, extra modular products, plus one gcd",
          old, min(x for x, y in bounds), new, extras)
    print("At the projected rate, seconds for binary and mixed including product allowance",
          float(unit*old), float(unit*(new+extras)))
    # Full production plus one fallback verification. Keep a separate setup reserve.
    budget = 365*86400-1000-full-unit*old
    print("Screening seconds before unpriced overhead", float(budget),
          "per eligible label", float(budget/5_262_516))
    print("Minus schedule", schedule(332_192_808, 31).order_bits-2, 332_192_808//4-1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    divisor_check()
    other_bases()
    adversarial()
    every_seed()
    generator_check()
    scale()

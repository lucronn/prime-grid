"""Enumerate and trial-factor generalized Fermat numbers N = B^(2^24)+1.

Write B=2^a*d with d odd. For d<2^a, N is a Proth number with
N-1 = 2^(aL)*d^L, L=2^24. If 3 does not divide B then N=5 mod 12,
so primality implies 3^((N-1)/2)=-1 mod N. Conversely this equality
forces 2^(aL) to divide the order of 3 at every prime divisor q of N.
Thus q>=2^(aL)+1>sqrt(N) and N is prime.

For trial division, ord_q(B)=2L exactly, hence q=2L*k+1. The sorted
sieve retains every prime in that progression below the stated cutoff.
A survivor is only a candidate for a later Proth test.
"""
import argparse
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import gcd, isqrt, prod
import os
from pathlib import Path


L = 1 << 24
MIN_DIGITS = 100_000_000
Q_BITS = 42
PRIMES = (4_194_304_001, 3_892_314_113)
SLACK = 16
MAX_B = 2 * (isqrt((prod(PRIMES) - 1) // (2 * L)) - SLACK)
OUT = Path(__file__).with_name("family.json")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digits(B):
    # B^L+1 cannot be a power of ten for even B. For odd B at the
    # lower boundary, B^L+1=2 mod 4 rules out such a power as well.
    with localcontext() as ctx:
        ctx.prec = 60
        log = Decimal(B).log10()
        # Decimal.log10 is correctly rounded. Widen both ends further
        # after multiplication before taking the integer part.
        low = (log.next_minus() * L).next_minus()
        high = (log.next_plus() * L).next_plus()
        require(int(low) == int(high), "ambiguous digit count")
        return int(low) + 1


def minimum_base():
    lo, hi = 2, MAX_B
    require(digits(lo) < MIN_DIGITS <= digits(hi), "threshold outside CRT range")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if digits(mid) >= MIN_DIGITS:
            hi = mid
        else:
            lo = mid
    return hi


def split(B):
    """If B is an odd power, return b,e with B=b^e, so b^L+1 divides N."""
    a = (B & -B).bit_length() - 1
    d = B >> a
    exponent = a
    p = 3
    while p * p <= d:
        if d % p == 0:
            count = 0
            while d % p == 0:
                d //= p
                count += 1
            exponent = gcd(exponent, count)
        p += 2
    if d > 1:
        return None
    exponent //= exponent & -exponent
    if exponent == 1:
        return None
    lo, hi = 1, 1 << ((B.bit_length() + exponent - 1) // exponent)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**exponent < B:
            lo = mid
        else:
            hi = mid
    require(hi**exponent == B and exponent % 2 == 1, "invalid algebraic split")
    return {"B": B, "root": hi, "exponent": exponent}


def candidates():
    first = minimum_base()
    require(1 << 19 < first < 1 << 20, "recheck minimum power of two")
    # d<2^a requires B<2^(2a), so a>=10 throughout this range.
    for B in range(first + (-first) % 1024, MAX_B + 1, 1024):
        power = B & -B
        if B % 3 and B < power**2:
            yield B


def family():
    return [dict(B=B, a=(B & -B).bit_length() - 1, odd=B // (B & -B),
                 digits=digits(B), base=3, proth=True)
            for B in candidates() if split(B) is None]


def factor_test(B, q):
    return q > 1 and pow(B, L, q) == q - 1


def prime_progression(bits):
    """Exact Eratosthenes sieve of q=2L*k+1 up to 2^bits (exclusive)."""
    limit = 1 << bits
    root = isqrt(limit - 1)
    require(root < 2 * L + 1, "sieve could cross off a prime equal to itself")
    primes = bytearray(b"\x01") * (root + 1)
    for p in range(2, isqrt(root) + 1):
        if primes[p]:
            primes[p*p::p] = bytes(len(range(p*p, root + 1, p)))
    stop = (limit - 2) // (2 * L) + 1
    keep = bytearray(b"\x01") * stop
    for p in range(3, root + 1, 2):
        if primes[p]:
            start = -pow(2 * L, -1, p) % p
            keep[start::p] = bytes(len(range(start, stop, p)))
    return [2 * L * k + 1 for k in range(1, stop) if keep[k]]


def carry_bounds(B):
    # One raw coefficient has L signed products. Split it at B.
    # The next split can multiply the whole low+incoming sum by 3.
    # One more split leaves an extra carry that fits the slack.
    half = B // 2
    maximum = L * (half + SLACK)**2
    c1 = (maximum + half) // B
    scaled = 3 * (half + c1)
    c2 = (scaled + half) // B
    c3 = (B + c2) // B
    require(2 * maximum < prod(PRIMES), "insufficient centered CRT range")
    require(maximum + half < 1 << 63 and scaled + half < 1 << 63,
            "signed carry overflow")
    require(c2 < 1 << 31 and c3 <= SLACK, "insufficient last carry space")
    return dict(maximum=str(maximum), first=c1, second=c2, third=c3)


def controls():
    for p in PRIMES:
        require((p - 1) % (2 * L) == 0 and
                all(p % j for j in range(3, isqrt(p) + 1, 2)), "bad NTT prime")
    require(2 * L * ((MAX_B + 2) // 2 + SLACK)**2 >= prod(PRIMES),
            "radix cap is not maximal")
    examples = []
    for B in (2, 4, 8, 16, 40, 56, 80):
        for n in (2, 4, 8) if B <= 16 else (2, 4):
            N = B**n + 1
            factor = next((q for q in range(3, isqrt(N) + 1, 2) if N % q == 0), None)
            a = (B & -B).bit_length() - 1
            F = 1 << (a * n)
            require(N % 12 == 5 and (N - 1) // F < F, "invalid control family")
            x = 3
            for bit in bin((B >> a)**n)[3:]:
                x = x * x % N
                if bit == "1":
                    x = x * 3 % N
            for _ in range(a * n - 1):
                x = x * x % N
            require(x == pow(3, (N - 1) // 2, N) and
                    (x == N - 1) == (factor is None), "Proth control failed")
            if factor is not None:
                require((factor - 1) % (2 * n) == 0, "order control failed")
            examples.append(dict(B=B, length=n, N=N, residue=x, first_divisor=factor))
    require(any(r["first_divisor"] for r in examples) and
            any(r["first_divisor"] is None for r in examples), "missing controls")
    return examples


def record():
    checks = controls()
    bases = family()
    excluded = [s for B in candidates() if (s := split(B)) is not None]
    rows = [r["B"] for r in bases]
    require(rows and len(set(rows)) == len(rows), "bad candidate list")
    bounds = [carry_bounds(B) for B in rows]
    require(all(r["digits"] >= MIN_DIGITS and r["odd"] < 1 << r["a"] and
                r["odd"] * (1 << r["a"]) == r["B"] for r in bases),
            "candidate verification failed")
    primes = prime_progression(Q_BITS)
    factors, survivors = {}, []
    powers = 0
    for B in rows:
        for q in primes:
            powers += 1
            if factor_test(B, q):
                # Verify the hit via the preceding half-power.
                root = pow(B, L // 2, q)
                require((root * root + 1) % q == 0 and q < 1 << Q_BITS,
                        "invalid factor")
                factors[str(B)] = q
                break
        else:
            survivors.append(B)
    require(factors and survivors and len(factors) + len(survivors) == len(rows),
            "incomplete screen")
    return dict(length=L, threshold_digits=MIN_DIGITS, minimum_B=minimum_base(),
                maximum_even_B=MAX_B, ntt_primes=PRIMES, digit_slack=SLACK,
                maximum_carry={k: max(r[k] for r in bounds) for k in ("first", "second", "third")},
                controls=checks, algebraic_splits=excluded, candidates=bases,
                upper_bits=Q_BITS, prime_count=len(primes), powers=powers,
                factors=factors, survivors=survivors,
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", "--audit-only", action="store_true",
                        help="recompute the complete screen and compare without writing")
    args = parser.parse_args()
    os.nice(18)
    data = record()
    encoded = json.dumps(data, indent=2) + "\n"
    if args.audit:
        require(OUT.read_text() == encoded, "record differs from the current screen")
    else:
        OUT.write_text(encoded)
    print("Verified" if args.audit else "Recorded", len(data["candidates"]), "candidates,",
          len(data["factors"]), "with divisors,", len(data["survivors"]), "survivors,",
          data["powers"], "powers. First survivors", data["survivors"][:10])


if __name__ == "__main__":
    main()

"""Exact CPU counts and historical divisor controls for the 70-bit P−1 complement."""

import csv
import gzip
import json
import re
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path

P = 1_000_000_007
B1 = 11_000_000
B2 = 2_800_010_640
WHEEL = 4620
BLOCK = 8192
HISTORY = Path(__file__).resolve().parents[4] / "prime-candidate-shortcut/20261215"


def interval(low, high):
    """Inclusive k endpoints for low <= 2 P k + 1 < high."""
    return (low - 2) // (2 * P) + 1, (high - 2) // (2 * P)


def primes_through(limit):
    sieve = bytearray([1]) * (limit + 1)
    for d in range(2, isqrt(limit) + 1):
        if sieve[d]:
            sieve[d*d::d] = bytes(1 + (limit - d*d) // d)
    return (n for n in range(2, limit + 1) if sieve[n])


def multiples(step, low, high):
    start, end = (low - 1) // step + 1, high // step
    count = end - start + 1
    return count, step * (start + end) * count // 2


def add(stats, key, count, total):
    if count:
        row = stats.setdefault(key, dict(count=0, sum_k=0))
        row["count"] += count
        row["sum_k"] += total


def exceptions(first, last):
    # A multiplier below B1² cannot contain two different prime powers >B1
    # from different primes. The first excessive exponent and the actual
    # valuation can differ when the same prime divides the multiplier again.
    assert last < B1**2
    by_exponent, valuations, bands = {}, {}, {}
    ranges = [interval(i << 67, (i + 1) << 67) for i in range(4, 8)]
    for prime in primes_through(isqrt(last)):
        power = prime * prime
        exponent = 2
        while power <= B1:
            power *= prime
            exponent += 1
        count, total = multiples(power, first, last)
        if not count:
            continue
        add(by_exponent, exponent, count, total)
        for low, high in ranges:
            add(bands, (low, high), *multiples(power, low, high))
        while count:
            power *= prime
            nested, subtotal = multiples(power, first, last)
            add(valuations, exponent, count - nested, total - subtotal)
            count, total = nested, subtotal
            exponent += 1

    def totals(stats):
        return tuple(sum(row[field] for row in stats.values()) for field in ("count", "sum_k"))

    assert totals(by_exponent) == totals(valuations) == totals(bands)
    count, total = totals(by_exponent)
    return dict(powmod_count=count, sum_k=total,
                by_exponent={a: row["count"] for a, row in sorted(by_exponent.items())},
                sum_by_exponent={a: row["sum_k"] for a, row in sorted(by_exponent.items())},
                by_exact_multiplicity=dict(sorted(valuations.items())),
                by_range=[dict(first_k=lo, last_k=hi, **bands[lo, hi]) for lo, hi in ranges])


def paired(first, last):
    # Count all admissible (m,r) pairs, including composite r and repeated k.
    # Adding WHEEL to r preserves q mod 8 because 2*WHEEL is divisible by 8.
    residues = [r for r in range(WHEEL) if gcd(r, WHEEL) == 1]
    positions = blocks = 0
    max_m = last // (B2 + 1)
    for m in range(1, max_m + 1):
        low = max(B2 + 1, (first + m - 1) // m)
        high = last // m
        for r in residues:
            q = 2 * P * m * r + 1
            if q % 8 in (1, 7) and gcd(q, WHEEL) == 1:
                count = (high - r) // WHEEL - (low - 1 - r) // WHEEL
                positions += count
                blocks += (count + BLOCK - 1) // BLOCK
    return dict(max_m=max_m, positions=positions, block_width=BLOCK, blocks=blocks)


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def controls():
    history = json.loads((HISTORY / "deep-screen.json").read_bytes())
    factors = set()
    for report in history["sources"]:
        raw = gzip.decompress((HISTORY / report["file"]).read_bytes())
        assert sha256(raw).hexdigest() == report["sha256"]
        data = re.search(r"<pre [^>]+>(.*?)</pre>", raw.decode(), re.S)[1]
        for row in csv.DictReader(data.strip().splitlines()):
            factors.add((int(row["Exponent"]), int(row["Factor"])))
    assert len(factors) == history["verified_factors"]
    matches = []
    for p, q in sorted(factors):
        if q.bit_length() not in (69,70):
            continue
        k, rem = divmod(q - 1, 2 * p)
        assert rem == 0 and pow(2, p, q) == 1
        for m in range(1, k // (B2 + 1) + 1):
            r, rem = divmod(k, m)
            if rem or not is_prime(r):
                continue
            assert r > B2 and gcd(q * r, WHEEL) == 1 and q % 8 in (1, 7)
            # Pocklington certificate for q using the known part p*r of q−1.
            assert is_prime(p) and p != r and (p * r)**2 > q
            assert pow(3, q - 1, q) == 1
            for f in (p, r):
                assert gcd(pow(3, (q - 1) // f, q) - 1, q) == 1
            matches.append(dict(p=p, q=str(q), k=k, m=m, r=r, q_mod_8=q % 8))
    assert {entry["q_mod_8"] for entry in matches} == {1, 7}
    return sorted(matches, key=lambda row:int(row['q']).bit_length())


def verify():
    first, last = interval(1 << 69, 1 << 70)
    assert 2 * P * (first - 1) + 1 < 1 << 69 <= 2 * P * first + 1
    assert 2 * P * last + 1 < 1 << 70 <= 2 * P * (last + 1) + 1
    return dict(p=P, b1=B1, b2=B2, first_k=first, last_k=last, raw_k=last - first + 1,
                exceptions=exceptions(first, last), paired=paired(first, last),
                pocklington_base=3, controls=controls())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps(verify(), indent=2))

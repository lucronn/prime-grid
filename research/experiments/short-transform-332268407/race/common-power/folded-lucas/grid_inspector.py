"""Check every prime exponent in the inspector neighborhood and its known status."""

import csv
import resource
from collections import Counter
from math import expm1, fsum, log1p
from pathlib import Path
from time import process_time

from flint import fmpz
from gmpy2 import powmod

from grid_inspector_effort import GAMMA, refreshed

P = 334_424_399
RADIUS = 8192
LIMIT = 25_000
BOUND = 1 << 44
DATA = Path(__file__).with_suffix(".csv")


def records():
    exponents = [p for p in range(P - RADIUS, P + RADIUS + 1, 2) if fmpz(p).is_prime()]
    factors, free = {}, {}
    with DATA.open() as stream:
        for expected, row in zip(exponents, csv.DictReader(stream), strict=True):
            p = int(row["p"])
            assert p == expected
            if row["trial_bits"]:
                assert not row["divisors"]
                free[p] = int(row["trial_bits"])
                continue
            values = [int(s) for s in row["divisors"].split()]
            assert values and values == sorted(set(values))
            factors[p] = values
    return exponents, factors, free


def verify_archive(factors):
    for p, values in factors.items():
        for q in values:
            assert q % (2 * p) == 1 and q % 8 in (1, 7)
            assert 1 < q and q.bit_length() < p
            assert pow(2, p, q) == 1
    assert all(fmpz(q).is_prime() for group in factors.values() for q in group)


def local(exponents):
    # A Mersenne prime divisor is 1 modulo 2p and +/-1 modulo 8.
    # Check even composite trial values, then compare with the archive.
    results = {}
    for p in exponents:
        stop = (BOUND - 1) // (2 * p)
        odd = 1 if p % 4 == 3 else 3
        hits = []
        for start in (odd, 4):
            for k in range(start, stop + 1, 4):
                q = 2 * k * p + 1
                if powmod(2, p, q) == 1:
                    hits.append(q)
        if hits:
            results[p] = sorted(hits)
    return results


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
    exponents, factors, free = records()
    assert (len(exponents), len(factors), len(free)) == (859, 538, 321)
    assert sum(map(len, factors.values())) == 762
    assert Counter(free.values()) == {76: 317, 77: 4}
    global_free = {}
    for name in ("tf77.csv", "rows334200000.csv"):
        raw = refreshed(name).partition(b"\r\n\r\n")[0]
        for row in csv.DictReader(raw.decode().splitlines()):
            p = int(row["Exponent"])
            if abs(p - P) <= RADIUS:
                global_free[p] = int(row["TF"])
    assert free == global_free
    start = process_time()
    verify_archive(factors)
    elapsed = process_time()
    complete = local(exponents)
    end = process_time()
    small = {
        p: [q for q in values if q < BOUND]
        for p, values in factors.items()
        if values[0] < BOUND
    }
    assert complete == small
    early = {p for p, values in complete.items() if values[0] <= 2 * LIMIT * p + 1}
    assert len(early) == 291 and set(complete) - early == {P}
    assert complete[P] == [17_055_644_349_001] == [2 * P * 25_500 + 1]
    assert (BOUND - 1) // (2 * P) == 26_302
    assert len(factors.keys() - early) == 247
    print(
        "All, initial, beyond cutoff, free",
        len(exponents),
        len(early),
        len(factors) - len(early),
        len(free),
    )
    print(
        "CPU seconds for verifying all records and checking through 44 bits",
        elapsed - start,
        end - elapsed,
    )
    print("Nearest free exponents", sorted(free, key=lambda p: abs(p - P))[:4])
    print(
        "Modeled probability across 321",
        -expm1(fsum(log1p(-(bits - 1) / (GAMMA * p)) for p, bits in free.items())),
    )
    for tag, subset in [
        ("mod 30", lambda p: p % 30 == 29),
        ("all three", lambda p: p % 60 == 59),
    ]:
        print(
            tag,
            sum(map(subset, exponents)),
            sum(map(subset, early)),
            sum(map(subset, free)),
        )


if __name__ == "__main__":
    main()

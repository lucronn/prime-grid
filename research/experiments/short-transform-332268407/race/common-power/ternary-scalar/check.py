"""Scalar controls and finite-horizon binary transfer bounds."""
from math import comb, gcd, isqrt, lcm
from pathlib import Path
import json
import sys


def smallest_factor(n):
    return next((q for q in range(3, isqrt(n) + 1, 2) if n % q == 0), n)


def divisor_count(n):
    count = 1
    while n != 1:
        q = smallest_factor(n)
        e = 0
        while n % q == 0:
            n //= q
            e += 1
        count *= e + 1
    return count


def repunits():
    tested = 0
    for n in range(9, 1024, 2):
        ell = smallest_factor(n)
        if ell == n:
            continue
        d = n // ell
        r = (ell - 1) // 2
        assert d >= ell
        x = 1 << d
        cofactor = (2**n - 1) // (x - 1)
        assert gcd(cofactor, x - 1) == 1
        base = sum(comb(2*j, j) << (d * (r - j) - 2*j) for j in range(r))
        assert base**2 < cofactor < (base + 1)**2
        tested += 1
    return tested


def controls():
    states = [(0, 1, 1)]
    sequence = []
    for h in range(1, 16):
        states = [(2*z, x + s*y, x - 3*s*y) for x, y, z in states for s in (-1, 1)]
        p = 2*h + 3
        bit = sum(abs(x + z) == 1 for x, y, z in states) % 2
        assert bit == divisor_count(2**p - 1) // 2 % 2
        assert not bit or smallest_factor(p) == p
        sequence.append(bit)
    # Exhaustively test all binary recurrences in ascending degree.
    for d in range(1, len(sequence) + 1):
        for mask in range(1 << d):
            if all(sequence[i] == sum(sequence[i - 1 - j] for j in range(d)
                                      if mask >> j & 1) % 2 for i in range(d, len(sequence))):
                return dict(sequence=sequence, shortest_degree=d, connection_mask=mask)
    raise AssertionError("no recurrence")


def order(q):
    return next(j for j in range(1, q) if pow(2, j, q) == 1)


def bound(last_exponent, cutoff, chosen, witness):
    horizon = (last_exponent - 3) // 2
    assert last_exponent == 2*horizon + 3
    primes = [q for q in range(3, cutoff + 1, 2) if smallest_factor(q) == q]
    assert set(chosen) <= set(primes) and len(chosen) == len(set(chosen))
    orders = [order(q) for q in chosen]
    orbit = lcm(*orders)
    forced = orbit * 2**(len(primes) - len(chosen))
    excluded = (horizon - (cutoff - 3) // 2) // cutoff
    assert forced > excluded
    assert excluded < (witness - 3) // 2 <= horizon
    assert all((horizon - (q - 3) // 2) // q >= excluded for q in primes)
    return dict(last_exponent=last_exponent, horizon=horizon, witness_exponent=witness,
                primes=primes, selected=chosen, orders=orders, orbit=orbit,
                required_if_smaller=forced, dimension_lower=excluded + 1)


if __name__ == "__main__":
    small = controls()
    short = bound(33, 5, [5], 31)
    assert small["sequence"][(31 - 3) // 2 - 1] and small["shortest_degree"] >= short["dimension_lower"]
    # The published prime M_136279841 is an external premise.
    targets = [bound(p, 43, [23, 37, 41, 43], 136_279_841)
               for p in (332_268_407, 337_223_773)]
    report = dict(repunit_checks=repunits(), scalar=small, small_bound=short, targets=targets)
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert report == json.loads(path.read_bytes())
    print(report)

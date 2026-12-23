"""Small deterministic certificate controls and symbolic size of a Proth-product candidate."""

from itertools import combinations
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_m521_fixed import powers


# (exponent, odd coefficient) from https://t5k.org/primes/lists/all.txt , 2026-12-19 UTC.
RECORDS = [
    (3551793, 599), (3585539, 275), (3587843, 35), (3589103, 1101),
    (3596375, 189), (3601898, 1183), (3602429, 1143), (3604395, 851),
    (3605491, 1365), (3605944, 65077), (3606266, 669), (3606447, 675),
    (3611476, 1087), (3611815, 861), (3612300, 1005), (3614033, 95),
    (3618876, 14641), (3623185, 951), (3627541, 1175), (3629201, 1121),
    (3631472, 753), (3635707, 639), (3688853, 879),
]


def record_check():
    # The 23 listed primes are inputs. Only their tiny coefficients are expanded.
    assert len(set(RECORDS)) == len(RECORDS) == 23
    assert all(e > 200 and k % 2 and k.bit_length() < e for e, k in RECORDS)
    log_two = arb(2).log()
    lower = sum(e + arb(k).log() / log_two for e, k in RECORDS)
    # The 23 omitted +1 terms and the last +1 in N together cost <2^-180 bits.
    bits = 4 * (lower + 1)
    assert lower + 1 + arb(2)**-180 < 2**28
    log_ten = arb(10).log() / log_two
    assert 100000006 * log_ten < bits < 100000007 * log_ten - arb(2)**-180
    print("log10 lower bound for N", bits / log_ten)
    costs = [e + k.bit_length() + k.bit_count() - 1 for e, k in RECORDS]
    print("Products, longest lane, base-3 Fermat", sum(costs), max(costs), 4 + 4 * sum(costs))
    checked = eligible = 0
    for q in range(2, 65537):
        if not fmpz(q).is_prime():
            continue
        r = prod((k * pow(2, e, q) + 1) % q for e, k in RECORDS) % q
        assert (pow(2 * r, 4, q) + 1) % q
        if q % 8 == 1:
            # Independent fourth-power expansion in each small prime field.
            value = 16
            for e, k in RECORDS:
                term = (pow(2, 4 * e, q) * k**4 + 4 * pow(2, 3 * e, q) * k**3
                        + 6 * pow(2, 2 * e, q) * k**2 + 4 * pow(2, e, q) * k + 1)
                value = value * term % q
            assert value == pow(2 * r, 4, q)
            eligible += 1
        checked += 1
    print("Trial primes, 1 mod 8", checked, eligible)


def extended_screen():
    """Only primes 1 modulo 8 can divide (2R)^4+1. Check them in batches."""
    limit = 1 << 26
    flags = np.ones(limit, dtype=bool)
    flags[:2] = False
    for q in range(2, isqrt(limit) + 1):
        if flags[q]:
            flags[q*q::q] = False
    moduli = (8 * np.flatnonzero(flags[1::8]) + 1).astype(np.uint64)
    assert flags.sum() == 3_957_809 and len(moduli) == 988_915
    for start in range(0, len(moduli), 32768):
        q = moduli[start:start+32768]
        r = np.full_like(q, 2)
        for e, k in RECORDS:
            term = (k * powers(2, e, q) + 1) % q
            r = r * term % q
        square = r * r % q
        assert ((square * square + 1) % q).all()
    print("Extended limit, eligible primes checked", limit, len(moduli))


def verify(n, factors, witnesses):
    return all(pow(y, p, n) == 1 and gcd(y - 1, n) == 1
               for p, y in zip(factors, witnesses, strict=True))


def controls():
    primes = [1 + (k << 10) for k in range(1, 160) if fmpz(1 + (k << 10)).is_prime()][:12]
    runs = found = altered = direct = 0
    for size in range(1, 5):
        for factors in combinations(primes, size):
            r = prod(factors)
            f = 2 * r
            n = f**4 + 1
            assert f.bit_length() < 2**(10 - 3)
            x = pow(3, 16 * r**3, n)
            prime = bool(fmpz(n).is_prime())
            witnesses = [pow(x, r // p, n) for p in factors]
            valid = verify(n, factors, witnesses)
            assert valid == prime
            if valid:
                found += 1
                for i in range(size):
                    changed = witnesses.copy()
                    changed[i] += 1
                    assert not verify(n, factors, changed)
                    altered += 1
            runs += 1
            if size == 1:
                for q, _ in fmpz(n).factor():
                    assert q == n or (q - 1) % r
                    direct += 1
    print("Controls, primes, rejected changes, divisor checks", runs, found, altered, direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 140
    controls()
    record_check()
    extended_screen()

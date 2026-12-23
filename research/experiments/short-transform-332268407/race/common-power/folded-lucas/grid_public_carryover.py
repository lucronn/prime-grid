"""Compare direct and reflected public primes with the screened Proth grid."""

from collections import Counter
from fractions import Fraction
from math import prod

import gmpy2
from flint import arb, ctx, fmpz

from grid_record_gfn import RECORDS
from proth_eta_band34 import COUNT, EXPONENT, LIVE, UPPER, mask34, selected


def scan():
    mask = mask34()
    assert int.from_bytes(mask, "little").bit_count() == LIVE
    hits = Counter()
    positions = set()
    live = {}
    q = UPPER
    for _ in range(4096):
        q = int(gmpy2.next_prime(q))
        assert fmpz(q).is_prime()
        inv = pow(3 * pow(2, EXPONENT, q), -1, q)
        two_thirds = 2 * pow(3, -1, q) % q
        for e, k in RECORDS:
            residue = (1 + k * pow(2, e, q)) % q
            assert residue
            for sign in (1, -1):
                t = ((sign * residue - 1) * inv - two_thirds) % q
                if t >= COUNT:
                    continue
                hits[sign] += 1
                positions.add(t)
                z = 1 + (2 + 3*t) * gmpy2.powmod(2, EXPONENT, q)
                p = 1 + k * gmpy2.powmod(2, e, q)
                assert z % q == (sign*p) % q != 0
                if selected(mask, t):
                    live.setdefault(t, []).append((sign, q, e, k))
    assert hits == {1: 356, -1: 357}
    assert len(positions) == sum(hits.values())
    assert len(live) == 56 and all(len(matches) == 1 for matches in live.values())
    signs = Counter(s for row in live.values() for s, *_ in row)
    assert signs == {1: 31, -1: 25}
    print("Last trial prime, all matches", q, hits)
    print("Eligible matches", signs)
    print("Distinct labels, max matches", len(live), max(map(len, live.values())))
    print("First two labels", list(live.items())[:2])


def local_control():
    primes = (13, 17, 19, 23)
    modulus = prod(primes)
    for target in (101, 103, 107, 121):
        shifts = [target - sign*p for p in (31, 41, 53) for sign in (1, -1)]
        product = Fraction(1)
        for q in primes:
            excluded = {h % q for h in shifts}
            if 0 not in excluded:
                product *= Fraction(q - len(excluded) - 1, q - len(excluded))
        allowed = [x for x in range(modulus)
                   if all((x - h) % q for q in primes for h in shifts)]
        count = sum(all(x % q for q in primes) for x in allowed)
        assert Fraction(count, len(allowed)) == product
        print("Conditional residue counts", target, count, len(allowed))


def error(log_x):
    return 1/(40*log_x**2) + 1/(15*log_x**3) + (-log_x).exp()/2


def ceilings():
    ctx.prec = 160
    assert (EXPONENT, COUNT, UPPER) == (332_192_807, 2**26, 2**34)
    bits = EXPONENT + 29
    log_two = arb(2).log()
    low = 34 * log_two
    for shifts, x in ((46, 28*10**9), (5000, 1170*10**9), (10000, 2330*10**9),
                      (2**129, 16*10**46)):
        high = arb(x).log()
        available = x * (1 - 1/(20*high**2)) - UPPER*(1 + 1/(20*low**2))
        assert available > bits * shifts * log_two
        ratio = high/low * (error(high) + error(low)).exp()
        print("Offsets, modeled multiplier upper", shifts, ratio)
    high = 3_739_000 * log_two
    assert bits * 2 * log_two < 2**29
    assert 1 - 1/(20*high**2) > arb("0.99")
    assert UPPER * (1 + 1/(20*low**2)) < 2**35
    ratio = high/low * (error(high) + error(low)).exp()
    assert ratio < 110_000
    print("At 2^3738970 mirrored sources", ratio)


if __name__ == "__main__":
    scan()
    local_control()
    ceilings()

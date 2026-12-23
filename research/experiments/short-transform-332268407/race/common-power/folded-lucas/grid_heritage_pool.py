"""Small pooled order tests and projected output checks for the quartic grid."""

from itertools import combinations
from math import gcd, isqrt, lcm, prod

import gmpy2 as g
from flint import fmpz

from grid_heritage_supply import H, LIMIT, S, SURVIVORS


def pooled(modulus, base, first_exponent, p):
    low = g.powmod(base, first_exponent, modulus)
    high = g.powmod(low, p**3, modulus)
    return g.gcd(modulus, low - 1), g.gcd(modulus, high - 1)


def check_pools():
    labels = primes = groups = shared = repeated = checks = misses = marked = 0
    for s, h in [(13, 1), (17, 2), (19, 3), (31, 4)]:
        p = 2**s - 1
        assert fmpz(p).is_prime()
        vs = [v for v in range(1, 256, 2)
              if v % 3 and (v << h)**4 < p*p - 1]
        for start in range(0, len(vs), 12):
            batch = vs[start:start + 12]
            ns = [1 + (v*p << h)**4 for v in batch]
            hits = [n for n in ns if fmpz(n).is_prime()]
            labels += len(ns)
            primes += len(hits)
            groups += 1
            shared += lcm(*ns) != prod(ns)
            repeated += sum(n % (17**2) == 0 for n in ns)
            first = (lcm(*batch) << h)**4 * p
            for modulus in (prod(ns), lcm(*ns)):
                # Include a unit with deliberately suppressed P-order and nonunits.
                for base in (0, 1, 3, 17, ns[0], g.powmod(3, p**2, modulus),
                             g.powmod(3, p**3, modulus)):
                    low, high = pooled(modulus, base, first, p)
                    selected = [n for n in hits if base % n and
                                pow(int(base), (n-1) // p**3, n) != 1]
                    assert low * prod(selected) == high
                    checks += 1
                    marked += len(selected)
                    misses += sum(base % n != 0 for n in hits) - len(selected)
    assert shared and repeated and marked and misses
    print(f"{groups=} {labels=} {primes=} {shared=} {repeated=}")
    print(f"{checks=} {marked=} {misses=}")


BITS_FLOOR = 4*(S + H) - 1
M = 2**521 - 1
C = 2**86 * (2**29 - 1)**4


def decode(low_mod_m, high_mod_m, bit_difference):
    """Recover at most two marked labels using the residues of the actual gcds."""
    if bit_difference >= 3*BITS_FLOOR:
        return None
    ratio = high_mod_m * pow(low_mod_m, -1, M) % M
    packed = (ratio - 1) * pow(C, -1, M) % M
    pair, total = divmod(packed, C)
    delta = isqrt(total**2 - 4*pair)
    values = [(total - delta)//2, (total + delta)//2]
    return tuple(isqrt(isqrt(x)) for x in values if x)


def check_readout():
    assert fmpz(M).is_prime() and M % 8 == 7
    coefficient = pow(2, 4*H, M) * (pow(2, S, M) - 1)**4 % M
    assert coefficient == C and 2**109 < C < 2**202
    assert 2**109 + C*(LIMIT-1)**8 < M
    checks = 0
    for count in range(4):
        for vs in combinations([1, 5, 17, 12345, LIMIT-7, LIMIT-1], count):
            ratio = prod(1 + coefficient*v**4 for v in vs) % M
            for low in [1, 17**20, M-2]:
                high = ratio * low % M
                for width in [BITS_FLOOR, BITS_FLOOR + 109]:
                    result = decode(low, high, count*width)
                    assert result == (vs if count <= 2 else None)
                    checks += 1
    print(f"planted readouts={checks}")
    bits = SURVIVORS * BITS_FLOOR // 2
    years = bits * BITS_FLOOR / (8 * 320e9 * 365 * 86400)
    print(f"LCM > {bits:,} bits, {bits / 8e12:.5f} TB, {years:.2f} years")


if __name__ == "__main__":
    check_pools()
    check_readout()

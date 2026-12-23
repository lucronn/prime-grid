"""Check perfect 13-prime lines against the elementary Mersenne exclusion."""

from decimal import Decimal, localcontext
from math import gcd, isqrt, prod

from flint import fmpz

import mersenne
from prime_thirteen_directions import FIRST, ROWS, STEP, prime, windows
from structure import primes_through


def digits(p):
    # Decimal.log10 is correctly rounded. Enclose it by the adjacent decimals.
    with localcontext() as ctx:
        ctx.prec = 40
        log = Decimal(2).log10()
        lower = int(p * log.next_minus())
        upper = int(p * log.next_plus())
        assert lower == upper
        return lower + 1


def checked_prime(n):
    result = prime(n)
    assert result == bool(fmpz(n).is_prime())
    return result


def euler_exclusions(exponents):
    # For p = 3 mod 4 and q = 2p+1 prime, q = 7 mod 8 and (2/q) = 1.
    hits = set()
    for p in exponents:
        q = 2*p + 1
        if p % 4 == 3 and checked_prime(q):
            assert p > 3 and q % 8 == 7 and pow(2, p, q) == 1
            hits.add(p)
    return hits


def verify_example(start, step, row, multiplier):
    line = [start + i*step for i in ROWS]
    p = line[row]
    q = 2*multiplier*p + 1
    divisors = primes_through(isqrt(max(q, line[-1])))
    for n in line + [q]:
        assert checked_prime(n) and all(n % d for d in divisors if d*d <= n)
    assert q.bit_length() < p and pow(2, p, q) == 1
    assert pow(fmpz(2), p, fmpz(q)) == 1
    print("Start, step, p, digits, divisor", start, step, p, digits(p), q)
    return p


def spacing_check():
    constants = [abs(2*r*STEP - 1) for r in range(-6, 7) if r]
    primes = primes_through(max(constants))
    excluded = [q for q in primes if any(c % q == 0 for c in constants)]
    assert prod(excluded) == prod(constants)
    print("Primes excluded from 2p+1 by the twelve neighbors", excluded)
    return prod(excluded)


def hypothetical_supply(exponents):
    """Apply the earlier TF84 scenario to the remaining distinct exponents."""
    rates = [mersenne.screened_probability(p, 84) for p in exponents]
    low, high = 1, int(1/max(rates))
    assert mersenne.chance(rates) < 0.5 <= mersenne.chance(high*q for q in rates)
    while high - low > 1:
        mid = (low + high)//2
        if mersenne.chance(mid*q for q in rates) >= 0.5:
            high = mid
        else:
            low = mid
    print("Remaining, TF84 scenario, minimum integer multiplier for half", len(rates),
          mersenne.chance(rates), high)


def main():
    assert digits(mersenne.FIRST-1) == 99_999_999
    assert digits(mersenne.FIRST) == 100_000_000
    lines = list(windows())
    sites = {a + i*s for a, s in lines for i in ROWS}
    assert len(lines) == 596 and all(checked_prime(p) for p in sites)
    eligible = {p for p in sites if p >= mersenne.FIRST}
    centers = {a + 6*s for a, s in lines} & eligible
    hits = euler_exclusions(eligible)
    print("Eligible, excluded, centers, excluded", len(eligible), len(hits),
          len(centers), sorted(centers & hits))
    assert (len(eligible), len(hits), len(centers), len(centers & hits)) == (1584, 47, 122, 3)
    hypothetical_supply(eligible - hits)
    hypothetical_supply(centers - hits)

    first = min(centers & hits)
    a, s = min((a, s) for a, s in lines if a + 6*s == first)
    assert verify_example(a, s, 6, 1) == first
    original = verify_example(FIRST, STEP, 1, 3)
    assert original == 14_963_653
    # A previously recorded line beyond the original grid at the exact step.
    fixed = verify_example(682_539_280_751, STEP, 6, 1)
    assert euler_exclusions([fixed]) == {fixed}
    excluded = spacing_check()
    for p in (FIRST + 6*STEP, fixed):
        assert p - 6*STEP > 12*STEP + 1 and gcd(2*p + 1, excluded) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()

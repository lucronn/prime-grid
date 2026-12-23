"""Short Lucas witnesses for complete binary trace classes."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_plainblock import geometric, schedules
from quadratic_line_radius_strip_singular_grid_sparseproof import double, negative_trace, together
from quadratic_line_radius_strip_singular_grid_wholeblock import H, K, W


def menu():
    primes = []
    t = 1
    while len(primes) < 64:
        r = t*t+4
        if all(r % divisor for divisor in range(3, t+1, 2)):
            assert r % 8 == 5 and fmpz(r).is_prime()
            primes.append(r)
        t += 2
    return primes


def missed_classes(r):
    """Count all x with N square using a table independent of the selection criterion."""
    squares = bytearray(r)
    for x in range(1, (r+1)//2):
        squares[x*x % r] = 1
    center = pow(2, H, r)
    assert not squares[center]
    # Each nonzero square x^2 has exactly two preimages.
    count = 2*sum(squares[(center-y) % r] for y in range(1, r) if squares[y])
    assert count == (r-1)//2
    return count


def residue_checks(primes):
    d = K-W
    period = prod(primes)
    missed = prod(missed_classes(r) for r in primes)
    bound = Fraction(missed, period)+Fraction(period, 1 << 2040)
    assert bound < Fraction(1, 1 << 64)
    assert bound*30*(1 << 26) < Fraction(1, 1 << 32)
    print("Last prime, period bits, total local inputs, miss and joint bounds",
          primes[-1], period.bit_length(), sum(primes), float(bound), float(bound*30*(1 << 26)))
    small = primes[:3]
    modulus = prod(small)
    for lag, j in ((19, -11), (22, 6), (22, 9)):
        step = pow(2, K-lag-1, modulus)
        offset = pow(2, d-1, modulus)
        center = pow(2, H, modulus)
        failures = 0
        for start in range(modulus):
            x = (1+(9+18*start)*offset+j*step) % modulus
            failures += all(pow(center-x*x, (p-1)//2, p) == 1 for p in small)
        assert failures == prod((p-1)//2 for p in small)
        print("Joint CRT lag, index, misses, period", lag, j, failures, modulus)


def matches(n, trace, d, a, b, replay=False):
    chain = negative_trace if replay else double
    common = chain(-trace if replay else trace, d-1, n)
    left, right = together(common, a, abs(b), n, replay)
    return (chain(left, d-2, n)+right) % n == 0


def proof_cases(width, lag, starts, primes):
    k = 3*width+9
    d = k-width
    center = 1 << (2*k+3)
    limit = isqrt(center-1)
    step = 1 << (k-lag-1)
    stats = Counter()
    for start in starts:
        b = 9+18*start
        origin = 1+(b << (d-1))
        lo, hi = -((limit+origin)//step), (limit-origin)//step
        assert (origin+(lo-1)*step)**2 > center and (origin+(hi+1)*step)**2 > center
        for j in range(lo, hi+1):
            x = origin+j*step
            n = center-x*x
            coeff = b+(j << (width-lag))
            a = (1 << (2*width+5))-coeff*coeff
            assert n == (a << (2*d-2))-(coeff << d)-1 and a > 0
            assert n % 24 == (7 if x % 3 else 23)
            c = (n+1) >> d
            assert min(c % (1 << d), -c % (1 << d)) >= (c-1)//((1 << d)-1)
            prime = bool(fmpz(n).is_prime())
            marked = prod(exp+1 for _, exp in fmpz(n).factor()) % 4 == 2
            assert not prime or marked
            index = next(i for i, p in enumerate(primes)
                         if pow(n, (p-1)//2, p) == p-1)
            trace = primes[index]-2
            for replay in (False, True):
                assert matches(n, trace, d, a, coeff, replay) == prime
            assert matches(n, 4, d, a, coeff) == (prime and x % 3 != 0)
            stats["positions"] += 1
            stats["negative"] += x < 0
            stats["impostors"] += marked and not prime
            stats["primes"] += prime
            stats["new positions"] += x % 3 == 0
            stats["old misses"] += prime and x % 3 == 0
            stats["three-base misses"] += index >= 3
            stats["three-base missed primes"] += index >= 3 and prime
            stats["max attempts"] = max(stats["max attempts"], index+1)
    print("Width, lag, proof checks", width, lag, dict(stats))
    return stats


if __name__ == "__main__":
    primes = menu()
    residue_checks(primes)
    initial = proof_cases(10, 3, (0, 1), primes)+proof_cases(11, 4, (0, 1), primes)
    fresh = proof_cases(13, 5, (2, 3), primes)+proof_cases(14, 6, (2, 3), primes)
    assert initial["old misses"] and fresh["old misses"]
    assert initial["three-base missed primes"] == 0
    assert fresh["three-base missed primes"] == 12
    groups = {("A", lag): geometric(lag, 1, include_multiples_of_three=True)
              for lag in range(19, 23)}
    for adverse, false in ((.01, .03), (.03, .036), (.05, .04)):
        for fixed in (False, True):
            schedules(groups, adverse, false, fixed)

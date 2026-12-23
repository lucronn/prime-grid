"""Reduced thin families with matched smooth and nonsmooth multiplier controls."""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt, log, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import powmod

from grid_order_new_theta36_chunks import LIMIT, SMOOTH, separate
from grid_strip_holdout import small_primes


def exponents(a, y):
    bits = (y**4).bit_length()+8
    start = 1
    while (a+3**(2*start+1)) << bits >= 3**(4*start+2):
        start += 1
    for e in range(start, start+24):
        f = 3**(2*e+1)
        if f >= a:
            break
        ratio = Fraction(a % f, f)
        nearest = ratio.limit_denominator(y*y)
        assert abs(ratio-nearest) > Fraction(a+f, f*f)
        precision = ((f*f-1)//(a+f)).bit_length()-1
        assert precision >= bits
        if abs(ratio-nearest) <= Fraction(1, 1 << bits):
            print("Tighter separation used", y, e, bits, precision, nearest)
        separate(a, f, y, precision)
        yield e


def local_periods(a, y, multipliers):
    """Expected number of extra strikes per b, averaged over exponent periods."""
    score = {b: Fraction() for b in multipliers}
    for p in small_primes(4*y):
        if p <= y or p % 3 != 1:
            continue
        residues = set()
        value = 1
        while value not in residues:
            residues.add(value)
            value = value*9 % p
        assert value == 1
        for b in multipliers:
            if (-3*a*b*b) % p in residues:
                score[b] += Fraction(1, len(residues))
    ordered = sorted(score, key=lambda b: (score[b], b))
    return set(ordered[:len(ordered)//2])


class Rates:
    def __init__(self):
        self.count = self.primes = self.kept = 0
        self.expected = self.expected_kept = self.after = 0.0

    def add(self, prime, survives, log_n, density, deeper):
        self.count += 1
        self.primes += prime
        self.kept += survives
        self.expected += density/log_n
        self.expected_kept += density/deeper
        self.after += survives*deeper/log_n

    def report(self, key):
        print(key, self.count, self.primes, round(self.expected, 3),
              round(self.primes/self.expected, 4), self.kept, round(self.expected_kept, 3),
              round(self.after, 3), round(self.primes/self.after, 4))


def sample():
    totals = defaultdict(Rates)
    seen = set()
    rows = checks = 0
    sizes = []
    for y in small_primes(379):
        # Skip 229 since the previous Y=240 control has the same split wheel.
        if y < 97 or y == 229 or y % 3 != 1:
            continue
        primes = list(small_primes(4*y))
        small = [p for p in primes if p <= y]
        a = 4*prod(p for p in small if p % 3 == 1)**2
        assert a not in seen
        seen.add(a)
        cutoff = isqrt(y*SMOOTH**2//LIMIT)
        assert cutoff**2 > y
        large = prod(p for p in small if p > cutoff)
        bs = [b for b in range(1, y+1) if gcd(b, 30) == 1]
        smooth = {b for b in bs if gcd(b, large) == 1}
        held_out = y > 240
        if held_out:
            preferred = local_periods(a, y, smooth)
        density = prod(p/(p-1) for p in small)
        deeper = prod(p/(p-1) for p in primes)
        wheel = prod(small)
        extra = prod(p for p in primes if p > y)
        for offset, e in enumerate(exponents(a, y)):
            rows += 1
            h = a*3**(2*e+1)
            sizes.extend(((1+h).bit_length(), (1+h*bs[-1]**2).bit_length()))
            for b in bs:
                n = 1+h*b*b
                assert gcd(n, wheel) == 1
                survives = gcd(n, extra) == 1
                z = powmod(5, (n-1)//3, n)
                prime = (z*z+z+1) % n == 0
                assert not prime or survives
                if b == 1 or (b+e) % 37 == 0:
                    assert bool(fmpz(n).is_probable_prime()) == prime
                    checks += 1
                section = "holdout" if held_out else "first"
                kind = "smooth" if b in smooth else "other"
                observation = (prime, survives, log(n), density, deeper)
                totals[section, kind].add(*observation)
                totals["all", kind].add(*observation)
                if held_out and b in smooth:
                    totals["score", "low" if b in preferred else "high"].add(*observation)
                if offset == 0 and b in smooth:
                    totals["first e", kind].add(*observation)
    print("Wheels, rows, bits range, FLINT cross-checks",
          len(seen), rows, min(sizes), max(sizes), checks)
    print("Group, labels, primes, expected, ratio, left at 4Y, expected left,",
          "updated expectation, updated ratio")
    for key, rates in totals.items():
        rates.report(key)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    sample()
    print("CPU seconds", round(process_time()-started, 3))

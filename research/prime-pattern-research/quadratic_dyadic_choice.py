"""Exact shared sieve for scaled first coordinates and nonunit slope exclusions."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, exp, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np

from cycle_bit import SQUARE_SECONDS
from probe import HI
from quadratic_single_bounds import B, LIVE, M, N, prime_segments
from quadratic_small_gram import modular_powers, sigma
from structure import primes_through


@dataclass(frozen=True, order=True)
class Start:
    d: int
    j: int
    m: int

    @property
    def shift(self):
        return 2*self.d+self.j

    @property
    def ratio(self):
        return Q(self.m, 1 << self.j)

    @property
    def radius_sq(self):
        return self.m << (self.j+2)

    @property
    def original(self):
        return self.d == 0 and Q(3, 4) <= self.ratio <= Q(7, 8)

    @property
    def square(self):
        return self.j % 2 == 0 and isqrt(self.m)**2 == self.m


def grid():
    for d in range(8):
        for j in range(13):
            for m in range(1, 2**j+1, 2):
                if 4*m <= 2**j:
                    continue
                start = Start(d, j, m)
                if j <= 8 or start.original or start.square:
                    yield start


def screen(starts):
    # m*2^(N-k)-1 vanishes just when m is in one progression.
    by_shift = defaultdict(dict)
    divisors = {start: [] for start in starts}
    for start in starts:
        by_shift[start.shift][start.m] = start
    assert sum(map(len, by_shift.values())) == len(starts)
    largest = max(by_shift)
    count = 0
    for primes in prime_segments(25):
        count += len(primes)
        values = modular_powers((primes+1)//2, N-largest, primes)
        for k in range(largest, -1, -1):
            options = by_shift[k]
            if options:
                top = max(options)
                for i in np.flatnonzero(values <= top):
                    p = int(primes[i])
                    for m in range(int(values[i]), top+1, p):
                        if m in options:
                            divisors[options[m]].append(p)
            if k:
                values = (values+(values % 2)*primes)//2
    assert count == 2_063_688 and largest == 26
    for start, primes in divisors.items():
        assert all((start.m*pow(2, N-start.shift, p)-1) % p == 0 for p in primes)
    return divisors


def inert_obstruction(m):
    for p in primes_through(isqrt(m)):
        odd = False
        while m % p == 0:
            m //= p
            odd = not odd
        if odd and p % 8 in (3, 5):
            return True
    return m % 8 in (3, 5)


def slot_count(r, factors):
    # Every odd multiple p*(2i+1) below 2r removes the i-th odd label recursively.
    if not factors or r == 0:
        return r
    p = factors[-1]
    return slot_count(r, factors[:-1])-slot_count((2*r-1+p)//(2*p), factors[:-1])


def endpoints(start, r):
    a = start.ratio
    low = (a-Q(1, 2**100))**2-(a/(2*r)+Q(3, 2**56))**2*(2*r-1)**2
    assert (2*N-37)*3010299956639811 > 99_999_999*10**16
    assert N-start.shift >= M and 2*r <= B
    return low > Q(2**(4*start.d), 2**37)


def direction_count(start):
    if start.j == 0:
        return 1
    n = start.radius_sq
    multiplier = 1
    while n % 16 == 0:
        n //= 4
        multiplier *= 8
    total = sum(sigma(n-r*r) for r in range(1, isqrt(n-1)+1, 2))
    count, rem = divmod(multiplier*total, 8)
    assert rem == 0
    return count


def forward_check(starts, factors):
    """Recheck the selected entries starting with ordinary powers of two."""
    seen = {entry: [] for entry in starts}
    first = max(s.shift for s in starts)
    for primes in prime_segments(25):
        values = modular_powers(np.full_like(primes, 2), N-first, primes)
        for s in starts:
            scale = s.m << (first-s.shift)
            assert scale < 1 << 38
            hit = (values*scale) % primes == 1
            seen[s].extend(map(int, primes[hit]))
    assert all(seen[s] == factors[s] for s in starts)
    print("Forward checks", len(starts))


def log_upper(x):
    """Natural log, reducing to an atanh series on [1,2)."""
    shift = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**shift:
        shift -= 1
    z = (x-2**shift)/(x+2**shift)
    assert 0 <= z <= Q(1, 3)
    return shift*HI+sum(2*z**k/k for k in range(1, 22, 2))+3*z**23


def reciprocal_budget():
    n = N-5
    base = (67, 751, 3301)
    assert prod(base) == n and all(p in primes_through(p) for p in base)
    orders = [1]
    for p in base:
        orders += [p*e for e in orders]
    total = Q()
    for e in orders:
        count = e//25
        spaced = Q(1, B)+log_upper(1+Q(2*e*count, B))/(2*e)
        total += min(Q(count, B), spaced)
    assert total < Q(3714, 100_000_000)
    assert sum(n//p for p in base) < 2_751_000
    j = 3_450_000
    assert (2*n)**10 > 2**283 and j**10 > 2**217
    assert j*Q(4855, 100) > n
    print("Reciprocal upper, proper-order bits", float(total), sum(n//p for p in base))
    return total


def reprice():
    budget = reciprocal_budget()
    rate = 1.34042580e-7
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    for r in (LIVE, B//2):
        reserve = 75*86400+Q(r, 1000)
        room = 365*86400-reserve-2*path
        assert (365*86400-reserve)//path-1 == 9
        assert (365*86400)//path-1 == 11
        print("Slots, proof days, selection days, seconds per slot",
              r, float(path/86400), float(room/86400), float(room/r))
        for gain in (1-2.044e-9, exp(2*float(budget)/(1-2/B))):
            p = rate*gain
            trials = ceil(log(.5)/log1p(-p))
            years = (reserve+(trials+1)*path)/(365*86400)
            print("Gain, mean, tests, T4 years, nine-test probability", gain, p*r,
                  trials, float(years), 1-(1-p)**9)


def classify(starts, divisors):
    original = [s for s in starts if s.original]
    assert len(original) == 513
    assert sum(not divisors[s] for s in original) == 37
    for name, group in (("original", original), ("extended", starts)):
        accepted = [s for s in group if not divisors[s] and endpoints(s, LIVE)]
        compatible = [s for s in accepted if not inert_obstruction(s.m)]
        square = [s for s in accepted if s.square]
        for label, rows in (("all", accepted), ("operator", compatible), ("square", square)):
            top = sorted((direction_count(s), s) for s in rows)
            print(name, label, len(rows), top[:3])
    pilots = (Start(0, 8, 195), Start(0, 2, 3), Start(0, 10, 857),
              Start(2, 1, 1), Start(1, 4, 9), Start(2, 0, 1))
    forward_check(pilots, divisors)
    for s in pilots:
        ps = divisors[s]
        assert endpoints(s, LIVE) and endpoints(s, B//2)
        assert sum(p.bit_length() for p in ps) < 400
        removed = [p for p in ps if p % 8 in (1, 7)]
        for r in (1, 4, 15, 29, 126, 367, 5300):
            assert slot_count(r, ps) == sum(gcd(j, prod(ps)) == 1 for j in range(1, 2*r, 2))
        print(s, ps, "remove", removed, direction_count(s),
              slot_count(LIVE, ps), slot_count(B//2, ps))
    for s in starts:
        if 1 <= s.j <= 5:
            n = s.radius_sq
            raw = sum(sigma(n-i*i) for i in range(1, isqrt(n-1)+1, 2))
            assert raw == 8*direction_count(s)


if __name__ == "__main__":
    begin = process_time()
    starts = list(grid())
    factors = screen(starts)
    print("Starts, excluded, CPU", len(starts), sum(bool(ps) for ps in factors.values()),
          process_time()-begin)
    classify(starts, factors)
    reprice()

"""Sparse reciprocal family and an exact two-checkpoint Proth proof."""
from bisect import bisect_right
from itertools import product
from math import prod
from statistics import median
from time import process_time

import gmpy2 as g
from flint import arb, fmpz

from grid_strip_holdout import small_primes


def count_v(a, h, width, prime_cap):
    # Consume the entire 3-part, then impose the remaining sign modulo 3.
    three = 1
    while pow(2, a, 3*three) == 1:
        three *= 3
    target = pow(2, h, 3)*((pow(2, a, 3*three)-1)//three) % 3
    primes = [int(p) for p in small_primes(prime_cap) if p > 3 and pow(2, a, int(p)) == 1]
    assert all(fmpz(p).is_prime() for p in primes)
    powers = []
    prefix = [0]
    for p in primes:
        power = 1
        while pow(2, a, p**(power+1)) == 1:
            power += 1
        powers.append(power)
        prefix.append(prefix[-1]+int(p % 3 == 1))

    def search(limit, start, residue):
        end = bisect_right(primes, limit, start)
        ones = prefix[end]-prefix[start]
        count = int(residue == 1) + (ones if residue == 1 else end-start-ones)
        for i in range(start, end):
            p = primes[i]
            if p*p > limit:
                break
            new_limit = limit
            new_residue = residue
            for exponent in range(1, powers[i]+1):
                new_limit //= p
                if new_limit == 0:
                    break
                new_residue = new_residue*(p % 3) % 3
                # The singleton p is already included by the prefix table.
                count += search(new_limit, i+1, new_residue)
                count -= int(exponent == 1 and new_residue == 1)
        return count

    return three, target, len(primes), search(((1 << width)-1)//three, 0, target)


class Sparse:
    """Arithmetic modulo v*N=2^m-2^h+v, restricted to the four-block case."""

    def __init__(self, a, h, v):
        assert 2 <= a < h <= 2*a and 0 < v < 1 << (a-1)
        self.a = a
        self.h = h
        self.m = a+h
        self.v = v
        self.mask = (g.mpz(1) << a)-1
        self.low = (g.mpz(1) << h)-1
        self.top = (g.mpz(1) << self.m)-1
        assert self.mask % v == 0
        self.modulus = (self.mask << h)+v
        self.n = self.modulus//v
        assert self.n % 12 == 5

    def square(self, x):
        z = x*x
        u = z >> self.h
        b = u >> self.a
        c = b >> self.a
        d = c >> self.a
        total = (u & self.mask)+(b & self.mask)+(c & self.mask)+d
        carry = total >> self.a
        quotient = b+c+d+carry
        remainder = (total & self.mask)+carry
        if remainder >= self.mask:
            remainder -= self.mask
            quotient += 1

        y = (z & self.low)+(remainder << self.h)-self.v*quotient
        high = y >> self.m
        out = (y & self.top)+(high << self.h)-high*self.v
        if out < 0:
            out += self.modulus
        elif out >= self.modulus:
            out -= self.modulus
        return out

    def checkpoints(self):
        x = g.mpz(3)
        for _ in range(self.h-1):
            x = self.square(x)
        y = x
        for _ in range(self.a):
            y = self.square(y)
        return x, y

    def native_checkpoints(self):
        x = g.powmod(3, g.mpz(1) << (self.h-1), self.n)
        return x, g.powmod(x, g.mpz(1) << self.a, self.n)

    def prove(self):
        x, y = self.checkpoints()
        return (x+y) % self.n == 0


def controls():
    totals = [0, 0, 0]
    for a in (6, 8, 10, 12, 18, 20, 24, 30, 36):
        factors = fmpz(2**a-1).factor()
        choices = [tuple(int(p)**j for j in range(e+1)) for p, e in factors]
        divisors = [prod(parts) for parts in product(*choices)]
        for v in divisors:
            if v >= 1 << (a-1):
                continue
            for h in (a+1, a+2, 2*a-1, 2*a):
                if (1+(((1 << a)-1)//v << h)) % 12 != 5:
                    continue
                job = Sparse(a, h, v)
                assert job.prove() == bool(fmpz(int(job.n)).is_prime())
                x, y = job.checkpoints()
                assert (x % job.n, y % job.n) == job.native_checkpoints()
                for t in (0, 1, job.mask, job.low, job.modulus//2, job.modulus-1, x, y):
                    t = g.mpz(t)
                    assert job.square(t) == t*t % job.modulus
                    totals[2] += 1
                totals[0] += 1
                totals[1] += int((x+y) % job.n == 0)
    return totals


def benchmark():
    job = Sparse(2520, 4321, 659947067325)
    methods = [lambda: g.powmod(3, (job.n-1)//2, job.n),
               job.native_checkpoints, job.checkpoints]
    times = [[] for _ in methods]
    results = [None]*len(methods)
    for iteration in range(3):
        for j in range(3):
            i = (j+iteration) % 3
            start = process_time()
            results[i] = methods[i]()
            times[i].append(process_time()-start)
    direct, (x, y), (u, w) = results
    assert (u % job.n, w % job.n) == (x, y)
    assert y == x*g.powmod(direct, job.v, job.n) % job.n
    assert (direct == job.n-1) == ((x+y) % job.n == 0)
    print("prime verdict", bool(direct == job.n-1))
    print("bits, ms for Euler, checkpoints, Python sparse", job.n.bit_length(),
          [round(1000*median(t), 3) for t in times])


if __name__ == "__main__":
    a, h = 122522400, 209670450
    assert ((a+h-40)*arb(2).log()+arb(0.875).log()) > 100000000*arb(10).log()
    assert (a+h-4)*arb(2).log() < 100000011*arb(10).log()
    example = 659947067325
    assert pow(2, a, 3*example)-1 == example
    supply = count_v(a, h, 40, 8192)
    assert supply == (27, 1, 153, 12260577)
    print("3-part, class, columns, labels", supply)
    for u, shift in [(12, 23), (18, 29), (24, 31)]:
        brute = sum((2**u-1) % v == 0 and (1+((2**u-1)//v << shift)) % 12 == 5
                    for v in range(1, 4096, 2))
        assert brute == count_v(u, shift, 12, 4096)[-1]
    print("labels, primes, square checks", controls())
    benchmark()
